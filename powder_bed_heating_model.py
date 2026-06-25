"""Powder-bed heating model from digitized silicon conversion curves.

The module is import-safe: filesystem writes happen only through ``main()`` or
``run_model()``.  The model is intentionally simple and documents its energy
and temperature-balance assumptions in generated review files.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import sys
import zipfile
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
from scipy.interpolate import PchipInterpolator


DELTA_HF_SI3N4_ALPHA_KJ_PER_MOL = -828.9
DELTA_HF_NH3_G_KJ_PER_MOL = -46.11
SUPPORTED_GASES = {"N2", "NH3"}


@dataclass(frozen=True)
class FurnaceProgramSettings:
    initial_temp_C: float = 25.0
    first_ramp_target_C: float = 1000.0
    first_ramp_rate_C_per_min: float = 10.0
    second_ramp_rate_C_per_min: float = 5.0


@dataclass(frozen=True)
class ModelSettings:
    si_mass_g: float = 10.0
    si_molar_mass_g_per_mol: float = 28.0855
    c_eff_J_per_K: float = 300.0
    ua_W_per_K: float = 2.0
    dt_min: float = 0.05
    output_interval_min: float = 1.0
    energy_balance_tolerance_rel: float = 0.001

    @property
    def si_moles_initial(self) -> float:
        return self.si_mass_g / self.si_molar_mass_g_per_mol


@dataclass(frozen=True)
class Condition:
    source_figure: str
    source_group: str
    condition: str
    target_C: float
    gas_type: str
    gas_fraction_vol_pct: float
    hold_times_min: np.ndarray
    conversion_raw: np.ndarray
    condition_group: str


@dataclass(frozen=True)
class SimulationResult:
    curves: pd.DataFrame
    summary: dict[str, float | str]
    energy_balance: dict[str, float | str | bool]


def reaction_enthalpy_kj_per_mol_product(gas_type: str) -> float:
    """Return signed reaction enthalpy per mol Si3N4 product."""
    if gas_type == "N2":
        # 3Si + 2N2 -> Si3N4
        return DELTA_HF_SI3N4_ALPHA_KJ_PER_MOL
    if gas_type == "NH3":
        # 3Si + 4NH3 -> Si3N4 + 6H2
        return DELTA_HF_SI3N4_ALPHA_KJ_PER_MOL - 4.0 * DELTA_HF_NH3_G_KJ_PER_MOL
    raise ValueError(f"Unsupported gas_type: {gas_type!r}")


def released_heat_per_mol_si_J(gas_type: str) -> float:
    """Return positive released heat per mol Si converted."""
    return -reaction_enthalpy_kj_per_mol_product(gas_type) * 1000.0 / 3.0


def target_reach_time(target_C: float, furnace: FurnaceProgramSettings | None = None) -> float:
    furnace = furnace or FurnaceProgramSettings()
    first_segment = (
        furnace.first_ramp_target_C - furnace.initial_temp_C
    ) / furnace.first_ramp_rate_C_per_min
    second_segment = max(target_C - furnace.first_ramp_target_C, 0.0) / (
        furnace.second_ramp_rate_C_per_min
    )
    return first_segment + second_segment


def furnace_program(
    abs_t_min: np.ndarray | Sequence[float] | float,
    target_C: float,
    furnace: FurnaceProgramSettings | None = None,
) -> np.ndarray:
    furnace = furnace or FurnaceProgramSettings()
    t = np.asarray(abs_t_min, dtype=float)
    t1 = (
        furnace.first_ramp_target_C - furnace.initial_temp_C
    ) / furnace.first_ramp_rate_C_per_min
    t2 = t1 + max(target_C - furnace.first_ramp_target_C, 0.0) / (
        furnace.second_ramp_rate_C_per_min
    )

    T = np.empty_like(t, dtype=float)
    mask1 = t <= t1
    mask2 = (t > t1) & (t <= t2)
    mask3 = t > t2
    T[mask1] = furnace.initial_temp_C + furnace.first_ramp_rate_C_per_min * t[mask1]
    T[mask2] = furnace.first_ramp_target_C + furnace.second_ramp_rate_C_per_min * (
        t[mask2] - t1
    )
    T[mask3] = target_C
    return T


def monotone_correct(values: Sequence[float]) -> np.ndarray:
    return np.maximum.accumulate(np.clip(np.asarray(values, dtype=float), 0.0, 1.0))


def build_conditions() -> list[Condition]:
    fig4_times = np.array(
        [30, 40, 50, 60, 70, 100, 150, 200, 300, 400, 500, 600], dtype=float
    )
    fig4_data = {
        "1300C": [0.00, 0.00, 0.10, 0.16, 0.19, 0.29, 0.51, 0.625, 0.70, 0.80, 0.80, 0.81],
        "1400C": [0.00, 0.15, 0.18, 0.25, 0.30, 0.40, 0.65, 0.70, 0.80, 0.85, 0.86, 0.86],
        "1500C": [0.56, 0.765, 0.80, 0.835, 0.86, 0.87, 0.87, 0.88, 0.895, 0.92, 0.92, 0.915],
        "1600C": [0.40, 0.61, 0.64, 0.675, 0.70, 0.71, 0.75, 0.855, 0.86, 0.88, 0.88, 0.88],
    }

    fig6_times = np.array(
        [60, 70, 100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 700, 800],
        dtype=float,
    )
    fig6_n2_data = {
        "35% N2": [0.05, 0.08, 0.15, 0.26, 0.38, 0.51, 0.62, 0.72, 0.78, 0.80, 0.85, 0.92, 0.92, 0.92],
        "55% N2": [0.20, 0.23, 0.33, 0.49, 0.55, 0.65, 0.67, 0.78, 0.84, 0.87, 0.92, 0.92, 0.92, 0.92],
        "75% N2": [0.32, 0.38, 0.56, 0.70, 0.72, 0.78, 0.79, 0.86, 0.88, 0.92, 0.92, 0.92, 0.92, 0.92],
        "95% N2": [0.35, 0.41, 0.59, 0.75, 0.77, 0.80, 0.85, 0.88, 0.92, 0.92, 0.92, 0.92, 0.92, 0.92],
    }
    fig6_nh3_data = {
        "35% NH3": [0.03, 0.04, 0.08, 0.13, 0.19, 0.26, 0.31, 0.36, 0.39, 0.55, 0.92, 0.92, 0.92, 0.92],
        "55% NH3": [0.10, 0.12, 0.17, 0.25, 0.28, 0.33, 0.38, 0.48, 0.65, 0.92, 0.92, 0.92, 0.92, 0.92],
        "75% NH3": [0.16, 0.19, 0.28, 0.35, 0.36, 0.52, 0.65, 0.86, 0.92, 0.92, 0.92, 0.92, 0.92, 0.92],
        "95% NH3": [0.18, 0.21, 0.30, 0.38, 0.40, 0.50, 0.75, 0.92, 0.92, 0.92, 0.92, 0.92, 0.92, 0.92],
    }

    conditions: list[Condition] = []
    for cond, values in fig4_data.items():
        target = float(cond.replace("C", ""))
        conditions.append(
            Condition(
                source_figure="Figure 4",
                source_group="Figure 4 temperature scan",
                condition_group="Temperature scan, 75% N2-25% Ar, 3 L/min, 0.2 MPa",
                condition=cond,
                target_C=target,
                gas_type="N2",
                gas_fraction_vol_pct=75.0,
                hold_times_min=fig4_times.copy(),
                conversion_raw=np.asarray(values, dtype=float),
            )
        )

    for cond, values in fig6_n2_data.items():
        frac = float(cond.split("%")[0])
        conditions.append(
            Condition(
                source_figure="Figure 6a",
                source_group="Figure 6a N2-Ar composition scan",
                condition_group="N2-Ar composition scan, 1400 C, 3 L/min",
                condition=cond,
                target_C=1400.0,
                gas_type="N2",
                gas_fraction_vol_pct=frac,
                hold_times_min=fig6_times.copy(),
                conversion_raw=np.asarray(values, dtype=float),
            )
        )

    for cond, values in fig6_nh3_data.items():
        frac = float(cond.split("%")[0])
        conditions.append(
            Condition(
                source_figure="Figure 6b",
                source_group="Figure 6b NH3-Ar composition scan",
                condition_group="NH3-Ar composition scan, 1400 C, 3 L/min",
                condition=cond,
                target_C=1400.0,
                gas_type="NH3",
                gas_fraction_vol_pct=frac,
                hold_times_min=fig6_times.copy(),
                conversion_raw=np.asarray(values, dtype=float),
            )
        )
    return conditions


def validate_condition(condition: Condition) -> None:
    times = np.asarray(condition.hold_times_min, dtype=float)
    conv = np.asarray(condition.conversion_raw, dtype=float)
    if condition.gas_type not in SUPPORTED_GASES:
        raise ValueError(f"{condition.condition}: unsupported gas type {condition.gas_type!r}")
    if len(times) != len(conv):
        raise ValueError(f"{condition.condition}: time and conversion lengths differ")
    if len(times) == 0:
        raise ValueError(f"{condition.condition}: no digitized points")
    if not np.all(np.isfinite(times)) or not np.all(np.isfinite(conv)):
        raise ValueError(f"{condition.condition}: non-finite digitized value")
    if not np.all(np.diff(times) > 0):
        raise ValueError(f"{condition.condition}: hold times must be strictly increasing")
    if np.any((conv < 0.0) | (conv > 1.0)):
        raise ValueError(f"{condition.condition}: conversion values must be in [0, 1]")


def build_digitized_tables(conditions: Sequence[Condition]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[dict[str, float | str | bool]] = []
    correction_rows: list[dict[str, float | str]] = []
    for condition in conditions:
        validate_condition(condition)
        corrected = monotone_correct(condition.conversion_raw)
        for idx, (t_min, raw, corr) in enumerate(
            zip(condition.hold_times_min, condition.conversion_raw, corrected)
        ):
            changed = not np.isclose(raw, corr, rtol=0.0, atol=1e-12)
            row = {
                "source_figure": condition.source_figure,
                "condition_group": condition.condition_group,
                "source_group": condition.source_group,
                "condition": condition.condition,
                "target_C": condition.target_C,
                "gas_type": condition.gas_type,
                "gas_fraction_vol_pct": condition.gas_fraction_vol_pct,
                "hold_time_min": float(t_min),
                "conversion_fraction_raw": float(raw),
                "conversion_fraction_corrected": float(corr),
                "conversion_fraction": float(corr),
                "conversion_percent": float(corr * 100.0),
                "monotonic_correction_applied": bool(changed),
                "correction_delta": float(corr - raw),
            }
            rows.append(row)
            if changed:
                correction_rows.append(
                    {
                        "source_figure": condition.source_figure,
                        "source_group": condition.source_group,
                        "condition": condition.condition,
                        "point_index": idx,
                        "hold_time_min": float(t_min),
                        "conversion_fraction_raw": float(raw),
                        "conversion_fraction_corrected": float(corr),
                        "correction_delta": float(corr - raw),
                    }
                )

    correction_columns = [
        "source_figure",
        "source_group",
        "condition",
        "point_index",
        "hold_time_min",
        "conversion_fraction_raw",
        "conversion_fraction_corrected",
        "correction_delta",
    ]
    return pd.DataFrame(rows), pd.DataFrame(correction_rows, columns=correction_columns)


def _trapz(y: np.ndarray, x: np.ndarray) -> float:
    if hasattr(np, "trapezoid"):
        trapezoid = np.trapezoid
    else:
        trapezoid = np.trapz
    return float(trapezoid(y, x))


def simulate_condition(
    condition: Condition,
    settings: ModelSettings,
    furnace: FurnaceProgramSettings,
) -> SimulationResult:
    validate_condition(condition)
    corrected_conversion = monotone_correct(condition.conversion_raw)
    t_pts = np.r_[0.0, condition.hold_times_min]
    x_pts = np.r_[0.0, corrected_conversion]
    x_pts = np.clip(np.maximum.accumulate(x_pts), 0.0, 1.0)

    interp = PchipInterpolator(t_pts, x_pts, extrapolate=False)
    dinterp = interp.derivative()
    max_hold = float(t_pts[-1])
    t_hold_grid = np.arange(0.0, max_hold + settings.dt_min / 2.0, settings.dt_min)

    conversion_grid = np.asarray(interp(t_hold_grid), dtype=float)
    conversion_grid = np.nan_to_num(conversion_grid, nan=x_pts[-1])
    conversion_grid = np.clip(conversion_grid, 0.0, 1.0)

    dXdt_per_min_raw = np.asarray(dinterp(t_hold_grid), dtype=float)
    dXdt_per_min_raw = np.nan_to_num(dXdt_per_min_raw, nan=0.0)
    derivative_negative_min = float(np.min(dXdt_per_min_raw))
    clipped_negative_derivative_area_fraction = _trapz(
        np.clip(-dXdt_per_min_raw, 0.0, None), t_hold_grid
    )
    dXdt_per_min = np.clip(dXdt_per_min_raw, 0.0, None)

    q_per_mol_si = released_heat_per_mol_si_J(condition.gas_type)
    heat_rate_W_hold = q_per_mol_si * settings.si_moles_initial * (dXdt_per_min / 60.0)

    t_reach = target_reach_time(condition.target_C, furnace)
    t_end = t_reach + max_hold
    t_abs = np.arange(0.0, t_end + settings.dt_min / 2.0, settings.dt_min)
    furnace_C = furnace_program(t_abs, condition.target_C, furnace)
    hold_time = t_abs - t_reach

    heat_abs = np.zeros_like(t_abs, dtype=float)
    conversion_abs = np.zeros_like(t_abs, dtype=float)
    hold_mask = (hold_time >= -1e-12) & (hold_time <= max_hold + 1e-12)
    heat_abs[hold_mask] = np.interp(hold_time[hold_mask], t_hold_grid, heat_rate_W_hold)
    conversion_abs[hold_mask] = np.interp(hold_time[hold_mask], t_hold_grid, conversion_grid)
    conversion_abs[hold_time > max_hold] = float(x_pts[-1])

    bed_no_reaction_C = np.empty_like(t_abs, dtype=float)
    bed_with_reaction_C = np.empty_like(t_abs, dtype=float)
    bed_no_reaction_C[0] = furnace.initial_temp_C
    bed_with_reaction_C[0] = furnace.initial_temp_C
    dt_s = settings.dt_min * 60.0
    for i in range(1, len(t_abs)):
        bed_no_reaction_C[i] = bed_no_reaction_C[i - 1] + dt_s * (
            settings.ua_W_per_K * (furnace_C[i - 1] - bed_no_reaction_C[i - 1])
        ) / settings.c_eff_J_per_K
        bed_with_reaction_C[i] = bed_with_reaction_C[i - 1] + dt_s * (
            settings.ua_W_per_K * (furnace_C[i - 1] - bed_with_reaction_C[i - 1])
            + heat_abs[i - 1]
        ) / settings.c_eff_J_per_K

    overshoot_C = bed_with_reaction_C - bed_no_reaction_C
    curves = pd.DataFrame(
        {
            "source_group": condition.source_group,
            "condition": condition.condition,
            "target_C": condition.target_C,
            "gas_type": condition.gas_type,
            "gas_fraction_vol_pct": condition.gas_fraction_vol_pct,
            "absolute_time_min": t_abs,
            "hold_time_min": hold_time,
            "furnace_C": furnace_C,
            "bed_no_reaction_C": bed_no_reaction_C,
            "bed_with_reaction_C": bed_with_reaction_C,
            "exotherm_temperature_rise_C": overshoot_C,
            "conversion_fraction_interpolated": conversion_abs,
            "heat_generation_W": heat_abs,
        }
    )

    hold_curves = curves.loc[curves["hold_time_min"] >= -1e-12]
    peak_overshoot_idx = hold_curves["exotherm_temperature_rise_C"].idxmax()
    peak_heat_idx = hold_curves["heat_generation_W"].idxmax()
    integrated_heat_J = _trapz(heat_rate_W_hold, t_hold_grid * 60.0)
    expected_heat_J = q_per_mol_si * settings.si_moles_initial * float(x_pts[-1])
    heat_abs_error_J = integrated_heat_J - expected_heat_J
    heat_rel_error = abs(heat_abs_error_J) / expected_heat_J if expected_heat_J else 0.0
    energy_balance_pass = heat_rel_error <= settings.energy_balance_tolerance_rel

    summary = {
        "source_group": condition.source_group,
        "condition": condition.condition,
        "target_C": condition.target_C,
        "gas_type": condition.gas_type,
        "si_mass_g": settings.si_mass_g,
        "final_conversion_percent": 100.0 * float(x_pts[-1]),
        "peak_heat_generation_W": float(hold_curves.loc[peak_heat_idx, "heat_generation_W"]),
        "peak_heat_generation_W_per_10g_Si": float(
            hold_curves.loc[peak_heat_idx, "heat_generation_W"]
        ),
        "hold_time_of_peak_heat_min": float(hold_curves.loc[peak_heat_idx, "hold_time_min"]),
        "peak_exotherm_temperature_rise_C": float(
            hold_curves.loc[peak_overshoot_idx, "exotherm_temperature_rise_C"]
        ),
        "hold_time_of_peak_temperature_rise_min": float(
            hold_curves.loc[peak_overshoot_idx, "hold_time_min"]
        ),
        "peak_bed_temperature_C": float(
            hold_curves.loc[peak_overshoot_idx, "bed_with_reaction_C"]
        ),
    }
    energy_balance = {
        "source_group": condition.source_group,
        "condition": condition.condition,
        "gas_type": condition.gas_type,
        "q_released_J_per_mol_Si": q_per_mol_si,
        "final_conversion_fraction": float(x_pts[-1]),
        "expected_heat_J": expected_heat_J,
        "integrated_heat_generation_J": integrated_heat_J,
        "heat_balance_error_J": heat_abs_error_J,
        "heat_balance_relative_error": heat_rel_error,
        "energy_balance_pass": bool(energy_balance_pass),
        "derivative_negative_min_per_min_before_clip": derivative_negative_min,
        "clipped_negative_derivative_area_fraction": clipped_negative_derivative_area_fraction,
        "euler_stability_factor_dt_UA_over_Ceff": dt_s
        * settings.ua_W_per_K
        / settings.c_eff_J_per_K,
    }
    return SimulationResult(curves=curves, summary=summary, energy_balance=energy_balance)


def downsample_curves(df: pd.DataFrame, settings: ModelSettings) -> pd.DataFrame:
    step = max(1, int(round(settings.output_interval_min / settings.dt_min)))
    groups = []
    for _, group in df.groupby(["source_group", "condition"], sort=False):
        groups.append(group.iloc[::step].copy())
    return pd.concat(groups, ignore_index=True)


def with_dt(settings: ModelSettings, dt_min: float) -> ModelSettings:
    return ModelSettings(
        si_mass_g=settings.si_mass_g,
        si_molar_mass_g_per_mol=settings.si_molar_mass_g_per_mol,
        c_eff_J_per_K=settings.c_eff_J_per_K,
        ua_W_per_K=settings.ua_W_per_K,
        dt_min=dt_min,
        output_interval_min=settings.output_interval_min,
        energy_balance_tolerance_rel=settings.energy_balance_tolerance_rel,
    )


def build_timestep_convergence_table(
    conditions: Sequence[Condition],
    coarse_summary: pd.DataFrame,
    settings: ModelSettings,
    furnace: FurnaceProgramSettings,
) -> pd.DataFrame:
    refined_settings = with_dt(settings, settings.dt_min / 2.0)
    validate_settings(refined_settings)
    refined_summary = pd.DataFrame(
        [
            simulate_condition(condition, refined_settings, furnace).summary
            for condition in conditions
        ]
    )
    keys = ["source_group", "condition", "target_C", "gas_type"]
    metrics = [
        "peak_heat_generation_W",
        "peak_exotherm_temperature_rise_C",
        "hold_time_of_peak_heat_min",
        "hold_time_of_peak_temperature_rise_min",
        "peak_bed_temperature_C",
    ]
    merged = coarse_summary.merge(refined_summary, on=keys, suffixes=("_coarse", "_refined"))
    rows: list[dict[str, float | str]] = []
    for _, row in merged.iterrows():
        out: dict[str, float | str] = {
            "source_group": row["source_group"],
            "condition": row["condition"],
            "target_C": float(row["target_C"]),
            "gas_type": row["gas_type"],
            "coarse_dt_min": settings.dt_min,
            "refined_dt_min": refined_settings.dt_min,
        }
        for metric in metrics:
            coarse_value = float(row[f"{metric}_coarse"])
            refined_value = float(row[f"{metric}_refined"])
            abs_diff = abs(coarse_value - refined_value)
            rel_diff = abs_diff / abs(refined_value) if refined_value else 0.0
            out[f"{metric}_coarse"] = coarse_value
            out[f"{metric}_refined"] = refined_value
            out[f"{metric}_abs_diff"] = abs_diff
            out[f"{metric}_rel_diff"] = rel_diff
        rows.append(out)
    return pd.DataFrame(rows)


def output_interval_label(interval_min: float) -> str:
    if np.isclose(interval_min, round(interval_min)):
        return f"{int(round(interval_min))}min"
    return f"{interval_min:g}min".replace(".", "p")


def write_csv(df: pd.DataFrame, path: Path) -> Path:
    df.to_csv(path, index=False, float_format="%.10g")
    return path


def configure_plots() -> None:
    plt.rcParams.update(
        {
            "figure.dpi": 160,
            "savefig.dpi": 300,
            "font.size": 10,
            "axes.grid": True,
            "grid.alpha": 0.3,
        }
    )


def plot_conversion(
    digitized_df: pd.DataFrame,
    source_group: str,
    filename: str,
    title: str,
    output_dir: Path,
    x_label: str,
) -> Path:
    fig, ax = plt.subplots(figsize=(8, 5))
    subset = digitized_df[digitized_df["source_group"] == source_group]
    for condition, group in subset.groupby("condition", sort=False):
        ax.plot(
            group["hold_time_min"],
            group["conversion_fraction_corrected"] * 100.0,
            marker="o",
            label=condition,
        )
    ax.set_xlabel(x_label)
    ax.set_ylabel("Si conversion (%)")
    ax.set_title(title)
    ax.set_ylim(0, 100)
    ax.legend(title="Condition")
    fig.tight_layout()
    path = output_dir / filename
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_group_curves(
    df_sim_1min: pd.DataFrame,
    source_group: str,
    y_column: str,
    filename: str,
    title: str,
    y_label: str,
    output_dir: Path,
    add_target_lines: bool = False,
) -> Path:
    fig, ax = plt.subplots(figsize=(8, 5))
    subset = df_sim_1min[
        (df_sim_1min["source_group"] == source_group) & (df_sim_1min["hold_time_min"] >= -1e-12)
    ].copy()
    for condition, group in subset.groupby("condition", sort=False):
        ax.plot(group["hold_time_min"], group[y_column], label=condition)
    if add_target_lines:
        for target in sorted(subset["target_C"].unique()):
            ax.axhline(target, linestyle="--", linewidth=1, alpha=0.55, label=f"target {int(target)} C")
    ax.set_xlabel("Hold time after reaching target (min)")
    ax.set_ylabel(y_label)
    ax.set_title(title)
    ax.legend(title="Condition", fontsize=8)
    fig.tight_layout()
    path = output_dir / filename
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_representative_full_run(
    df_sim_1min: pd.DataFrame,
    output_dir: Path,
    furnace: FurnaceProgramSettings,
) -> Path:
    fig, ax = plt.subplots(figsize=(8, 5))
    representative = [
        ("Figure 4 temperature scan", "1500C"),
        ("Figure 6a N2-Ar composition scan", "75% N2"),
        ("Figure 6b NH3-Ar composition scan", "75% NH3"),
    ]
    for source_group, condition in representative:
        d = df_sim_1min[
            (df_sim_1min["source_group"] == source_group)
            & (df_sim_1min["condition"] == condition)
        ]
        ax.plot(d["absolute_time_min"], d["bed_with_reaction_C"], label=f"{source_group}: {condition}")
    for target in [1400.0, 1500.0]:
        t_end = target_reach_time(target, furnace) + (800 if target == 1400.0 else 600)
        t = np.arange(0.0, t_end + 1.0, 1.0)
        ax.plot(
            t,
            furnace_program(t, target, furnace),
            linestyle="--",
            linewidth=1,
            label=f"furnace program {int(target)} C",
        )
    ax.set_xlabel("Time from start of heating (min)")
    ax.set_ylabel("Temperature (C)")
    ax.set_title("Full programmed heating + estimated exothermic bed response")
    ax.legend(fontsize=8)
    fig.tight_layout()
    path = output_dir / "representative_full_furnace_run.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def create_plots(
    digitized_df: pd.DataFrame,
    df_sim_1min: pd.DataFrame,
    output_dir: Path,
    furnace: FurnaceProgramSettings,
) -> list[Path]:
    configure_plots()
    generated = [
        plot_conversion(
            digitized_df,
            "Figure 4 temperature scan",
            "fig4_conversion_digitized.png",
            "Digitized Figure 4: temperature effect on Si conversion",
            output_dir,
            "Hold time after reaching target (min)",
        ),
        plot_conversion(
            digitized_df,
            "Figure 6a N2-Ar composition scan",
            "fig6a_n2_conversion_digitized.png",
            "Digitized Figure 6a: N2-Ar composition effect",
            output_dir,
            "Hold time after reaching 1400 C (min)",
        ),
        plot_conversion(
            digitized_df,
            "Figure 6b NH3-Ar composition scan",
            "fig6b_nh3_conversion_digitized.png",
            "Digitized Figure 6b: NH3-Ar composition effect",
            output_dir,
            "Hold time after reaching 1400 C (min)",
        ),
    ]

    plot_specs = [
        (
            "Figure 4 temperature scan",
            "bed_with_reaction_C",
            "fig4_powder_bed_heating.png",
            "Estimated powder-bed heating curves from Figure 4 conversion",
            "Estimated powder-bed temperature (C)",
            True,
        ),
        (
            "Figure 6a N2-Ar composition scan",
            "bed_with_reaction_C",
            "fig6a_n2_powder_bed_heating.png",
            "Estimated powder-bed heating curves: N2-Ar at 1400 C",
            "Estimated powder-bed temperature (C)",
            True,
        ),
        (
            "Figure 6b NH3-Ar composition scan",
            "bed_with_reaction_C",
            "fig6b_nh3_powder_bed_heating.png",
            "Estimated powder-bed heating curves: NH3-Ar at 1400 C",
            "Estimated powder-bed temperature (C)",
            True,
        ),
        (
            "Figure 4 temperature scan",
            "exotherm_temperature_rise_C",
            "fig4_exotherm_temperature_rise.png",
            "Exothermic temperature rise estimated from Figure 4",
            "Temperature rise above no-reaction bed (C)",
            False,
        ),
        (
            "Figure 6a N2-Ar composition scan",
            "exotherm_temperature_rise_C",
            "fig6a_n2_exotherm_temperature_rise.png",
            "Exothermic temperature rise: N2-Ar composition scan",
            "Temperature rise above no-reaction bed (C)",
            False,
        ),
        (
            "Figure 6b NH3-Ar composition scan",
            "exotherm_temperature_rise_C",
            "fig6b_nh3_exotherm_temperature_rise.png",
            "Exothermic temperature rise: NH3-Ar composition scan",
            "Temperature rise above no-reaction bed (C)",
            False,
        ),
        (
            "Figure 4 temperature scan",
            "heat_generation_W",
            "fig4_heat_generation_rate.png",
            "Heat generation rate estimated from Figure 4 conversion",
            "Heat generation rate (W, per 10 g Si basis)",
            False,
        ),
        (
            "Figure 6a N2-Ar composition scan",
            "heat_generation_W",
            "fig6a_n2_heat_generation_rate.png",
            "Heat generation rate: N2-Ar composition scan",
            "Heat generation rate (W, per 10 g Si basis)",
            False,
        ),
        (
            "Figure 6b NH3-Ar composition scan",
            "heat_generation_W",
            "fig6b_nh3_heat_generation_rate.png",
            "Heat generation rate: NH3-Ar composition scan",
            "Heat generation rate (W, per 10 g Si basis)",
            False,
        ),
    ]
    for source_group, y_column, filename, title, y_label, add_target_lines in plot_specs:
        generated.append(
            plot_group_curves(
                df_sim_1min,
                source_group,
                y_column,
                filename,
                title,
                y_label,
                output_dir,
                add_target_lines=add_target_lines,
            )
        )
    generated.append(plot_representative_full_run(df_sim_1min, output_dir, furnace))
    return generated


def write_model_notes(
    output_dir: Path,
    settings: ModelSettings,
    furnace: FurnaceProgramSettings,
    energy_balance_df: pd.DataFrame,
    correction_count: int,
) -> Path:
    max_energy_error = float(energy_balance_df["heat_balance_relative_error"].max())
    notes = f"""Powder-bed heating curve model based on digitized conversion curves.

Model settings used in this run:
- Initial Si mass basis: {settings.si_mass_g:.2f} g
- Effective heat capacity C_eff: {settings.c_eff_J_per_K:.1f} J/K
- Effective heat transfer UA: {settings.ua_W_per_K:.2f} W/K
- Initial temperature: {furnace.initial_temp_C:.1f} C
- Furnace program: {furnace.first_ramp_rate_C_per_min:g} C/min to {furnace.first_ramp_target_C:g} C, then {furnace.second_ramp_rate_C_per_min:g} C/min to target, then isothermal hold.
- Integration timestep: {settings.dt_min:g} min
- Downsampled CSV interval: {settings.output_interval_min:g} min
- Conversion during the first measured interval is inferred from X(0)=0 to the first digitized point using PCHIP interpolation.
- Raw digitized conversion values are preserved; monotonic corrected values are used for heat generation.
- Monotonic correction count: {correction_count}
- Maximum heat-balance relative error from numerical integration: {max_energy_error:.6g}

Thermochemistry:
- N2 reaction: 3Si + 2N2 -> Si3N4, dH = {reaction_enthalpy_kj_per_mol_product("N2"):.2f} kJ/mol Si3N4.
- NH3 reaction: 3Si + 4NH3 -> Si3N4 + 6H2, dH = {reaction_enthalpy_kj_per_mol_product("NH3"):.2f} kJ/mol Si3N4.
- Heat-generation rates use positive released-heat magnitudes per mol Si converted.

Important limitations:
- These are estimated curves, not measured powder-bed temperatures.
- The paper does not report Si charge mass, bed geometry, crucible mass, measured bed temperature, or UA. Therefore absolute temperature rise is model-dependent.
- For a first-order rescaling, exothermic temperature rise approximately scales with Si mass and inversely with heat removal capacity.
- Gas sensible heat, radiation details, cp(T), reaction during ramp before target, and local thermal runaway inside agglomerates are not explicitly modeled.
"""
    path = output_dir / "README_model_notes.txt"
    path.write_text(notes, encoding="utf-8")
    return path


def write_physics_review(
    output_dir: Path,
    settings: ModelSettings,
    furnace: FurnaceProgramSettings,
    energy_balance_df: pd.DataFrame,
    convergence_df: pd.DataFrame,
) -> Path:
    max_rel = float(energy_balance_df["heat_balance_relative_error"].max())
    failed = energy_balance_df[~energy_balance_df["energy_balance_pass"].astype(bool)]
    status = "PASS" if failed.empty else "CHECK"
    max_temp_diff = float(convergence_df["peak_exotherm_temperature_rise_C_abs_diff"].max())
    max_heat_diff = float(convergence_df["peak_heat_generation_W_rel_diff"].max())
    text = f"""# Physics Review

## Status

{status}

## Governing Equations

- Released heat per mol Si: `q = -dH_rxn * 1000 / 3`.
- Heat generation: `Qdot = q * n_Si0 * dX/dt`, where `dX/dt` is converted from 1/min to 1/s.
- Bed temperature ODE: `C_eff * dT_bed/dt = UA * (T_furnace - T_bed) + Qdot`.
- Exotherm temperature rise: `T_bed_with_reaction - T_bed_no_reaction`.

## Thermochemistry

- N2: `3Si + 2N2 -> Si3N4`, signed dH = {reaction_enthalpy_kj_per_mol_product("N2"):.2f} kJ/mol product, released heat = {released_heat_per_mol_si_J("N2"):.2f} J/mol Si.
- NH3: `3Si + 4NH3 -> Si3N4 + 6H2`, signed dH = {reaction_enthalpy_kj_per_mol_product("NH3"):.2f} kJ/mol product, released heat = {released_heat_per_mol_si_J("NH3"):.2f} J/mol Si.

## Numerical Checks

- Timestep: {settings.dt_min:g} min.
- Explicit Euler stability factor `dt_s * UA / C_eff`: {settings.dt_min * 60.0 * settings.ua_W_per_K / settings.c_eff_J_per_K:.6g}.
- Energy-balance tolerance: {settings.energy_balance_tolerance_rel:.6g}.
- Maximum energy-balance relative error: {max_rel:.6g}.
- Failed energy-balance rows: {len(failed)}.
- Timestep convergence comparison: {settings.dt_min:g} min vs {settings.dt_min / 2.0:g} min.
- Maximum peak exotherm absolute difference: {max_temp_diff:.6g} C.
- Maximum peak heat relative difference: {max_heat_diff:.6g}.

## Assumption Notes

- PCHIP interpolation is applied after monotonic correction of digitized conversion data.
- Any negative derivative values from interpolation are clipped to zero before heat-rate calculation.
- The model assumes reaction heat starts at target-temperature hold time zero.
- Absolute powder-bed temperature is sensitive to `C_eff`, `UA`, and Si mass.

## Furnace Program

- Initial temperature: {furnace.initial_temp_C:g} C.
- Ramp 1: {furnace.first_ramp_rate_C_per_min:g} C/min to {furnace.first_ramp_target_C:g} C.
- Ramp 2: {furnace.second_ramp_rate_C_per_min:g} C/min to target.
"""
    path = output_dir / "physics_review.md"
    path.write_text(text, encoding="utf-8")
    return path


def write_execution_verification_stub(output_dir: Path, generated_files: Sequence[Path]) -> Path:
    names = "\n".join(f"- `{p.name}`" for p in generated_files)
    text = f"""# Execution Verification

This file is generated by the model run. External verification commands should
be recorded after running syntax checks, tests, and CLI smoke checks.

## Generated Files

{names}
"""
    path = output_dir / "execution_verification.md"
    path.write_text(text, encoding="utf-8")
    return path


def copy_source_to_output(output_dir: Path) -> Path | None:
    source = Path(__file__).resolve()
    destination = (output_dir / source.name).resolve()
    if source == destination:
        return None
    shutil.copy2(source, destination)
    return destination


def dependency_versions() -> dict[str, str]:
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "matplotlib": matplotlib.__version__,
        "scipy": scipy.__version__,
    }


def write_manifest(
    output_dir: Path,
    settings: ModelSettings,
    furnace: FurnaceProgramSettings,
    digitized_df: pd.DataFrame,
    correction_count: int,
    energy_balance_df: pd.DataFrame,
    convergence_df: pd.DataFrame,
    generated_files: Sequence[Path],
    zip_path: Path | None,
) -> Path:
    digitized_csv = digitized_df.to_csv(index=False).encode("utf-8")
    manifest = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "model_settings": asdict(settings),
        "furnace_program_settings": asdict(furnace),
        "thermochemistry": {
            "delta_hf_si3n4_alpha_kj_per_mol": DELTA_HF_SI3N4_ALPHA_KJ_PER_MOL,
            "delta_hf_nh3_g_kj_per_mol": DELTA_HF_NH3_G_KJ_PER_MOL,
            "released_heat_n2_J_per_mol_Si": released_heat_per_mol_si_J("N2"),
            "released_heat_nh3_J_per_mol_Si": released_heat_per_mol_si_J("NH3"),
        },
        "dependency_versions": dependency_versions(),
        "digitized_data_sha256": hashlib.sha256(digitized_csv).hexdigest(),
        "monotonic_correction_count": correction_count,
        "energy_balance": {
            "max_relative_error": float(energy_balance_df["heat_balance_relative_error"].max()),
            "all_passed": bool(energy_balance_df["energy_balance_pass"].all()),
        },
        "timestep_convergence": {
            "coarse_dt_min": settings.dt_min,
            "refined_dt_min": settings.dt_min / 2.0,
            "max_peak_exotherm_abs_diff_C": float(
                convergence_df["peak_exotherm_temperature_rise_C_abs_diff"].max()
            ),
            "max_peak_heat_rel_diff": float(
                convergence_df["peak_heat_generation_W_rel_diff"].max()
            ),
        },
        "generated_files": [p.name for p in generated_files],
        "zip_file": str(zip_path) if zip_path else None,
    }
    path = output_dir / "run_manifest.json"
    path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return path


def make_zip_archive(zip_path: Path, files: Sequence[Path], root: Path) -> Path:
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(files):
            if path.exists() and path.is_file():
                archive.write(path, arcname=path.relative_to(root))
    return zip_path


def validate_settings(settings: ModelSettings) -> None:
    euler_factor = settings.dt_min * 60.0 * settings.ua_W_per_K / settings.c_eff_J_per_K
    if euler_factor >= 2.0:
        raise ValueError(
            "Explicit Euler thermal update is unstable: "
            f"dt_s * UA / C_eff = {euler_factor:.6g} >= 2"
        )


def run_model(
    output_dir: Path,
    settings: ModelSettings | None = None,
    furnace: FurnaceProgramSettings | None = None,
    make_zip: bool = False,
) -> dict[str, Path | pd.DataFrame | list[Path]]:
    settings = settings or ModelSettings()
    furnace = furnace or FurnaceProgramSettings()
    validate_settings(settings)
    output_dir.mkdir(parents=True, exist_ok=True)

    conditions = build_conditions()
    digitized_df, correction_df = build_digitized_tables(conditions)

    simulations = [simulate_condition(condition, settings, furnace) for condition in conditions]
    df_sim_full = pd.concat([result.curves for result in simulations], ignore_index=True)
    df_sim_1min = downsample_curves(df_sim_full, settings)
    df_summary = pd.DataFrame([result.summary for result in simulations])
    energy_balance_df = pd.DataFrame([result.energy_balance for result in simulations])
    convergence_df = build_timestep_convergence_table(conditions, df_summary, settings, furnace)

    generated_files: list[Path] = [
        write_csv(digitized_df, output_dir / "digitized_conversion_data.csv"),
        write_csv(correction_df, output_dir / "data_corrections.csv"),
        write_csv(df_sim_full, output_dir / "heating_curve_simulation_full.csv"),
        write_csv(
            df_sim_1min,
            output_dir / f"heating_curve_simulation_{output_interval_label(settings.output_interval_min)}.csv",
        ),
        write_csv(df_summary, output_dir / "summary_peak_results.csv"),
        write_csv(energy_balance_df, output_dir / "energy_balance_checks.csv"),
        write_csv(convergence_df, output_dir / "timestep_convergence_checks.csv"),
    ]
    generated_files.extend(create_plots(digitized_df, df_sim_1min, output_dir, furnace))

    generated_files.append(
        write_model_notes(
            output_dir,
            settings,
            furnace,
            energy_balance_df,
            correction_count=len(correction_df),
        )
    )
    generated_files.append(
        write_physics_review(output_dir, settings, furnace, energy_balance_df, convergence_df)
    )
    source_copy = copy_source_to_output(output_dir)
    if source_copy is not None:
        generated_files.append(source_copy)
    generated_files.append(write_execution_verification_stub(output_dir, generated_files))

    zip_path: Path | None = output_dir.with_suffix(".zip") if make_zip else None
    manifest_path = write_manifest(
        output_dir,
        settings,
        furnace,
        digitized_df,
        correction_count=len(correction_df),
        energy_balance_df=energy_balance_df,
        convergence_df=convergence_df,
        generated_files=generated_files,
        zip_path=zip_path,
    )
    generated_files.append(manifest_path)
    if make_zip:
        make_zip_archive(zip_path, generated_files, output_dir)

    if not bool(energy_balance_df["energy_balance_pass"].all()):
        failures = energy_balance_df.loc[
            ~energy_balance_df["energy_balance_pass"].astype(bool),
            ["source_group", "condition", "heat_balance_relative_error"],
        ]
        raise RuntimeError(f"Energy-balance check failed:\n{failures.to_string(index=False)}")

    return {
        "output_dir": output_dir,
        "generated_files": generated_files,
        "summary": df_summary,
        "energy_balance": energy_balance_df,
        "timestep_convergence": convergence_df,
        "digitized": digitized_df,
    }


def positive_float(value: str) -> float:
    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("value must be positive")
    return parsed


def build_parser() -> argparse.ArgumentParser:
    default_output = Path(__file__).resolve().parent / "outputs"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=default_output)
    parser.add_argument("--zip", dest="make_zip", action="store_true", help="Create a zip archive.")
    parser.add_argument("--si-mass-g", type=positive_float, default=ModelSettings.si_mass_g)
    parser.add_argument("--c-eff", type=positive_float, default=ModelSettings.c_eff_J_per_K)
    parser.add_argument("--ua", type=positive_float, default=ModelSettings.ua_W_per_K)
    parser.add_argument("--dt-min", type=positive_float, default=ModelSettings.dt_min)
    parser.add_argument(
        "--output-interval-min",
        type=positive_float,
        default=ModelSettings.output_interval_min,
    )
    parser.add_argument(
        "--energy-balance-tolerance-rel",
        type=positive_float,
        default=ModelSettings.energy_balance_tolerance_rel,
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    settings = ModelSettings(
        si_mass_g=args.si_mass_g,
        c_eff_J_per_K=args.c_eff,
        ua_W_per_K=args.ua,
        dt_min=args.dt_min,
        output_interval_min=args.output_interval_min,
        energy_balance_tolerance_rel=args.energy_balance_tolerance_rel,
    )
    result = run_model(args.output_dir, settings=settings, make_zip=args.make_zip)
    summary = result["summary"]
    energy_balance = result["energy_balance"]
    output_dir = result["output_dir"]
    print(f"Created outputs in {output_dir}")
    print(
        "Max energy-balance relative error:",
        f"{float(energy_balance['heat_balance_relative_error'].max()):.6g}",
    )
    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
