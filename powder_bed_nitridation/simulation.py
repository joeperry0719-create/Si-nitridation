"""Level 0 lumped thermal reactor simulation."""

from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from .config import ModelConfig, require_valid_config, save_config
from .gas import mixture_cp_molar_J_mol_K, n2_supply_mol_s, supply_molar_flow_mol_s
from .kinetics import synthetic_conversion_rate_1_s
from .reactions import (
    integrated_reaction_heat_J,
    n2_consumption_rate_mol_s,
    reaction_heat_rate_W,
    si_moles,
)
from .schedule import furnace_temperature_C, schedule_duration_s
from .thermal import conduction_heat_into_bed_W, gas_sensible_loss_W, radiation_loss_W


def _trapz(y: np.ndarray, x: np.ndarray) -> float:
    if hasattr(np, "trapezoid"):
        return float(np.trapezoid(y, x))
    return float(np.trapz(y, x))


def resolve_lumped_assumptions(config: ModelConfig) -> tuple[dict[str, float], list[str]]:
    warnings: list[str] = []
    values: dict[str, float] = {}
    if config.thermal.bed_heat_capacity_J_per_K is None:
        values["bed_heat_capacity_J_per_K"] = 300.0
        warnings.append("thermal.bed_heat_capacity_J_per_K missing; using assumed 300 J/K.")
    else:
        values["bed_heat_capacity_J_per_K"] = config.thermal.bed_heat_capacity_J_per_K

    if config.thermal.contact_resistance_K_per_W is None:
        values["contact_resistance_K_per_W"] = 0.5
        warnings.append("thermal.contact_resistance_K_per_W missing; using assumed 0.5 K/W.")
    else:
        values["contact_resistance_K_per_W"] = config.thermal.contact_resistance_K_per_W

    if config.geometry.bed_depth_m is None:
        bed_depth_m = 0.050
        warnings.append("geometry.bed_depth_m missing; using assumed 0.050 m for exposed area.")
    else:
        bed_depth_m = config.geometry.bed_depth_m
    values["exposed_bed_area_m2"] = config.geometry.bed_width_m * bed_depth_m
    values["inlet_gas_temp_C"] = 25.0
    warnings.append("gas inlet/chamber temperature uses assumed 25 C for Stage 3.")
    return values, warnings


def simulate_lumped(
    config: ModelConfig,
    output_interval_s: float = 30.0,
    solver_max_step_s: float = 60.0,
) -> dict[str, Any]:
    require_valid_config(config)
    if config.thermal.model_level != "lumped":
        raise ValueError("Stage 3 only supports thermal.model_level='lumped'.")
    if config.kinetics.mode != "synthetic":
        raise ValueError("Stage 3 implementation currently supports kinetics.mode='synthetic'.")

    assumptions, warnings = resolve_lumped_assumptions(config)
    n_si0 = si_moles(config.bed.si_mass_g)
    total_time_s = schedule_duration_s(config.furnace_schedule)
    diagnostic_interval_s = min(output_interval_s, 30.0)
    output_t_eval = np.arange(0.0, total_time_s + output_interval_s, output_interval_s)
    diagnostic_t_eval = np.arange(0.0, total_time_s + diagnostic_interval_s, diagnostic_interval_s)
    t_eval = np.unique(np.r_[output_t_eval, diagnostic_t_eval, total_time_s])
    t_eval = t_eval[(t_eval >= 0.0) & (t_eval <= total_time_s)]

    gas_molar_flow = supply_molar_flow_mol_s(
        config.experiment, actual_temperature_K=config.experiment.actual_gas_temperature_K
    )
    cp_molar = mixture_cp_molar_J_mol_K(
        config.experiment.n2_fraction, config.experiment.ar_fraction
    )
    n2_supply_total = n2_supply_mol_s(
        config.experiment, actual_temperature_K=config.experiment.actual_gas_temperature_K
    )
    n2_available = n2_supply_total * config.thermal.gas_contact_efficiency
    p_n2_bar = config.experiment.pressure_bar * config.experiment.n2_fraction
    max_rate_by_n2 = n2_available / ((2.0 / 3.0) * n_si0) if n_si0 else 0.0

    def rhs(time_s: float, y: np.ndarray) -> list[float]:
        bed_temp_C = float(y[0])
        conversion = float(y[1])
        if conversion < 0.0 or conversion > config.kinetics.x_max:
            raise RuntimeError(f"Conversion state out of bounds inside solver: {conversion:.12g}")
        furnace_C = furnace_temperature_C(time_s, config.furnace_schedule)
        raw_rate = synthetic_conversion_rate_1_s(
            bed_temp_C, p_n2_bar, conversion, config.kinetics
        )
        if raw_rate > max_rate_by_n2:
            if not config.kinetics.allow_supply_limited_rate:
                raise RuntimeError(
                    "Raw N2 demand exceeds contact-adjusted available supply and "
                    "kinetics.allow_supply_limited_rate is false."
                )
            conversion_rate = max_rate_by_n2
        else:
            conversion_rate = raw_rate
        q_rxn = reaction_heat_rate_W(n_si0, conversion_rate)
        q_cond = conduction_heat_into_bed_W(
            furnace_C,
            bed_temp_C,
            assumptions["contact_resistance_K_per_W"],
        )
        q_rad_loss = radiation_loss_W(
            bed_temp_C,
            furnace_C,
            assumptions["exposed_bed_area_m2"],
            config.thermal.radiation_emissivity_eff,
            config.thermal.radiation_view_factor,
        )
        q_gas_loss = gas_sensible_loss_W(
            gas_molar_flow,
            cp_molar,
            config.thermal.gas_contact_efficiency,
            bed_temp_C,
            assumptions["inlet_gas_temp_C"],
        )
        dTdt = (
            q_cond + q_rxn - q_rad_loss - q_gas_loss
        ) / assumptions["bed_heat_capacity_J_per_K"]
        return [dTdt, conversion_rate]

    def conversion_low_event(_time_s: float, y: np.ndarray) -> float:
        return float(y[1])

    def conversion_high_event(_time_s: float, y: np.ndarray) -> float:
        return config.kinetics.x_max - float(y[1])

    conversion_low_event.terminal = True  # type: ignore[attr-defined]
    conversion_low_event.direction = -1  # type: ignore[attr-defined]
    conversion_high_event.terminal = True  # type: ignore[attr-defined]
    conversion_high_event.direction = -1  # type: ignore[attr-defined]

    result = solve_ivp(
        rhs,
        (0.0, total_time_s),
        [config.furnace_schedule.initial_C, config.bed.initial_conversion],
        t_eval=t_eval,
        method="BDF",
        max_step=solver_max_step_s,
        rtol=1e-6,
        atol=[1e-6, 1e-9],
        events=[conversion_low_event, conversion_high_event],
    )
    if not result.success:
        raise RuntimeError(result.message)
    if any(len(events) for events in result.t_events):
        raise RuntimeError("Solver stopped because conversion state left allowed bounds.")

    rows: list[dict[str, float]] = []
    supply_limited_count = 0
    for time_s, bed_temp_C, conversion_raw in zip(result.t, result.y[0], result.y[1]):
        if conversion_raw < 0.0 or conversion_raw > config.kinetics.x_max:
            raise RuntimeError(f"Sampled conversion state out of bounds: {conversion_raw:.12g}")
        conversion = float(conversion_raw)
        furnace_C = furnace_temperature_C(float(time_s), config.furnace_schedule)
        raw_rate = synthetic_conversion_rate_1_s(
            float(bed_temp_C), p_n2_bar, conversion, config.kinetics
        )
        if raw_rate > max_rate_by_n2:
            if not config.kinetics.allow_supply_limited_rate:
                raise RuntimeError(
                    "Raw N2 demand exceeds contact-adjusted available supply and "
                    "kinetics.allow_supply_limited_rate is false."
                )
            conversion_rate = max_rate_by_n2
        else:
            conversion_rate = raw_rate
        if raw_rate > max_rate_by_n2 * (1.0 + 1e-12):
            supply_limited_count += 1
        q_rxn = reaction_heat_rate_W(n_si0, conversion_rate)
        q_cond = conduction_heat_into_bed_W(
            furnace_C,
            float(bed_temp_C),
            assumptions["contact_resistance_K_per_W"],
        )
        q_rad_loss = radiation_loss_W(
            float(bed_temp_C),
            furnace_C,
            assumptions["exposed_bed_area_m2"],
            config.thermal.radiation_emissivity_eff,
            config.thermal.radiation_view_factor,
        )
        q_gas_loss = gas_sensible_loss_W(
            gas_molar_flow,
            cp_molar,
            config.thermal.gas_contact_efficiency,
            float(bed_temp_C),
            assumptions["inlet_gas_temp_C"],
        )
        rows.append(
            {
                "time_s": float(time_s),
                "time_min": float(time_s) / 60.0,
                "furnace_C": furnace_C,
                "bed_C": float(bed_temp_C),
                "conversion_fraction": conversion,
                "raw_conversion_rate_1_s": raw_rate,
                "conversion_rate_1_s": conversion_rate,
                "heat_reaction_W": q_rxn,
                "heat_conduction_into_bed_W": q_cond,
                "heat_radiation_loss_W": q_rad_loss,
                "heat_gas_loss_W": q_gas_loss,
                "n2_demand_mol_s": n2_consumption_rate_mol_s(n_si0, conversion_rate),
                "n2_supply_mol_s": n2_supply_total,
                "n2_available_mol_s": n2_available,
            }
        )
    df = pd.DataFrame(rows)
    integrated_heat = _trapz(df["heat_reaction_W"].to_numpy(), df["time_s"].to_numpy())
    expected_heat = integrated_reaction_heat_J(n_si0, float(df["conversion_fraction"].iloc[-1]))
    heat_rel_error = abs(integrated_heat - expected_heat) / expected_heat if expected_heat else 0.0
    n2_margin_min = float((df["n2_available_mol_s"] - df["n2_demand_mol_s"]).min())
    validation_errors: list[str] = []
    if heat_rel_error > config.validation.energy_balance_relative_tolerance:
        validation_errors.append(
            f"Energy balance relative error {heat_rel_error:.6g} exceeds tolerance."
        )
    if n2_margin_min < -config.validation.n2_balance_relative_tolerance * max(n2_available, 1e-30):
        validation_errors.append(f"N2 demand exceeds available supply: margin {n2_margin_min:.6g}.")
    if supply_limited_count and config.kinetics.allow_supply_limited_rate:
        warnings.append(
            f"N2 supply-limited rate cap applied at {supply_limited_count} sampled points."
        )

    summary = {
        "status": "PASS" if not validation_errors else "FAIL",
        "warnings": warnings,
        "validation_errors": validation_errors,
        "peak_bed_C": float(df["bed_C"].max()),
        "final_conversion_fraction": float(df["conversion_fraction"].iloc[-1]),
        "integrated_reaction_heat_J": integrated_heat,
        "expected_reaction_heat_J": expected_heat,
        "energy_balance_relative_error": heat_rel_error,
        "min_n2_margin_mol_s": n2_margin_min,
        "supply_limited_points": supply_limited_count,
        "solver_max_step_s": solver_max_step_s,
        "allow_supply_limited_rate": config.kinetics.allow_supply_limited_rate,
        "assumptions": assumptions,
    }
    return {"time_series": df, "summary": summary}


def convergence_check_lumped(config: ModelConfig) -> dict[str, float | bool]:
    coarse = simulate_lumped(config, output_interval_s=60.0, solver_max_step_s=60.0)["summary"]
    refined = simulate_lumped(config, output_interval_s=60.0, solver_max_step_s=30.0)["summary"]
    peak_diff = abs(float(coarse["peak_bed_C"]) - float(refined["peak_bed_C"]))
    conversion_diff = abs(
        float(coarse["final_conversion_fraction"]) - float(refined["final_conversion_fraction"])
    )
    passed = (
        peak_diff <= config.validation.timestep_peak_temperature_tolerance_C
        and conversion_diff <= config.validation.timestep_final_conversion_tolerance
    )
    return {
        "coarse_max_step_s": 60.0,
        "refined_max_step_s": 30.0,
        "peak_bed_temperature_abs_diff_C": peak_diff,
        "final_conversion_abs_diff": conversion_diff,
        "passed": bool(passed),
    }


def write_lumped_outputs(config: ModelConfig, output_dir: Path | str) -> dict[str, Path]:
    from .visualization import plot_stage3_lumped_run

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    result = simulate_lumped(config)
    df: pd.DataFrame = result["time_series"]
    summary = result["summary"]
    convergence = convergence_check_lumped(config)
    if not convergence["passed"]:
        summary["validation_errors"].append("Timestep convergence check failed.")
        summary["status"] = "FAIL"

    paths = {
        "config": save_config(config, output_dir / "config_resolved.json"),
        "time_series": output_dir / "time_series.csv",
        "summary": output_dir / "summary.json",
        "manifest": output_dir / "run_manifest.json",
        "plot": output_dir / "lumped_run_overview.png",
    }
    df.to_csv(paths["time_series"], index=False)
    paths["summary"].write_text(json.dumps(summary, indent=2), encoding="utf-8")
    manifest = {
        "model_level": "lumped",
        "kinetics_mode": config.kinetics.mode,
        "synthetic_kinetics_warning": "Synthetic kinetics are for demonstration, not prediction.",
        "config": asdict(config),
        "summary": summary,
        "timestep_convergence": convergence,
        "generated_files": {key: str(path.name) for key, path in paths.items()},
    }
    paths["manifest"].write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    plot_stage3_lumped_run(df, paths["plot"])
    if summary["status"] != "PASS":
        raise RuntimeError(json.dumps(summary["validation_errors"], indent=2))
    return paths
