"""Visualization utilities used by staged implementation artifacts."""

from __future__ import annotations

from pathlib import Path
import csv

import matplotlib.pyplot as plt

from .config import ModelConfig
from .gas import mixture_cp_molar_J_mol_K, n2_supply_mol_s, supply_molar_flow_mol_s
from .reactions import n2_consumption_rate_mol_s, reaction_heat_rate_W, si_moles
from .thermal import gas_sensible_loss_W, radiation_loss_W


def plot_stage1_architecture(path: Path | str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(12, 7))
    ax.set_axis_off()

    nodes = {
        "Config\n(JSON)": (0.10, 0.72),
        "Gas flow\nN2/Ar supply": (0.32, 0.84),
        "Thermochemistry\nSi + N2": (0.32, 0.62),
        "Kinetics\nsynthetic/data": (0.32, 0.40),
        "Level 0\nlumped ODE": (0.58, 0.62),
        "Validation\nenergy + N2": (0.80, 0.78),
        "Outputs\nCSV + plots": (0.80, 0.46),
    }
    for label, (x, y) in nodes.items():
        ax.text(
            x,
            y,
            label,
            ha="center",
            va="center",
            fontsize=12,
            bbox={
                "boxstyle": "round,pad=0.45",
                "facecolor": "#f2f6fb",
                "edgecolor": "#315b7d",
                "linewidth": 1.5,
            },
        )

    arrows = [
        ("Config\n(JSON)", "Gas flow\nN2/Ar supply"),
        ("Config\n(JSON)", "Thermochemistry\nSi + N2"),
        ("Config\n(JSON)", "Kinetics\nsynthetic/data"),
        ("Gas flow\nN2/Ar supply", "Level 0\nlumped ODE"),
        ("Thermochemistry\nSi + N2", "Level 0\nlumped ODE"),
        ("Kinetics\nsynthetic/data", "Level 0\nlumped ODE"),
        ("Level 0\nlumped ODE", "Validation\nenergy + N2"),
        ("Level 0\nlumped ODE", "Outputs\nCSV + plots"),
        ("Validation\nenergy + N2", "Outputs\nCSV + plots"),
    ]
    for start, end in arrows:
        x0, y0 = nodes[start]
        x1, y1 = nodes[end]
        ax.annotate(
            "",
            xy=(x1, y1),
            xytext=(x0, y0),
            arrowprops={
                "arrowstyle": "->",
                "color": "#444444",
                "linewidth": 1.3,
                "shrinkA": 42,
                "shrinkB": 42,
                "connectionstyle": "arc3,rad=0.08",
            },
        )

    ax.set_title("Stage 1 Architecture: Config-Driven Nitridation Simulation", fontsize=16)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def write_parameter_provenance_table(config: ModelConfig, path: Path | str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["parameter", "source"])
        for parameter, source in sorted(config.parameter_sources.items()):
            writer.writerow([parameter, source])
    return path


def plot_parameter_provenance(config: ModelConfig, path: Path | str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    counts: dict[str, int] = {}
    for source in config.parameter_sources.values():
        counts[source] = counts.get(source, 0) + 1

    labels = ["measured", "assumed", "synthetic", "calibrated"]
    values = [counts.get(label, 0) for label in labels]
    colors = ["#3a7ca5", "#f2b134", "#d94f45", "#4a9d5b"]

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.bar(labels, values, color=colors, edgecolor="#333333", linewidth=0.8)
    ax.set_ylabel("Parameter count")
    ax.set_title("Stage 1 Parameter Provenance Map")
    ax.grid(axis="y", alpha=0.25)
    for idx, value in enumerate(values):
        ax.text(idx, value + 0.15, str(value), ha="center", va="bottom")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def plot_parameter_provenance_table(config: ModelConfig, path: Path | str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = sorted(config.parameter_sources.items())
    fig_height = max(8.0, 0.28 * len(rows))
    fig, ax = plt.subplots(figsize=(12, fig_height))
    ax.set_axis_off()
    table = ax.table(
        cellText=[[parameter, source] for parameter, source in rows],
        colLabels=["Parameter", "Source"],
        cellLoc="left",
        colWidths=[0.72, 0.18],
        loc="center",
    )
    table.auto_set_font_size(False)
    table.set_fontsize(8)
    table.scale(1, 1.25)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("#d0d0d0")
        if row == 0:
            cell.set_facecolor("#315b7d")
            cell.set_text_props(color="white", weight="bold")
        elif col == 1:
            source = cell.get_text().get_text()
            cell.set_facecolor(
                {
                    "measured": "#dceef8",
                    "assumed": "#fff1c7",
                    "synthetic": "#f8d9d6",
                    "calibrated": "#dff1df",
                }.get(source, "#ffffff")
            )
    ax.set_title("Stage 1 Parameter Provenance Audit Table", fontsize=15, pad=20)
    fig.tight_layout()
    fig.savefig(path, dpi=220)
    plt.close(fig)
    return path


def plot_stage2_physics_kernels(config: ModelConfig, path: Path | str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    bed_area_m2 = 0.150 * 0.050
    temps_C = list(range(900, 1701, 50))
    refractory_C = 1400.0
    molar_flow = supply_molar_flow_mol_s(config.experiment)
    cp_molar = mixture_cp_molar_J_mol_K(
        config.experiment.n2_fraction, config.experiment.ar_fraction
    )
    rad_losses = [
        radiation_loss_W(
            temp,
            refractory_C,
            bed_area_m2,
            config.thermal.radiation_emissivity_eff,
            config.thermal.radiation_view_factor,
        )
        for temp in temps_C
    ]
    gas_losses = [
        gas_sensible_loss_W(
            molar_flow,
            cp_molar,
            config.thermal.gas_contact_efficiency,
            temp,
            25.0,
        )
        for temp in temps_C
    ]

    conversion_rates = [rate / 1_000_000.0 for rate in range(0, 101, 5)]
    n_si0 = si_moles(config.bed.si_mass_g)
    q_rxn = [reaction_heat_rate_W(n_si0, rate) for rate in conversion_rates]
    n2_demand = [n2_consumption_rate_mol_s(n_si0, rate) for rate in conversion_rates]
    n2_supply = n2_supply_mol_s(config.experiment)

    fig, axes = plt.subplots(2, 2, figsize=(13, 8))
    axes[0, 0].plot(temps_C, rad_losses, color="#3a7ca5")
    axes[0, 0].axhline(0, color="#333333", linewidth=0.8)
    axes[0, 0].set_xlabel("Bed temperature (C)")
    axes[0, 0].set_ylabel("Radiation loss (W)")
    axes[0, 0].set_title("Radiation: positive means bed heat loss")
    axes[0, 0].grid(alpha=0.25)

    axes[0, 1].plot(temps_C, gas_losses, color="#f2b134")
    axes[0, 1].axhline(0, color="#333333", linewidth=0.8)
    axes[0, 1].set_xlabel("Bed temperature (C)")
    axes[0, 1].set_ylabel("Gas sensible loss (W)")
    axes[0, 1].set_title("Gas convection/contact loss")
    axes[0, 1].grid(alpha=0.25)

    axes[1, 0].plot(conversion_rates, q_rxn, color="#4a9d5b")
    axes[1, 0].set_xlabel("Conversion rate dX/dt (1/s)")
    axes[1, 0].set_ylabel("Reaction heat (W)")
    axes[1, 0].set_title("Reaction heat generation")
    axes[1, 0].grid(alpha=0.25)

    axes[1, 1].plot(conversion_rates, n2_demand, color="#d94f45", label="N2 demand")
    axes[1, 1].axhline(n2_supply, color="#4a9d5b", linestyle="--", label="N2 supply")
    axes[1, 1].axhline(
        n2_supply * config.thermal.gas_contact_efficiency,
        color="#315b7d",
        linestyle=":",
        label="contact-adjusted N2",
    )
    axes[1, 1].set_xlabel("Conversion rate dX/dt (1/s)")
    axes[1, 1].set_ylabel("N2 molar flow (mol/s)")
    axes[1, 1].set_title("N2 demand vs supply")
    axes[1, 1].legend(loc="upper left")
    axes[1, 1].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def plot_stage3_lumped_run(time_series, path: Path | str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(13, 8))

    axes[0, 0].plot(time_series["time_min"], time_series["furnace_C"], label="furnace")
    axes[0, 0].plot(time_series["time_min"], time_series["bed_C"], label="bed")
    axes[0, 0].set_xlabel("Time (min)")
    axes[0, 0].set_ylabel("Temperature (C)")
    axes[0, 0].set_title("Furnace and bed temperature")
    axes[0, 0].legend()
    axes[0, 0].grid(alpha=0.25)

    axes[0, 1].plot(time_series["time_min"], time_series["conversion_fraction"], color="#4a9d5b")
    axes[0, 1].set_xlabel("Time (min)")
    axes[0, 1].set_ylabel("Conversion fraction")
    axes[0, 1].set_ylim(0, 1)
    axes[0, 1].set_title("Si nitridation conversion")
    axes[0, 1].grid(alpha=0.25)

    heat_cols = [
        ("heat_reaction_W", "reaction"),
        ("heat_conduction_into_bed_W", "conduction into bed"),
        ("heat_radiation_loss_W", "radiation loss"),
        ("heat_gas_loss_W", "gas loss"),
    ]
    for column, label in heat_cols:
        axes[1, 0].plot(time_series["time_min"], time_series[column], label=label)
    axes[1, 0].set_xlabel("Time (min)")
    axes[1, 0].set_ylabel("Heat term (W)")
    axes[1, 0].set_title("Heat-term decomposition")
    axes[1, 0].legend(fontsize=8)
    axes[1, 0].grid(alpha=0.25)

    axes[1, 1].plot(time_series["time_min"], time_series["n2_demand_mol_s"], label="N2 demand")
    axes[1, 1].plot(time_series["time_min"], time_series["n2_supply_mol_s"], "--", label="N2 supply")
    axes[1, 1].plot(
        time_series["time_min"],
        time_series["n2_available_mol_s"],
        ":",
        label="contact-adjusted N2",
    )
    axes[1, 1].set_xlabel("Time (min)")
    axes[1, 1].set_ylabel("N2 molar flow (mol/s)")
    axes[1, 1].set_title("N2 supply and demand")
    axes[1, 1].legend(fontsize=8)
    axes[1, 1].grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path
