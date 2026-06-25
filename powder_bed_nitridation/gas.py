"""Gas mixture and flow utilities for Ar + N2 supply."""

from __future__ import annotations

from .config import ExperimentConfig

R_J_PER_MOL_K = 8.31446261815324
BAR_TO_PA = 100000.0
ML_TO_M3 = 1.0e-6
SECONDS_PER_MIN = 60.0

MOLAR_MASS_KG_PER_MOL = {
    "N2": 28.0134e-3,
    "Ar": 39.948e-3,
}

CP_MOLAR_J_PER_MOL_K = {
    "N2": 29.12,
    "Ar": 20.79,
}


def molar_flow_from_ml_min(
    flow_ml_min: float,
    pressure_bar: float,
    temperature_K: float,
) -> float:
    """Convert a volumetric flow at a stated P,T basis to mol/s."""
    if flow_ml_min < 0:
        raise ValueError("flow_ml_min cannot be negative.")
    if pressure_bar <= 0:
        raise ValueError("pressure_bar must be positive.")
    if temperature_K <= 0:
        raise ValueError("temperature_K must be positive.")
    pressure_pa = pressure_bar * BAR_TO_PA
    volume_m3_s = flow_ml_min * ML_TO_M3 / SECONDS_PER_MIN
    return pressure_pa * volume_m3_s / (R_J_PER_MOL_K * temperature_K)


def supply_molar_flow_mol_s(config: ExperimentConfig, actual_temperature_K: float | None = None) -> float:
    if config.flow_basis == "standard":
        return molar_flow_from_ml_min(
            config.gas_flow_ml_min,
            config.flow_reference_pressure_bar,
            config.flow_reference_temperature_K,
        )
    if config.flow_basis == "actual":
        if actual_temperature_K is None:
            raise ValueError(
                "actual_temperature_K is required when experiment.flow_basis is 'actual'."
            )
        return molar_flow_from_ml_min(
            config.gas_flow_ml_min,
            config.pressure_bar,
            actual_temperature_K,
        )
    raise ValueError("config.flow_basis must be 'standard' or 'actual'.")


def n2_supply_mol_s(config: ExperimentConfig, actual_temperature_K: float | None = None) -> float:
    return config.n2_fraction * supply_molar_flow_mol_s(config, actual_temperature_K)


def mixture_molar_mass_kg_mol(n2_fraction: float, ar_fraction: float) -> float:
    _validate_fractions(n2_fraction, ar_fraction)
    return (
        n2_fraction * MOLAR_MASS_KG_PER_MOL["N2"]
        + ar_fraction * MOLAR_MASS_KG_PER_MOL["Ar"]
    )


def mixture_cp_molar_J_mol_K(n2_fraction: float, ar_fraction: float) -> float:
    _validate_fractions(n2_fraction, ar_fraction)
    return n2_fraction * CP_MOLAR_J_PER_MOL_K["N2"] + ar_fraction * CP_MOLAR_J_PER_MOL_K["Ar"]


def _validate_fractions(n2_fraction: float, ar_fraction: float) -> None:
    if not 0.0 <= n2_fraction <= 1.0:
        raise ValueError("n2_fraction must be within [0, 1].")
    if not 0.0 <= ar_fraction <= 1.0:
        raise ValueError("ar_fraction must be within [0, 1].")
    if abs(n2_fraction + ar_fraction - 1.0) > 1e-9:
        raise ValueError("n2_fraction + ar_fraction must equal 1.")
