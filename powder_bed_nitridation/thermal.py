"""Heat-transfer kernels with explicit sign conventions."""

from __future__ import annotations

STEFAN_BOLTZMANN_W_M2_K4 = 5.670374419e-8


def celsius_to_kelvin(temp_C: float) -> float:
    temp_K = temp_C + 273.15
    if temp_K <= 0:
        raise ValueError("Temperature below absolute zero.")
    return temp_K


def radiation_loss_W(
    bed_temp_C: float,
    refractory_temp_C: float,
    area_m2: float,
    emissivity_eff: float,
    view_factor: float,
) -> float:
    """Return positive heat loss from bed to refractory; negative means radiative gain."""
    if area_m2 < 0:
        raise ValueError("area_m2 cannot be negative.")
    if not 0.0 <= emissivity_eff <= 1.0:
        raise ValueError("emissivity_eff must be within [0, 1].")
    if not 0.0 <= view_factor <= 1.0:
        raise ValueError("view_factor must be within [0, 1].")
    bed_K = celsius_to_kelvin(bed_temp_C)
    refractory_K = celsius_to_kelvin(refractory_temp_C)
    return (
        emissivity_eff
        * STEFAN_BOLTZMANN_W_M2_K4
        * area_m2
        * view_factor
        * (bed_K**4 - refractory_K**4)
    )


def gas_sensible_loss_W(
    molar_flow_mol_s: float,
    cp_molar_J_mol_K: float,
    contact_efficiency: float,
    bed_temp_C: float,
    gas_temp_C: float,
) -> float:
    """Return positive sensible heat loss from bed to gas."""
    if molar_flow_mol_s < 0:
        raise ValueError("molar_flow_mol_s cannot be negative.")
    if cp_molar_J_mol_K < 0:
        raise ValueError("cp_molar_J_mol_K cannot be negative.")
    if not 0.0 <= contact_efficiency <= 1.0:
        raise ValueError("contact_efficiency must be within [0, 1].")
    return contact_efficiency * molar_flow_mol_s * cp_molar_J_mol_K * (bed_temp_C - gas_temp_C)


def conduction_heat_into_bed_W(
    source_temp_C: float,
    bed_temp_C: float,
    resistance_K_per_W: float,
) -> float:
    """Return positive heat flow into bed from a thermal source."""
    if resistance_K_per_W <= 0:
        raise ValueError("resistance_K_per_W must be positive.")
    return (source_temp_C - bed_temp_C) / resistance_K_per_W
