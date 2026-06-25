"""Thermochemistry and stoichiometry for silicon nitridation."""

from __future__ import annotations

SI_MOLAR_MASS_G_PER_MOL = 28.0855
DELTA_H_SI_NITRIDATION_KJ_PER_MOL_SI3N4 = -828.9
N2_MOL_PER_MOL_SI = 2.0 / 3.0
SI_MOL_PER_MOL_SI3N4 = 3.0


def si_moles(si_mass_g: float) -> float:
    if si_mass_g <= 0:
        raise ValueError("si_mass_g must be positive.")
    return si_mass_g / SI_MOLAR_MASS_G_PER_MOL


def released_heat_per_mol_si_J() -> float:
    """Positive heat release magnitude per mol Si converted."""
    return -DELTA_H_SI_NITRIDATION_KJ_PER_MOL_SI3N4 * 1000.0 / SI_MOL_PER_MOL_SI3N4


def reaction_heat_rate_W(si_moles_initial: float, conversion_rate_1_s: float) -> float:
    """Return positive exothermic heat-generation rate in W."""
    if si_moles_initial < 0:
        raise ValueError("si_moles_initial cannot be negative.")
    if conversion_rate_1_s < 0:
        raise ValueError("conversion_rate_1_s cannot be negative.")
    return si_moles_initial * released_heat_per_mol_si_J() * conversion_rate_1_s


def validate_conversion_delta(delta_conversion: float) -> None:
    if delta_conversion < 0:
        raise ValueError("delta_conversion cannot be negative.")
    if delta_conversion > 1:
        raise ValueError("delta_conversion cannot exceed 1.")


def integrated_reaction_heat_J(si_moles_initial: float, delta_conversion: float) -> float:
    if si_moles_initial < 0:
        raise ValueError("si_moles_initial cannot be negative.")
    validate_conversion_delta(delta_conversion)
    return si_moles_initial * released_heat_per_mol_si_J() * delta_conversion


def n2_consumption_rate_mol_s(si_moles_initial: float, conversion_rate_1_s: float) -> float:
    if si_moles_initial < 0:
        raise ValueError("si_moles_initial cannot be negative.")
    if conversion_rate_1_s < 0:
        raise ValueError("conversion_rate_1_s cannot be negative.")
    return N2_MOL_PER_MOL_SI * si_moles_initial * conversion_rate_1_s


def n2_consumed_mol(si_moles_initial: float, delta_conversion: float) -> float:
    if si_moles_initial < 0:
        raise ValueError("si_moles_initial cannot be negative.")
    validate_conversion_delta(delta_conversion)
    return N2_MOL_PER_MOL_SI * si_moles_initial * delta_conversion


def n2_supply_margin_mol_s(
    n2_supply_mol_s: float,
    si_moles_initial: float,
    conversion_rate_1_s: float,
    availability_efficiency: float = 1.0,
) -> float:
    if n2_supply_mol_s < 0:
        raise ValueError("n2_supply_mol_s cannot be negative.")
    if not 0.0 <= availability_efficiency <= 1.0:
        raise ValueError("availability_efficiency must be within [0, 1].")
    available = n2_supply_mol_s * availability_efficiency
    demand = n2_consumption_rate_mol_s(si_moles_initial, conversion_rate_1_s)
    return available - demand


def require_n2_supply_sufficient(
    n2_supply_mol_s: float,
    si_moles_initial: float,
    conversion_rate_1_s: float,
    availability_efficiency: float = 1.0,
) -> None:
    margin = n2_supply_margin_mol_s(
        n2_supply_mol_s,
        si_moles_initial,
        conversion_rate_1_s,
        availability_efficiency,
    )
    if margin < 0:
        raise ValueError(
            "N2 demand exceeds available supply: "
            f"margin={margin:.6g} mol/s. Enable explicit supply-limited kinetics "
            "or reduce the conversion rate."
        )
