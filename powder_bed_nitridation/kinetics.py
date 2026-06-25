"""Conversion-rate models for Si nitridation."""

from __future__ import annotations

import math

from .config import KineticsConfig

R_J_PER_MOL_K = 8.31446261815324


def synthetic_conversion_rate_1_s(
    bed_temp_C: float,
    p_n2_bar: float,
    conversion: float,
    kinetics: KineticsConfig,
) -> float:
    """Arrhenius-style placeholder kinetics, explicitly non-predictive."""
    if conversion < 0:
        raise ValueError("conversion cannot be negative.")
    if p_n2_bar < 0:
        raise ValueError("p_n2_bar cannot be negative.")
    if conversion >= kinetics.x_max:
        return 0.0
    temp_K = bed_temp_C + 273.15
    if temp_K <= 0:
        raise ValueError("Temperature below absolute zero.")
    pressure_factor = p_n2_bar ** kinetics.n2_order
    conversion_factor = max(1.0 - conversion, 0.0) ** kinetics.conversion_order
    diffusion_factor = max(1.0 - conversion / kinetics.x_max, 0.0) ** kinetics.diffusion_exponent
    rate = (
        kinetics.k0_1_s
        * math.exp(-kinetics.activation_energy_J_mol / (R_J_PER_MOL_K * temp_K))
        * pressure_factor
        * conversion_factor
        * diffusion_factor
    )
    return max(rate, 0.0)
