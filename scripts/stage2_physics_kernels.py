"""Generate Stage 2 physical-kernel artifacts and visualizations."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from powder_bed_nitridation import default_config
from powder_bed_nitridation.gas import n2_supply_mol_s
from powder_bed_nitridation.reactions import (
    integrated_reaction_heat_J,
    n2_consumed_mol,
    n2_consumption_rate_mol_s,
    released_heat_per_mol_si_J,
    require_n2_supply_sufficient,
    si_moles,
)
from powder_bed_nitridation.thermal import gas_sensible_loss_W, radiation_loss_W
from powder_bed_nitridation.visualization import plot_stage2_physics_kernels


def main() -> int:
    config = default_config()
    reports = ROOT / "reports" / "stage2"
    reports.mkdir(parents=True, exist_ok=True)

    n_si0 = si_moles(config.bed.si_mass_g)
    full_heat_J = integrated_reaction_heat_J(n_si0, 1.0)
    full_n2_mol = n2_consumed_mol(n_si0, 1.0)
    rad_zero = radiation_loss_W(1400.0, 1400.0, 0.01, 0.8, 0.5)
    gas_zero = gas_sensible_loss_W(1.0e-4, 29.0, 0.0, 1400.0, 25.0)
    n2_supply = n2_supply_mol_s(config.experiment)
    representative_conversion_rate_1_s = 1.0e-5
    representative_n2_demand = n2_consumption_rate_mol_s(
        n_si0, representative_conversion_rate_1_s
    )

    errors: list[str] = []
    if abs(released_heat_per_mol_si_J() - 276300.0) > 1e-9:
        errors.append("released heat per mol Si does not match 276300 J/mol.")
    if abs(rad_zero) > 1e-12:
        errors.append("radiation loss is not zero at equal temperatures.")
    if abs(gas_zero) > 1e-12:
        errors.append("gas loss is not zero at zero contact efficiency.")
    if full_heat_J <= 0:
        errors.append("integrated full-conversion reaction heat must be positive.")
    if full_n2_mol <= 0:
        errors.append("full-conversion N2 consumption must be positive.")
    if n2_supply <= 0:
        errors.append("N2 supply must be positive for default config.")
    try:
        require_n2_supply_sufficient(
            n2_supply,
            n_si0,
            representative_conversion_rate_1_s,
            availability_efficiency=config.thermal.gas_contact_efficiency,
        )
    except ValueError as exc:
        errors.append(str(exc))

    plot_stage2_physics_kernels(config, reports / "physical_kernel_curves.png")
    status = {
        "stage": "stage2",
        "status": "PASS" if not errors else "FAIL",
        "errors": errors,
        "checks": {
            "released_heat_J_per_mol_Si": released_heat_per_mol_si_J(),
            "full_conversion_heat_J": full_heat_J,
            "full_conversion_n2_mol": full_n2_mol,
            "default_n2_supply_mol_s": n2_supply,
            "representative_conversion_rate_1_s": representative_conversion_rate_1_s,
            "representative_n2_demand_mol_s": representative_n2_demand,
            "n2_available_after_contact_efficiency_mol_s": n2_supply
            * config.thermal.gas_contact_efficiency,
            "radiation_equal_temperature_W": rad_zero,
            "gas_zero_contact_loss_W": gas_zero,
        },
        "artifacts": [
            "reports/stage2/physical_kernel_curves.png",
            "reports/stage2/kernel_summary.md",
            "reports/stage2/validation_status.json",
        ],
    }
    (reports / "validation_status.json").write_text(
        json.dumps(status, indent=2), encoding="utf-8"
    )
    summary = f"""# Stage 2 Physical Kernel Summary

Status: {status["status"]}

Key values:

- Released heat: {released_heat_per_mol_si_J():.6g} J/mol Si.
- Full-conversion heat for default Si mass: {full_heat_J:.6g} J.
- Full-conversion N2 consumption for default Si mass: {full_n2_mol:.6g} mol.
- Default N2 supply: {n2_supply:.6g} mol/s.
- Representative N2 demand at dX/dt={representative_conversion_rate_1_s:.3g} 1/s: {representative_n2_demand:.6g} mol/s.
- Contact-adjusted available N2: {n2_supply * config.thermal.gas_contact_efficiency:.6g} mol/s.
- Radiation at equal bed/refractory temperature: {rad_zero:.6g} W.
- Gas sensible loss at zero contact efficiency: {gas_zero:.6g} W.

Visualization:

- `reports/stage2/physical_kernel_curves.png`
"""
    (reports / "kernel_summary.md").write_text(summary, encoding="utf-8")
    if errors:
        raise SystemExit("\n".join(errors))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
