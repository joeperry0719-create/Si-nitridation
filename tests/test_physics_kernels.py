import unittest

from powder_bed_nitridation import default_config
from powder_bed_nitridation.config import ExperimentConfig
from powder_bed_nitridation.gas import (
    mixture_cp_molar_J_mol_K,
    molar_flow_from_ml_min,
    n2_supply_mol_s,
    supply_molar_flow_mol_s,
)
from powder_bed_nitridation.reactions import (
    integrated_reaction_heat_J,
    n2_consumed_mol,
    n2_supply_margin_mol_s,
    reaction_heat_rate_W,
    released_heat_per_mol_si_J,
    require_n2_supply_sufficient,
    si_moles,
)
from powder_bed_nitridation.thermal import (
    STEFAN_BOLTZMANN_W_M2_K4,
    conduction_heat_into_bed_W,
    gas_sensible_loss_W,
    radiation_loss_W,
)


class PhysicsKernelTests(unittest.TestCase):
    def test_reaction_thermochemistry(self):
        self.assertAlmostEqual(released_heat_per_mol_si_J(), 276300.0)
        n_si0 = si_moles(10.0)
        self.assertAlmostEqual(integrated_reaction_heat_J(n_si0, 1.0), n_si0 * 276300.0)
        self.assertAlmostEqual(n2_consumed_mol(n_si0, 1.0), (2.0 / 3.0) * n_si0)
        with self.assertRaises(ValueError):
            integrated_reaction_heat_J(n_si0, 1.01)
        with self.assertRaises(ValueError):
            n2_consumed_mol(n_si0, 1.01)

    def test_reaction_heat_rate_units(self):
        n_si0 = si_moles(10.0)
        rate = 1.0e-5
        self.assertAlmostEqual(reaction_heat_rate_W(n_si0, rate), n_si0 * 276300.0 * rate)

    def test_gas_flow_conversion_and_n2_supply(self):
        molar_flow = molar_flow_from_ml_min(1000.0, 1.01325, 298.15)
        self.assertGreater(molar_flow, 0.0)
        config = default_config()
        self.assertAlmostEqual(n2_supply_mol_s(config.experiment), 0.75 * molar_flow)

    def test_actual_flow_requires_actual_temperature(self):
        actual = ExperimentConfig(
            flow_basis="actual",
            n2_fraction=0.75,
            ar_fraction=0.25,
        )
        with self.assertRaises(ValueError):
            supply_molar_flow_mol_s(actual)
        self.assertGreater(supply_molar_flow_mol_s(actual, actual_temperature_K=1673.15), 0.0)

    def test_mixture_cp(self):
        self.assertAlmostEqual(mixture_cp_molar_J_mol_K(1.0, 0.0), 29.12)
        self.assertAlmostEqual(mixture_cp_molar_J_mol_K(0.0, 1.0), 20.79)

    def test_radiation_limiting_cases(self):
        self.assertAlmostEqual(radiation_loss_W(1400.0, 1400.0, 0.01, 0.8, 0.5), 0.0)
        self.assertGreater(radiation_loss_W(1500.0, 1400.0, 0.01, 0.8, 0.5), 0.0)
        self.assertLess(radiation_loss_W(1300.0, 1400.0, 0.01, 0.8, 0.5), 0.0)
        expected = 0.8 * STEFAN_BOLTZMANN_W_M2_K4 * 0.01 * 0.5 * (
            (1500.0 + 273.15) ** 4 - (1400.0 + 273.15) ** 4
        )
        self.assertAlmostEqual(radiation_loss_W(1500.0, 1400.0, 0.01, 0.8, 0.5), expected)

    def test_gas_and_conduction_limiting_cases(self):
        self.assertAlmostEqual(gas_sensible_loss_W(1.0, 29.0, 0.0, 1400.0, 25.0), 0.0)
        self.assertGreater(gas_sensible_loss_W(1.0e-4, 29.0, 0.2, 1400.0, 25.0), 0.0)
        self.assertGreater(conduction_heat_into_bed_W(1450.0, 1400.0, 10.0), 0.0)
        self.assertLess(conduction_heat_into_bed_W(1350.0, 1400.0, 10.0), 0.0)

    def test_n2_supply_check(self):
        n_si0 = si_moles(10.0)
        self.assertGreater(n2_supply_margin_mol_s(1.0e-3, n_si0, 1.0e-5), 0.0)
        with self.assertRaises(ValueError):
            require_n2_supply_sufficient(1.0e-8, n_si0, 1.0e-4)


if __name__ == "__main__":
    unittest.main()
