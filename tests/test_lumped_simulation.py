import tempfile
import unittest
from pathlib import Path

import pandas as pd

from powder_bed_nitridation import default_config
from powder_bed_nitridation.config import ExperimentConfig, KineticsConfig, ModelConfig, validate_config
from powder_bed_nitridation.schedule import furnace_temperature_C, schedule_duration_s
from powder_bed_nitridation.simulation import (
    convergence_check_lumped,
    simulate_lumped,
    write_lumped_outputs,
)


class LumpedSimulationTests(unittest.TestCase):
    def test_furnace_schedule(self):
        config = default_config()
        self.assertAlmostEqual(furnace_temperature_C(0.0, config.furnace_schedule), 25.0)
        self.assertAlmostEqual(furnace_temperature_C(97.5 * 60.0, config.furnace_schedule), 1000.0)
        self.assertAlmostEqual(furnace_temperature_C(177.5 * 60.0, config.furnace_schedule), 1400.0)
        self.assertGreater(schedule_duration_s(config.furnace_schedule), 0.0)

    def test_lumped_simulation_passes_balances(self):
        result = simulate_lumped(default_config(), output_interval_s=60.0)
        summary = result["summary"]
        self.assertEqual(summary["status"], "PASS")
        self.assertLessEqual(summary["energy_balance_relative_error"], 1.0e-3)
        self.assertGreaterEqual(summary["min_n2_margin_mol_s"], 0.0)
        self.assertEqual(summary["supply_limited_points"], 0)

    def test_lumped_timestep_convergence(self):
        check = convergence_check_lumped(default_config())
        self.assertTrue(check["passed"])
        self.assertLessEqual(check["peak_bed_temperature_abs_diff_C"], 1.0)
        self.assertLessEqual(check["final_conversion_abs_diff"], 1.0e-3)

    def test_supply_limited_mode_must_be_explicit(self):
        config = default_config()
        low_flow = ModelConfig(
            experiment=config.experiment.__class__(
                pressure_bar=config.experiment.pressure_bar,
                flow_basis=config.experiment.flow_basis,
                flow_reference_temperature_K=config.experiment.flow_reference_temperature_K,
                flow_reference_pressure_bar=config.experiment.flow_reference_pressure_bar,
                actual_gas_temperature_K=config.experiment.actual_gas_temperature_K,
                gas_flow_ml_min=1.0,
                n2_fraction=config.experiment.n2_fraction,
                ar_fraction=config.experiment.ar_fraction,
                inlet_pipe_diameter_m=config.experiment.inlet_pipe_diameter_m,
                outlet_pipe_diameter_m=config.experiment.outlet_pipe_diameter_m,
            ),
            furnace_schedule=config.furnace_schedule,
            geometry=config.geometry,
            bed=config.bed,
            thermal=config.thermal,
            kinetics=KineticsConfig(allow_supply_limited_rate=False),
            validation=config.validation,
            parameter_sources=config.parameter_sources,
        )
        with self.assertRaises(RuntimeError):
            simulate_lumped(low_flow, output_interval_s=600.0)

    def test_actual_flow_config_validates_and_runs(self):
        config = default_config()
        actual = ModelConfig(
            experiment=ExperimentConfig(
                pressure_bar=config.experiment.pressure_bar,
                flow_basis="actual",
                flow_reference_temperature_K=config.experiment.flow_reference_temperature_K,
                flow_reference_pressure_bar=config.experiment.flow_reference_pressure_bar,
                actual_gas_temperature_K=1673.15,
                gas_flow_ml_min=config.experiment.gas_flow_ml_min,
                n2_fraction=config.experiment.n2_fraction,
                ar_fraction=config.experiment.ar_fraction,
                inlet_pipe_diameter_m=config.experiment.inlet_pipe_diameter_m,
                outlet_pipe_diameter_m=config.experiment.outlet_pipe_diameter_m,
            ),
            furnace_schedule=config.furnace_schedule,
            geometry=config.geometry,
            bed=config.bed,
            thermal=config.thermal,
            kinetics=config.kinetics,
            validation=config.validation,
            parameter_sources=config.parameter_sources,
        )
        self.assertEqual(validate_config(actual), [])
        result = simulate_lumped(actual, output_interval_s=600.0)
        self.assertEqual(result["summary"]["status"], "PASS")

    def test_write_lumped_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = write_lumped_outputs(default_config(), Path(tmp))
            for path in paths.values():
                self.assertTrue(path.exists(), path)
                self.assertGreater(path.stat().st_size, 0, path)
            df = pd.read_csv(paths["time_series"])
            self.assertIn("bed_C", df.columns)
            self.assertIn("conversion_fraction", df.columns)


if __name__ == "__main__":
    unittest.main()
