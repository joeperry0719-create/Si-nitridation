import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

import powder_bed_heating_model as model


class PowderBedHeatingModelTests(unittest.TestCase):
    def test_furnace_target_reach_time(self):
        self.assertAlmostEqual(model.target_reach_time(1400.0), 177.5)
        self.assertAlmostEqual(model.target_reach_time(1500.0), 197.5)

    def test_furnace_program_values(self):
        furnace = model.FurnaceProgramSettings()
        temps = model.furnace_program([0.0, 97.5, 177.5, 200.0], 1400.0, furnace)
        self.assertEqual(list(temps), [25.0, 1000.0, 1400.0, 1400.0])

    def test_thermochemistry_values(self):
        self.assertAlmostEqual(model.released_heat_per_mol_si_J("N2"), 276300.0)
        self.assertAlmostEqual(model.released_heat_per_mol_si_J("NH3"), 214820.0)

    def test_digitized_correction_audit(self):
        digitized, corrections = model.build_digitized_tables(model.build_conditions())
        self.assertEqual(len(corrections), 1)
        row = corrections.iloc[0]
        self.assertEqual(row["source_group"], "Figure 4 temperature scan")
        self.assertEqual(row["condition"], "1500C")
        self.assertAlmostEqual(row["conversion_fraction_raw"], 0.915)
        self.assertAlmostEqual(row["conversion_fraction_corrected"], 0.92)
        self.assertIn("conversion_fraction_raw", digitized.columns)
        self.assertIn("conversion_fraction_corrected", digitized.columns)

    def test_energy_balance_all_conditions(self):
        settings = model.ModelSettings()
        furnace = model.FurnaceProgramSettings()
        balances = [
            model.simulate_condition(condition, settings, furnace).energy_balance
            for condition in model.build_conditions()
        ]
        balance_df = pd.DataFrame(balances)
        self.assertTrue(balance_df["energy_balance_pass"].all())
        self.assertLessEqual(
            balance_df["heat_balance_relative_error"].max(),
            settings.energy_balance_tolerance_rel,
        )

    def test_import_has_no_filesystem_side_effects(self):
        repo = Path(__file__).resolve().parent
        with tempfile.TemporaryDirectory() as tmp:
            env = os.environ.copy()
            env["PYTHONDONTWRITEBYTECODE"] = "1"
            env["PYTHONPATH"] = str(repo) + os.pathsep + env.get("PYTHONPATH", "")
            completed = subprocess.run(
                [sys.executable, "-c", "import powder_bed_heating_model"],
                cwd=tmp,
                env=env,
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertEqual(completed.stdout, "")
            self.assertEqual(completed.stderr, "")
            self.assertEqual(list(Path(tmp).iterdir()), [])

    def test_clean_output_smoke_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            output_dir = Path(tmp)
            result = model.run_model(output_dir)
            expected = {
                "digitized_conversion_data.csv",
                "data_corrections.csv",
                "heating_curve_simulation_full.csv",
                "heating_curve_simulation_1min.csv",
                "summary_peak_results.csv",
                "energy_balance_checks.csv",
                "timestep_convergence_checks.csv",
                "run_manifest.json",
                "physics_review.md",
                "README_model_notes.txt",
            }
            produced = {path.name for path in result["generated_files"]}
            self.assertTrue(expected.issubset(produced))
            for name in expected:
                path = output_dir / name
                self.assertTrue(path.exists(), name)
                self.assertGreater(path.stat().st_size, 0, name)
            summary = pd.read_csv(output_dir / "summary_peak_results.csv")
            self.assertEqual(len(summary), 12)
            self.assertEqual(
                set(summary["condition"]),
                {
                    "1300C",
                    "1400C",
                    "1500C",
                    "1600C",
                    "35% N2",
                    "55% N2",
                    "75% N2",
                    "95% N2",
                    "35% NH3",
                    "55% NH3",
                    "75% NH3",
                    "95% NH3",
                },
            )


if __name__ == "__main__":
    unittest.main()
