import unittest

from powder_bed_nitridation import default_config, validate_config
from powder_bed_nitridation.config import ExperimentConfig, ModelConfig


class ConfigSchemaTests(unittest.TestCase):
    def test_default_config_is_valid(self):
        self.assertEqual(validate_config(default_config()), [])

    def test_raw_model_config_is_not_valid_without_explicit_sources(self):
        errors = validate_config(ModelConfig())
        self.assertTrue(any("flow_basis is required" in error for error in errors))
        self.assertTrue(any("parameter_sources.experiment.pressure_bar" in error for error in errors))

    def test_flow_basis_is_required_to_be_explicit(self):
        config = ModelConfig(experiment=ExperimentConfig(flow_basis="bad"))  # type: ignore[arg-type]
        errors = validate_config(config)
        self.assertTrue(any("flow_basis" in error for error in errors))

    def test_actual_flow_requires_temperature_at_validation(self):
        config = default_config()
        actual = ExperimentConfig(
            flow_basis="actual",
            n2_fraction=config.experiment.n2_fraction,
            ar_fraction=config.experiment.ar_fraction,
        )
        errors = validate_config(ModelConfig(experiment=actual, parameter_sources=config.parameter_sources))
        self.assertTrue(any("actual_gas_temperature_K" in error for error in errors))

    def test_gas_fractions_must_sum_to_one(self):
        config = ModelConfig(experiment=ExperimentConfig(n2_fraction=0.8, ar_fraction=0.1))
        errors = validate_config(config)
        self.assertTrue(any("n2_fraction + experiment.ar_fraction" in error for error in errors))

    def test_parameter_sources_have_allowed_values(self):
        config = ModelConfig(parameter_sources={"bed.si_mass_g": "guessed"})  # type: ignore[dict-item]
        errors = validate_config(config)
        self.assertTrue(any("parameter_sources.bed.si_mass_g" in error for error in errors))


if __name__ == "__main__":
    unittest.main()
