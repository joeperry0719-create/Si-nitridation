"""Configuration schema for Si powder bed nitridation simulations.

The schema is deliberately explicit about provenance. Parameters that strongly
affect model predictions should be marked as measured, assumed, synthetic, or
calibrated in the run manifest.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields, is_dataclass
from pathlib import Path
from typing import Any, Literal


FlowBasis = Literal["standard", "actual"]
KineticsMode = Literal["synthetic", "data_driven", "calibrated"]
ModelLevel = Literal["lumped", "one_dimensional"]
Provenance = Literal["measured", "assumed", "synthetic", "calibrated"]

ALLOWED_PROVENANCE = {"measured", "assumed", "synthetic", "calibrated"}
ALLOWED_FLOW_BASIS = {"standard", "actual"}
ALLOWED_KINETICS_MODES = {"synthetic", "data_driven", "calibrated"}
ALLOWED_MODEL_LEVELS = {"lumped", "one_dimensional"}


@dataclass(frozen=True)
class ExperimentConfig:
    pressure_bar: float = 1.02
    flow_basis: FlowBasis | None = None
    flow_reference_temperature_K: float = 298.15
    flow_reference_pressure_bar: float = 1.01325
    actual_gas_temperature_K: float | None = None
    gas_flow_ml_min: float = 1000.0
    n2_fraction: float = 0.75
    ar_fraction: float = 0.25
    inlet_pipe_diameter_m: float = 0.010
    outlet_pipe_diameter_m: float = 0.050


@dataclass(frozen=True)
class RampSegment:
    rate_C_per_min: float
    target_C: float


@dataclass(frozen=True)
class FurnaceScheduleConfig:
    initial_C: float = 25.0
    ramps: tuple[RampSegment, ...] = (
        RampSegment(rate_C_per_min=10.0, target_C=1000.0),
        RampSegment(rate_C_per_min=5.0, target_C=1400.0),
    )
    hold_time_min: float = 600.0
    refractory_temperature_mode: Literal["setpoint", "measured"] = "setpoint"


@dataclass(frozen=True)
class GeometryConfig:
    bed_width_m: float = 0.150
    bed_depth_m: float | None = None
    bed_height_m: float | None = None
    crucible_material: str = "BN"
    refractory_inner_width_m: float = 0.250


@dataclass(frozen=True)
class BedConfig:
    si_mass_g: float = 10.0
    porosity: float = 0.85
    particle_diameter_m: float | None = None
    initial_conversion: float = 0.0


@dataclass(frozen=True)
class ThermalConfig:
    model_level: ModelLevel = "lumped"
    bed_heat_capacity_J_per_K: float | None = None
    effective_k_W_m_K: float | None = None
    radiation_emissivity_eff: float = 0.8
    radiation_view_factor: float = 0.5
    gas_contact_efficiency: float = 0.2
    contact_resistance_K_per_W: float | None = None


@dataclass(frozen=True)
class KineticsConfig:
    mode: KineticsMode = "synthetic"
    k0_1_s: float = 1.0e5
    activation_energy_J_mol: float = 250000.0
    n2_order: float = 1.0
    conversion_order: float = 1.0
    diffusion_exponent: float = 1.0
    x_max: float = 0.92
    conversion_data_path: str | None = None
    allow_supply_limited_rate: bool = True


@dataclass(frozen=True)
class ValidationConfig:
    energy_balance_relative_tolerance: float = 1.0e-3
    n2_balance_relative_tolerance: float = 1.0e-3
    timestep_peak_temperature_tolerance_C: float = 1.0
    timestep_final_conversion_tolerance: float = 1.0e-3
    mesh_peak_temperature_tolerance_C: float = 1.0
    mesh_final_conversion_tolerance: float = 1.0e-3


@dataclass(frozen=True)
class ModelConfig:
    experiment: ExperimentConfig = field(default_factory=ExperimentConfig)
    furnace_schedule: FurnaceScheduleConfig = field(default_factory=FurnaceScheduleConfig)
    geometry: GeometryConfig = field(default_factory=GeometryConfig)
    bed: BedConfig = field(default_factory=BedConfig)
    thermal: ThermalConfig = field(default_factory=ThermalConfig)
    kinetics: KineticsConfig = field(default_factory=KineticsConfig)
    validation: ValidationConfig = field(default_factory=ValidationConfig)
    parameter_sources: dict[str, Provenance] = field(default_factory=dict)


def default_parameter_sources() -> dict[str, Provenance]:
    return {
        "experiment.pressure_bar": "assumed",
        "experiment.flow_basis": "assumed",
        "experiment.flow_reference_temperature_K": "assumed",
        "experiment.flow_reference_pressure_bar": "assumed",
        "experiment.actual_gas_temperature_K": "assumed",
        "experiment.gas_flow_ml_min": "assumed",
        "experiment.n2_fraction": "assumed",
        "experiment.ar_fraction": "assumed",
        "experiment.inlet_pipe_diameter_m": "assumed",
        "experiment.outlet_pipe_diameter_m": "assumed",
        "furnace_schedule.initial_C": "assumed",
        "furnace_schedule.ramps": "assumed",
        "furnace_schedule.hold_time_min": "assumed",
        "furnace_schedule.refractory_temperature_mode": "assumed",
        "geometry.bed_width_m": "assumed",
        "geometry.bed_depth_m": "assumed",
        "geometry.bed_height_m": "assumed",
        "geometry.crucible_material": "assumed",
        "geometry.refractory_inner_width_m": "assumed",
        "bed.si_mass_g": "assumed",
        "bed.porosity": "assumed",
        "bed.particle_diameter_m": "assumed",
        "bed.initial_conversion": "assumed",
        "thermal.model_level": "assumed",
        "thermal.bed_heat_capacity_J_per_K": "assumed",
        "thermal.effective_k_W_m_K": "assumed",
        "thermal.radiation_emissivity_eff": "assumed",
        "thermal.radiation_view_factor": "assumed",
        "thermal.gas_contact_efficiency": "assumed",
        "thermal.contact_resistance_K_per_W": "assumed",
        "kinetics.mode": "synthetic",
        "kinetics.k0_1_s": "synthetic",
        "kinetics.activation_energy_J_mol": "synthetic",
        "kinetics.n2_order": "synthetic",
        "kinetics.conversion_order": "synthetic",
        "kinetics.diffusion_exponent": "synthetic",
        "kinetics.x_max": "synthetic",
        "kinetics.conversion_data_path": "synthetic",
        "kinetics.allow_supply_limited_rate": "assumed",
        "validation.energy_balance_relative_tolerance": "assumed",
        "validation.n2_balance_relative_tolerance": "assumed",
        "validation.timestep_peak_temperature_tolerance_C": "assumed",
        "validation.timestep_final_conversion_tolerance": "assumed",
        "validation.mesh_peak_temperature_tolerance_C": "assumed",
        "validation.mesh_final_conversion_tolerance": "assumed",
    }


def default_config() -> ModelConfig:
    return ModelConfig(
        experiment=ExperimentConfig(flow_basis="standard"),
        parameter_sources=default_parameter_sources(),
    )


def _coerce_dataclass(cls: type[Any], value: dict[str, Any]) -> Any:
    kwargs: dict[str, Any] = {}
    for item in fields(cls):
        if item.name not in value:
            continue
        raw = value[item.name]
        if item.name == "ramps" and cls is FurnaceScheduleConfig:
            kwargs[item.name] = tuple(RampSegment(**segment) for segment in raw)
        else:
            kwargs[item.name] = raw
    return cls(**kwargs)


def model_config_from_dict(value: dict[str, Any]) -> ModelConfig:
    sources = default_parameter_sources()
    sources.update(value.get("parameter_sources", {}))
    return ModelConfig(
        experiment=_coerce_dataclass(ExperimentConfig, value.get("experiment", {})),
        furnace_schedule=_coerce_dataclass(
            FurnaceScheduleConfig, value.get("furnace_schedule", {})
        ),
        geometry=_coerce_dataclass(GeometryConfig, value.get("geometry", {})),
        bed=_coerce_dataclass(BedConfig, value.get("bed", {})),
        thermal=_coerce_dataclass(ThermalConfig, value.get("thermal", {})),
        kinetics=_coerce_dataclass(KineticsConfig, value.get("kinetics", {})),
        validation=_coerce_dataclass(ValidationConfig, value.get("validation", {})),
        parameter_sources=sources,
    )


def load_config(path: Path | str) -> ModelConfig:
    path = Path(path)
    with path.open("r", encoding="utf-8") as handle:
        data = json.load(handle)
    return model_config_from_dict(data)


def _to_jsonable(value: Any) -> Any:
    if is_dataclass(value):
        return {key: _to_jsonable(item) for key, item in asdict(value).items()}
    if isinstance(value, tuple):
        return [_to_jsonable(item) for item in value]
    if isinstance(value, dict):
        return {key: _to_jsonable(item) for key, item in value.items()}
    return value


def save_config(config: ModelConfig, path: Path | str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_to_jsonable(config), indent=2), encoding="utf-8")
    return path


def validate_config(config: ModelConfig) -> list[str]:
    errors: list[str] = []
    experiment = config.experiment
    bed = config.bed
    thermal = config.thermal
    kinetics = config.kinetics
    validation = config.validation

    if experiment.flow_basis is None:
        errors.append("experiment.flow_basis is required; use 'standard' or 'actual'.")
    elif experiment.flow_basis not in ALLOWED_FLOW_BASIS:
        errors.append("experiment.flow_basis must be 'standard' or 'actual'.")
    elif experiment.flow_basis == "actual" and experiment.actual_gas_temperature_K is None:
        errors.append("experiment.actual_gas_temperature_K is required when flow_basis is 'actual'.")
    if experiment.pressure_bar <= 0:
        errors.append("experiment.pressure_bar must be positive.")
    if experiment.flow_reference_temperature_K <= 0:
        errors.append("experiment.flow_reference_temperature_K must be positive.")
    if experiment.actual_gas_temperature_K is not None and experiment.actual_gas_temperature_K <= 0:
        errors.append("experiment.actual_gas_temperature_K must be positive when provided.")
    if experiment.flow_reference_pressure_bar <= 0:
        errors.append("experiment.flow_reference_pressure_bar must be positive.")
    if experiment.gas_flow_ml_min <= 0:
        errors.append("experiment.gas_flow_ml_min must be positive.")
    if not 0.0 <= experiment.n2_fraction <= 1.0:
        errors.append("experiment.n2_fraction must be within [0, 1].")
    if not 0.0 <= experiment.ar_fraction <= 1.0:
        errors.append("experiment.ar_fraction must be within [0, 1].")
    if abs(experiment.n2_fraction + experiment.ar_fraction - 1.0) > 1e-9:
        errors.append("experiment.n2_fraction + experiment.ar_fraction must equal 1.")

    for idx, ramp in enumerate(config.furnace_schedule.ramps):
        if ramp.rate_C_per_min <= 0:
            errors.append(f"furnace_schedule.ramps[{idx}].rate_C_per_min must be positive.")

    if config.geometry.bed_width_m <= 0:
        errors.append("geometry.bed_width_m must be positive.")
    if config.geometry.refractory_inner_width_m <= 0:
        errors.append("geometry.refractory_inner_width_m must be positive.")
    if bed.si_mass_g <= 0:
        errors.append("bed.si_mass_g must be positive.")
    if not 0.0 <= bed.porosity < 1.0:
        errors.append("bed.porosity must be within [0, 1).")
    if not 0.0 <= bed.initial_conversion <= 1.0:
        errors.append("bed.initial_conversion must be within [0, 1].")

    if thermal.model_level not in ALLOWED_MODEL_LEVELS:
        errors.append("thermal.model_level must be 'lumped' or 'one_dimensional'.")
    if not 0.0 <= thermal.radiation_emissivity_eff <= 1.0:
        errors.append("thermal.radiation_emissivity_eff must be within [0, 1].")
    if not 0.0 <= thermal.radiation_view_factor <= 1.0:
        errors.append("thermal.radiation_view_factor must be within [0, 1].")
    if not 0.0 <= thermal.gas_contact_efficiency <= 1.0:
        errors.append("thermal.gas_contact_efficiency must be within [0, 1].")

    if kinetics.mode not in ALLOWED_KINETICS_MODES:
        errors.append("kinetics.mode must be synthetic, data_driven, or calibrated.")
    if kinetics.mode in {"data_driven", "calibrated"} and not kinetics.conversion_data_path:
        errors.append("kinetics.conversion_data_path is required for data-driven or calibrated mode.")
    if kinetics.x_max <= 0 or kinetics.x_max > 1:
        errors.append("kinetics.x_max must be within (0, 1].")
    if kinetics.activation_energy_J_mol < 0:
        errors.append("kinetics.activation_energy_J_mol cannot be negative.")

    for name, tolerance in asdict(validation).items():
        if tolerance <= 0:
            errors.append(f"validation.{name} must be positive.")

    required_sources = default_parameter_sources()
    for parameter in required_sources:
        if parameter not in config.parameter_sources:
            errors.append(f"parameter_sources.{parameter} is required.")

    for parameter, source in config.parameter_sources.items():
        if source not in ALLOWED_PROVENANCE:
            errors.append(
                f"parameter_sources.{parameter} must be one of {sorted(ALLOWED_PROVENANCE)}."
            )
    return errors


def require_valid_config(config: ModelConfig) -> None:
    errors = validate_config(config)
    if errors:
        joined = "\n".join(f"- {error}" for error in errors)
        raise ValueError(f"Invalid nitridation simulation config:\n{joined}")
