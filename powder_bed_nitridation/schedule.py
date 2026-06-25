"""Furnace schedule utilities."""

from __future__ import annotations

from .config import FurnaceScheduleConfig


def schedule_duration_s(schedule: FurnaceScheduleConfig) -> float:
    current = schedule.initial_C
    elapsed_min = 0.0
    for ramp in schedule.ramps:
        elapsed_min += abs(ramp.target_C - current) / ramp.rate_C_per_min
        current = ramp.target_C
    elapsed_min += schedule.hold_time_min
    return elapsed_min * 60.0


def furnace_temperature_C(time_s: float, schedule: FurnaceScheduleConfig) -> float:
    time_min = max(time_s, 0.0) / 60.0
    current_temp = schedule.initial_C
    elapsed = 0.0
    for ramp in schedule.ramps:
        ramp_duration = abs(ramp.target_C - current_temp) / ramp.rate_C_per_min
        if time_min <= elapsed + ramp_duration:
            direction = 1.0 if ramp.target_C >= current_temp else -1.0
            return current_temp + direction * ramp.rate_C_per_min * (time_min - elapsed)
        elapsed += ramp_duration
        current_temp = ramp.target_C
    return current_temp
