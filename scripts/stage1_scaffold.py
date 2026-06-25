"""Generate Stage 1 scaffold artifacts and visualizations."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from powder_bed_nitridation import default_config, save_config, validate_config
from powder_bed_nitridation.visualization import (
    plot_parameter_provenance,
    plot_parameter_provenance_table,
    plot_stage1_architecture,
    write_parameter_provenance_table,
)


def main() -> int:
    root = ROOT
    reports = root / "reports" / "stage1"
    config = default_config()
    errors = validate_config(config)
    reports.mkdir(parents=True, exist_ok=True)

    save_config(config, root / "configs" / "example_lumped.json")
    (reports / "validation_status.json").write_text(
        json.dumps(
            {
                "stage": "stage1",
                "status": "PASS" if not errors else "FAIL",
                "errors": errors,
                "artifacts": [
                    "configs/example_lumped.json",
                    "reports/stage1/model_architecture.png",
                    "reports/stage1/parameter_provenance.png",
                    "reports/stage1/parameter_provenance_table.csv",
                    "reports/stage1/parameter_provenance_table.png",
                    "reports/stage1/config_summary.md",
                ],
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    plot_stage1_architecture(reports / "model_architecture.png")
    plot_parameter_provenance(config, reports / "parameter_provenance.png")
    write_parameter_provenance_table(config, reports / "parameter_provenance_table.csv")
    plot_parameter_provenance_table(config, reports / "parameter_provenance_table.png")

    summary = """# Stage 1 Scaffold Summary

Status: {status}

Artifacts:

- `configs/example_lumped.json`
- `reports/stage1/model_architecture.png`
- `reports/stage1/parameter_provenance.png`
- `reports/stage1/parameter_provenance_table.csv`
- `reports/stage1/parameter_provenance_table.png`
- `reports/stage1/validation_status.json`

Key checks:

- Explicit `flow_basis` field is present.
- Validation tolerances are explicit.
- High-impact parameters carry provenance labels.
- Stage 1 contains no solver-side effects on import.
""".format(status="PASS" if not errors else "FAIL")
    (reports / "config_summary.md").write_text(summary, encoding="utf-8")
    if errors:
        raise SystemExit("\n".join(errors))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
