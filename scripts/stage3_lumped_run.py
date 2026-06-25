"""Run Stage 3 Level 0 lumped simulation and copy visual reports."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from powder_bed_nitridation import load_config
from powder_bed_nitridation.simulation import write_lumped_outputs


def main() -> int:
    config = load_config(ROOT / "configs" / "example_lumped.json")
    run_dir = ROOT / "runs" / "stage3_lumped_example"
    reports = ROOT / "reports" / "stage3"
    reports.mkdir(parents=True, exist_ok=True)
    paths = write_lumped_outputs(config, run_dir)
    shutil.copy2(paths["plot"], reports / "lumped_run_overview.png")
    summary = json.loads(paths["summary"].read_text(encoding="utf-8"))
    manifest = json.loads(paths["manifest"].read_text(encoding="utf-8"))
    status = {
        "stage": "stage3",
        "status": summary["status"],
        "summary": summary,
        "timestep_convergence": manifest["timestep_convergence"],
        "artifacts": [
            "runs/stage3_lumped_example/time_series.csv",
            "runs/stage3_lumped_example/summary.json",
            "runs/stage3_lumped_example/run_manifest.json",
            "runs/stage3_lumped_example/lumped_run_overview.png",
            "reports/stage3/lumped_run_overview.png",
            "reports/stage3/validation_status.json",
        ],
    }
    (reports / "validation_status.json").write_text(
        json.dumps(status, indent=2), encoding="utf-8"
    )
    if summary["status"] != "PASS":
        raise SystemExit(json.dumps(summary["validation_errors"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
