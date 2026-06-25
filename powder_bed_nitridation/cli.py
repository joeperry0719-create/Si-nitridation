"""Command-line interface for nitridation simulations."""

from __future__ import annotations

import argparse
from pathlib import Path

from .config import default_config, load_config, save_config, validate_config


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Si powder bed nitridation simulation")
    subparsers = parser.add_subparsers(dest="command", required=True)

    validate = subparsers.add_parser("validate-config")
    validate.add_argument("--config", type=Path, required=True)

    write_default = subparsers.add_parser("write-default-config")
    write_default.add_argument("--output", type=Path, required=True)

    run = subparsers.add_parser("run")
    run.add_argument("--config", type=Path, required=True)
    run.add_argument("--output-dir", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "write-default-config":
        save_config(default_config(), args.output)
        print(args.output)
        return 0

    if args.command == "validate-config":
        config = load_config(args.config)
        errors = validate_config(config)
        if errors:
            for error in errors:
                print(error)
            return 1
        print("PASS")
        return 0

    if args.command == "run":
        from .simulation import write_lumped_outputs

        config = load_config(args.config)
        paths = write_lumped_outputs(config, args.output_dir)
        for key, path in paths.items():
            print(f"{key}: {path}")
        return 0

    parser.error(f"Unknown command {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
