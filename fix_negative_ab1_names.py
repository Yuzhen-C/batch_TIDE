#!/usr/bin/env python3
"""Normalize already-renamed .ab1 files that use the pattern '<id>-<flag>.ab1'.
If the id still contains a leading minus sign (e.g. -1-R.ab1), rename it to the
absolute value (1-R.ab1). Existing files with the desired name are skipped.

Usage:
    python fix_negative_ab1_names.py [target_dir]
If target_dir is omitted, the current working directory is used.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

PATTERN = re.compile(r"^(?P<sign>-?)(?P<num>\d+)-(?P<flag>[RF])\.ab1$")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Remove leading minus signs from simplified .ab1 names.")
    parser.add_argument("target", nargs="?", default=".", help="Directory containing .ab1 files (default: current directory)")
    return parser.parse_args()


def normalize_name(path: Path) -> tuple[str, str] | None:
    match = PATTERN.match(path.name)
    if not match or not match.group("sign"):
        return None
    new_name = f"{match.group('num')}-{match.group('flag')}.ab1"
    return path.name, new_name


def main() -> None:
    args = parse_args()
    directory = Path(args.target).resolve()
    if not directory.is_dir():
        raise SystemExit(f"Directory not found: {directory}")

    report = []
    for path in directory.glob("*.ab1"):
        replacement = normalize_name(path)
        if not replacement:
            continue
        old_name, new_name = replacement
        new_path = path.with_name(new_name)
        if new_path.exists():
            report.append((old_name, "skipped", f"target exists: {new_name}"))
            continue
        try:
            path.rename(new_path)
            report.append((old_name, "renamed", new_name))
        except OSError as exc:
            report.append((old_name, "error", str(exc)))

    if not report:
        print("No negatively prefixed .ab1 files found.")
        return

    width = max(len(entry[0]) for entry in report) + 2
    print("File".ljust(width), "Status", "Info", sep="\t")
    for name, status, info in report:
        print(name.ljust(width), status, info, sep="\t")


if __name__ == "__main__":
    main()
