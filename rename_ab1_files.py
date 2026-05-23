#!/usr/bin/env python3
"""Rename .ab1 files by extracting numeric IDs and direction flags.

Example: 0002_..._(-1)_[EMX1_ON_R].ab1 -> 1-R.ab1

Usage:
    python rename_ab1_files.py [target_dir]
If target_dir is omitted, the current working directory is used.
"""

from __future__ import annotations

import argparse
import os
import re
from pathlib import Path
from typing import Iterable, Tuple

ID_PATTERN = re.compile(r"\(-?\d+\)")
FLAG_PATTERN = re.compile(r"[RF](?=])")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Rename .ab1 files using embedded IDs and direction flags.")
    parser.add_argument("target", nargs="?", default=".", help="Directory containing .ab1 files (default: current directory)")
    return parser.parse_args()


def find_ab1_files(directory: Path) -> Iterable[Path]:
    return directory.glob("*.ab1")


def extract_tokens(name: str) -> Tuple[str | None, str | None]:
    id_match = ID_PATTERN.search(name)
    flag_match = FLAG_PATTERN.findall(name)
    numeric = id_match.group(0)[1:-1] if id_match else None
    flag = flag_match[-1] if flag_match else None  # last R/F before a closing bracket
    return numeric, flag


def main() -> None:
    args = parse_args()
    target_dir = Path(args.target).resolve()
    if not target_dir.is_dir():
        raise SystemExit(f"Directory not found: {target_dir}")

    files = list(find_ab1_files(target_dir))
    if not files:
        print(f"No .ab1 files found in {target_dir}")
        return

    report = []
    for path in files:
        numeric, flag = extract_tokens(path.name)
        if not numeric or not flag:
            report.append((path.name, "skipped", "identifier or flag missing"))
            continue
        try:
            numeric_value = str(abs(int(numeric)))
        except ValueError:
            numeric_value = numeric.lstrip("+-") or numeric
        new_name = f"{numeric_value}-{flag}.ab1"
        new_path = path.with_name(new_name)
        if new_path.exists():
            report.append((path.name, "skipped", f"target exists: {new_name}"))
            continue
        try:
            path.rename(new_path)
            report.append((path.name, "renamed", new_name))
        except OSError as exc:
            report.append((path.name, "error", str(exc)))

    width = max(len(entry[0]) for entry in report) + 2
    print("File".ljust(width), "Status", "Info", sep="\t")
    for name, status, info in report:
        print(name.ljust(width), status, info, sep="\t")


if __name__ == "__main__":
    main()
