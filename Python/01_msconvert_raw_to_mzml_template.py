#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Convert vendor raw MS files to mzML using ProteoWizard msconvert.

Requirements:
- ProteoWizard installed
- msconvert available in PATH

This script is a wrapper template. Vendor RAW support depends on the operating system
and instrument vendor format.
"""

import argparse
from pathlib import Path
import subprocess
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(description="Convert raw MS files to mzML using msconvert.")
    parser.add_argument("--raw-dir", required=True, help="Directory containing raw files.")
    parser.add_argument("--output-dir", required=True, help="Output mzML directory.")
    parser.add_argument("--msconvert", default="msconvert", help="Path to msconvert executable.")
    parser.add_argument("--filter", default="peakPicking true 1-", help="msconvert filter string.")
    parser.add_argument("--extensions", nargs="+", default=[".raw", ".RAW", ".d", ".wiff"], help="Raw file extensions.")
    return parser.parse_args()


def main():
    args = parse_args()
    raw_dir = Path(args.raw_dir)
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    raw_files = []
    for ext in args.extensions:
        raw_files.extend(raw_dir.rglob(f"*{ext}"))

    records = []

    for raw_file in raw_files:
        print(f"Converting: {raw_file}")
        cmd = [
            args.msconvert,
            str(raw_file),
            "--mzML",
            "--filter",
            args.filter,
            "-o",
            str(outdir),
        ]

        log_file = outdir / f"{raw_file.stem}_msconvert.log"
        with open(log_file, "w", encoding="utf-8") as log:
            process = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)

        records.append({
            "raw_file": str(raw_file),
            "return_code": process.returncode,
            "log_file": str(log_file),
        })

    summary = pd.DataFrame(records)
    summary.to_csv(outdir / "msconvert_summary.csv", index=False)

    print(f"Conversion summary written to: {outdir / 'msconvert_summary.csv'}")


if __name__ == "__main__":
    main()
