#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Generate QC summaries from mzML files using pymzML.

Metrics:
- Number of spectra
- MS1 spectra count
- MS2 spectra count
- Total ion current summary
- Retention time range
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm
import pymzml


def parse_args():
    parser = argparse.ArgumentParser(description="mzML QC summary.")
    parser.add_argument("--mzml-dir", required=True, help="Directory containing mzML files.")
    parser.add_argument("--metadata", default=None, help="Optional sample metadata CSV.")
    parser.add_argument("--output", required=True, help="Output CSV file.")
    return parser.parse_args()


def summarize_mzml(mzml_path: Path) -> dict:
    """Summarize one mzML file."""
    run = pymzml.run.Reader(str(mzml_path))

    n_spectra = 0
    n_ms1 = 0
    n_ms2 = 0
    tic_values = []
    rt_values = []

    for spectrum in run:
        n_spectra += 1
        ms_level = spectrum.ms_level

        if ms_level == 1:
            n_ms1 += 1
        elif ms_level == 2:
            n_ms2 += 1

        try:
            tic_values.append(float(spectrum.TIC))
        except Exception:
            pass

        try:
            rt_values.append(float(spectrum.scan_time_in_minutes()))
        except Exception:
            pass

    return {
        "file_name": mzml_path.name,
        "mzml_path": str(mzml_path),
        "n_spectra": n_spectra,
        "n_ms1": n_ms1,
        "n_ms2": n_ms2,
        "tic_mean": float(np.mean(tic_values)) if tic_values else np.nan,
        "tic_median": float(np.median(tic_values)) if tic_values else np.nan,
        "tic_sum": float(np.sum(tic_values)) if tic_values else np.nan,
        "rt_min_min": float(np.min(rt_values)) if rt_values else np.nan,
        "rt_max_min": float(np.max(rt_values)) if rt_values else np.nan,
    }


def main():
    args = parse_args()
    mzml_dir = Path(args.mzml_dir)
    mzml_files = sorted(list(mzml_dir.glob("*.mzML")) + list(mzml_dir.glob("*.mzml")))

    records = []
    for mzml in tqdm(mzml_files, desc="Summarizing mzML"):
        try:
            rec = summarize_mzml(mzml)
            rec["status"] = "success"
            rec["error"] = ""
        except Exception as e:
            rec = {
                "file_name": mzml.name,
                "mzml_path": str(mzml),
                "status": "failed",
                "error": str(e),
            }
        records.append(rec)

    qc = pd.DataFrame(records)

    if args.metadata is not None:
        metadata = pd.read_csv(args.metadata)
        if "file_name" in metadata.columns:
            qc = metadata.merge(qc, on="file_name", how="left")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    qc.to_csv(args.output, index=False)

    print(f"mzML QC summary written to: {args.output}")


if __name__ == "__main__":
    main()
