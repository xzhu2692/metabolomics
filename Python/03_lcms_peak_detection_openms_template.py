#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
LC-MS peak detection template using OpenMS command-line tools.

This script is a wrapper around OpenMS tools such as:
- FeatureFinderMetabo
- MapAlignerPoseClustering
- FeatureLinkerUnlabeledKD
- TextExporter

OpenMS installation is required.
For production untargeted workflows, XCMS, MZmine, MS-DIAL, or OpenMS can be used.
"""

import argparse
from pathlib import Path
import subprocess
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(description="OpenMS LC-MS peak detection wrapper template.")
    parser.add_argument("--mzml-dir", required=True, help="Directory containing mzML files.")
    parser.add_argument("--output-dir", required=True, help="Output directory.")
    parser.add_argument("--featurefinder", default="FeatureFinderMetabo", help="OpenMS FeatureFinderMetabo executable.")
    parser.add_argument("--mass-trace-detection-noise-threshold-int", type=float, default=10000.0)
    return parser.parse_args()


def run_command(cmd, log_file):
    """Run a command and write log."""
    with open(log_file, "w", encoding="utf-8") as log:
        process = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)
    return process.returncode


def main():
    args = parse_args()
    mzml_dir = Path(args.mzml_dir)
    outdir = Path(args.output_dir)
    featurexml_dir = outdir / "featureXML"
    log_dir = outdir / "logs"
    featurexml_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    mzml_files = sorted(list(mzml_dir.glob("*.mzML")) + list(mzml_dir.glob("*.mzml")))
    records = []

    for mzml in mzml_files:
        out_feature = featurexml_dir / f"{mzml.stem}.featureXML"
        log_file = log_dir / f"{mzml.stem}_FeatureFinderMetabo.log"

        cmd = [
            args.featurefinder,
            "-in", str(mzml),
            "-out", str(out_feature),
            "-algorithm:common:noise_threshold_int", str(args.mass_trace_detection_noise_threshold_int),
        ]

        print(f"Running FeatureFinderMetabo: {mzml.name}")
        code = run_command(cmd, log_file)

        records.append({
            "mzml_file": str(mzml),
            "featurexml_file": str(out_feature),
            "return_code": code,
            "log_file": str(log_file),
        })

    summary = pd.DataFrame(records)
    summary.to_csv(outdir / "openms_featurefinder_summary.csv", index=False)

    print("OpenMS feature detection wrapper finished.")
    print("Next steps usually include retention-time alignment and feature linking.")


if __name__ == "__main__":
    main()
