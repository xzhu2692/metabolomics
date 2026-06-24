#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Create integrated metabolomics report tables.

Merges:
- differential analysis
- metabolite annotation
- pathway information
"""

import argparse
from pathlib import Path

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(description="Create metabolomics report tables.")
    parser.add_argument("--differential", required=True, help="Differential metabolomics CSV.")
    parser.add_argument("--annotation", default=None, help="Annotation CSV.")
    parser.add_argument("--output", required=True, help="Output report CSV.")
    parser.add_argument("--feature-id-col", default="feature_id")
    return parser.parse_args()


def main():
    args = parse_args()
    diff = pd.read_csv(args.differential)

    report = diff.copy()

    if args.annotation is not None:
        anno = pd.read_csv(args.annotation)
        if args.feature_id_col in anno.columns:
            # Keep best annotation by absolute mz error if available.
            if "mz_error_ppm" in anno.columns:
                anno = anno.sort_values("mz_error_ppm", key=lambda s: s.abs())
            anno_best = anno.groupby(args.feature_id_col).head(1)
            report = report.merge(anno_best, on=args.feature_id_col, how="left", suffixes=("", "_annotation"))

    # Add simple significance label.
    if "welch_t_fdr" in report.columns and "log2_fold_change" in report.columns:
        report["significance_label"] = "not_significant"
        report.loc[
            (report["welch_t_fdr"] < 0.05) & (report["log2_fold_change"] > 0),
            "significance_label"
        ] = "up_in_case"
        report.loc[
            (report["welch_t_fdr"] < 0.05) & (report["log2_fold_change"] < 0),
            "significance_label"
        ] = "down_in_case"

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    report.to_csv(args.output, index=False)

    print(f"Integrated report table written to: {args.output}")


if __name__ == "__main__":
    main()
