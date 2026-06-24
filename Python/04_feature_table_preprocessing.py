#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Preprocess metabolomics feature table.

Steps:
- Match samples between feature table and metadata
- Filter features by missingness
- Impute missing values
- Normalize intensities
- Log transform
- Scale features
- Save processed feature table
"""

import argparse
from pathlib import Path

import pandas as pd
import numpy as np

from utils_metabolomics import (
    get_sample_columns,
    split_feature_metadata,
    filter_missing_values,
    impute_missing_values,
    normalize_total_area,
    normalize_median,
    normalize_pqn,
    log_transform,
    scale_features,
    calculate_qc_rsd,
)


def parse_args():
    parser = argparse.ArgumentParser(description="Preprocess metabolomics feature table.")
    parser.add_argument("--feature-table", required=True, help="Input feature table CSV.")
    parser.add_argument("--metadata", required=True, help="Sample metadata CSV.")
    parser.add_argument("--output", required=True, help="Output processed feature table CSV.")
    parser.add_argument("--feature-id-col", default="feature_id")
    parser.add_argument("--sample-id-col", default="sample_id")
    parser.add_argument("--max-missing-fraction", type=float, default=0.50)
    parser.add_argument("--impute", choices=["half_min", "median", "zero"], default="half_min")
    parser.add_argument("--normalize", choices=["total_area", "median", "pqn", "none"], default="total_area")
    parser.add_argument("--log-base", type=float, default=2.0)
    parser.add_argument("--scaling", choices=["pareto", "autoscale", "center", "none"], default="pareto")
    parser.add_argument("--qc-rsd-threshold", type=float, default=None, help="Optional QC RSD threshold percentage.")
    parser.add_argument("--qc-col", default="is_qc", help="QC indicator column in metadata.")
    return parser.parse_args()


def main():
    args = parse_args()

    feature_table = pd.read_csv(args.feature_table)
    metadata = pd.read_csv(args.metadata)
    metadata[args.sample_id_col] = metadata[args.sample_id_col].astype(str)

    sample_cols = get_sample_columns(feature_table, metadata, sample_id_col=args.sample_id_col)
    if len(sample_cols) == 0:
        raise ValueError("No sample columns matched between feature table and metadata.")

    feature_meta, intensity = split_feature_metadata(feature_table, sample_cols, args.feature_id_col)
    intensity = intensity.apply(pd.to_numeric, errors="coerce")

    initial_n = intensity.shape[0]

    # Filter by missingness.
    intensity = filter_missing_values(intensity, max_missing_fraction=args.max_missing_fraction)
    feature_meta = feature_meta[feature_meta[args.feature_id_col].astype(str).isin(intensity.index)].copy()

    # Optional QC RSD filtering.
    if args.qc_rsd_threshold is not None and args.qc_col in metadata.columns:
        imputed_for_qc = impute_missing_values(intensity, method=args.impute)
        qc_rsd = calculate_qc_rsd(imputed_for_qc, metadata, sample_id_col=args.sample_id_col, qc_col=args.qc_col)
        keep = qc_rsd.index[qc_rsd <= args.qc_rsd_threshold]
        intensity = intensity.loc[intensity.index.intersection(keep)]
        feature_meta = feature_meta[feature_meta[args.feature_id_col].astype(str).isin(intensity.index)].copy()
        qc_rsd.to_csv(Path(args.output).with_name("qc_rsd_all_features.csv"))

    # Impute missing values.
    intensity = impute_missing_values(intensity, method=args.impute)

    # Normalize.
    if args.normalize == "total_area":
        intensity = normalize_total_area(intensity)
    elif args.normalize == "median":
        intensity = normalize_median(intensity)
    elif args.normalize == "pqn":
        intensity = normalize_pqn(intensity)

    # Log transform.
    intensity = log_transform(intensity, base=args.log_base)

    # Scale.
    intensity = scale_features(intensity, method=args.scaling)

    # Merge feature metadata and processed intensity matrix.
    intensity_out = intensity.reset_index().rename(columns={"index": args.feature_id_col})
    out = feature_meta.merge(intensity_out, on=args.feature_id_col, how="inner")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    summary = pd.DataFrame([{
        "initial_features": initial_n,
        "retained_features": intensity.shape[0],
        "samples": intensity.shape[1],
        "normalization": args.normalize,
        "imputation": args.impute,
        "scaling": args.scaling,
    }])
    summary.to_csv(Path(args.output).with_name("preprocessing_summary.csv"), index=False)

    print(f"Processed feature table written to: {args.output}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
