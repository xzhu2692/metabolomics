#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Univariate differential metabolomics analysis.

Calculates:
- Group means
- Fold change
- log2 fold change
- Welch t-test
- Mann-Whitney U test
- Benjamini-Hochberg FDR
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from utils_metabolomics import get_sample_columns, split_feature_metadata, benjamini_hochberg, fold_change


def parse_args():
    parser = argparse.ArgumentParser(description="Differential metabolomics analysis.")
    parser.add_argument("--feature-table", required=True, help="Processed feature table CSV.")
    parser.add_argument("--metadata", required=True, help="Sample metadata CSV.")
    parser.add_argument("--group-col", default="group", help="Group column.")
    parser.add_argument("--case", required=True, help="Case group name.")
    parser.add_argument("--control", required=True, help="Control group name.")
    parser.add_argument("--output", required=True, help="Output CSV.")
    parser.add_argument("--feature-id-col", default="feature_id")
    parser.add_argument("--sample-id-col", default="sample_id")
    return parser.parse_args()


def main():
    args = parse_args()
    feature_table = pd.read_csv(args.feature_table)
    metadata = pd.read_csv(args.metadata)
    metadata[args.sample_id_col] = metadata[args.sample_id_col].astype(str)

    sample_cols = get_sample_columns(feature_table, metadata, args.sample_id_col)
    feature_meta, intensity = split_feature_metadata(feature_table, sample_cols, args.feature_id_col)
    intensity = intensity.apply(pd.to_numeric, errors="coerce")

    metadata_idx = metadata.set_index(args.sample_id_col)
    case_samples = metadata_idx.index[metadata_idx[args.group_col].astype(str) == args.case].tolist()
    control_samples = metadata_idx.index[metadata_idx[args.group_col].astype(str) == args.control].tolist()

    case_samples = [s for s in case_samples if s in intensity.columns]
    control_samples = [s for s in control_samples if s in intensity.columns]

    if len(case_samples) < 2 or len(control_samples) < 2:
        raise ValueError("At least two samples per group are recommended for testing.")

    records = []

    for feature_id in intensity.index:
        case_values = intensity.loc[feature_id, case_samples].values.astype(float)
        control_values = intensity.loc[feature_id, control_samples].values.astype(float)

        fc = fold_change(case_values, control_values)
        log2fc = np.log2(fc) if pd.notna(fc) and fc > 0 else np.nan

        try:
            t_p = stats.ttest_ind(case_values, control_values, equal_var=False, nan_policy="omit").pvalue
        except Exception:
            t_p = np.nan

        try:
            u_p = stats.mannwhitneyu(case_values, control_values, alternative="two-sided").pvalue
        except Exception:
            u_p = np.nan

        records.append({
            args.feature_id_col: feature_id,
            "case_mean": np.nanmean(case_values),
            "control_mean": np.nanmean(control_values),
            "fold_change": fc,
            "log2_fold_change": log2fc,
            "welch_t_pvalue": t_p,
            "mannwhitney_pvalue": u_p,
        })

    result = pd.DataFrame(records)
    result["welch_t_fdr"] = benjamini_hochberg(result["welch_t_pvalue"].fillna(1).values)
    result["mannwhitney_fdr"] = benjamini_hochberg(result["mannwhitney_pvalue"].fillna(1).values)

    out = feature_meta.merge(result, on=args.feature_id_col, how="right")
    out = out.sort_values("welch_t_fdr")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    print(f"Differential metabolomics results written to: {args.output}")


if __name__ == "__main__":
    main()
