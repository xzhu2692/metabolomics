#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Longitudinal/time-series metabolomics analysis template.

This script fits a simple mixed-effects model per feature:
intensity ~ time * group + random intercept for subject

Requires metadata columns:
- sample_id
- subject_id
- time
- group
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from utils_metabolomics import get_sample_columns, split_feature_metadata, benjamini_hochberg


def parse_args():
    parser = argparse.ArgumentParser(description="Longitudinal metabolomics mixed-effects analysis.")
    parser.add_argument("--feature-table", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--feature-id-col", default="feature_id")
    parser.add_argument("--sample-id-col", default="sample_id")
    parser.add_argument("--subject-col", default="subject_id")
    parser.add_argument("--time-col", default="time")
    parser.add_argument("--group-col", default="group")
    return parser.parse_args()


def main():
    args = parse_args()
    feature_table = pd.read_csv(args.feature_table)
    metadata = pd.read_csv(args.metadata)
    metadata[args.sample_id_col] = metadata[args.sample_id_col].astype(str)

    required = {args.subject_col, args.time_col, args.group_col}
    missing = required - set(metadata.columns)
    if missing:
        raise ValueError(f"Metadata missing columns: {missing}")

    sample_cols = get_sample_columns(feature_table, metadata, args.sample_id_col)
    feature_meta, intensity = split_feature_metadata(feature_table, sample_cols, args.feature_id_col)
    intensity = intensity.apply(pd.to_numeric, errors="coerce")

    metadata_idx = metadata.set_index(args.sample_id_col).loc[sample_cols].reset_index()

    records = []

    for feature_id in intensity.index:
        values = intensity.loc[feature_id, sample_cols].values.astype(float)
        df = metadata_idx.copy()
        df["intensity"] = values
        df = df.dropna(subset=["intensity", args.time_col, args.group_col, args.subject_col])

        if df[args.subject_col].nunique() < 3:
            continue

        try:
            model = smf.mixedlm(
                f"intensity ~ {args.time_col} * {args.group_col}",
                df,
                groups=df[args.subject_col],
            )
            fit = model.fit(reml=False, method="lbfgs")

            for term, coef in fit.params.items():
                if term == "Group Var":
                    continue
                records.append({
                    args.feature_id_col: feature_id,
                    "term": term,
                    "coefficient": coef,
                    "p_value": fit.pvalues.get(term, np.nan),
                })

        except Exception as e:
            records.append({
                args.feature_id_col: feature_id,
                "term": "model_failed",
                "coefficient": np.nan,
                "p_value": np.nan,
                "error": str(e),
            })

    out = pd.DataFrame(records)
    if len(out) > 0 and "p_value" in out.columns:
        valid = out["p_value"].notna()
        out.loc[valid, "fdr"] = benjamini_hochberg(out.loc[valid, "p_value"].values)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    print(f"Longitudinal metabolomics results written to: {args.output}")


if __name__ == "__main__":
    main()
