#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Targeted metabolomics quantification template.

Input:
- Peak area table for analytes and internal standards
- Calibration table with known concentrations

This template supports:
- Internal standard normalization
- Linear calibration curve
- Concentration prediction
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression


def parse_args():
    parser = argparse.ArgumentParser(description="Targeted metabolomics quantification.")
    parser.add_argument("--peak-table", required=True, help="CSV with sample_id, analyte, peak_area, internal_standard_area.")
    parser.add_argument("--calibration-table", required=True, help="CSV with analyte, concentration, response_ratio.")
    parser.add_argument("--output", required=True, help="Output quantified concentration CSV.")
    return parser.parse_args()


def main():
    args = parse_args()
    peaks = pd.read_csv(args.peak_table)
    cal = pd.read_csv(args.calibration_table)

    required_peaks = {"sample_id", "analyte", "peak_area", "internal_standard_area"}
    required_cal = {"analyte", "concentration", "response_ratio"}

    if required_peaks - set(peaks.columns):
        raise ValueError(f"Peak table missing columns: {required_peaks - set(peaks.columns)}")
    if required_cal - set(cal.columns):
        raise ValueError(f"Calibration table missing columns: {required_cal - set(cal.columns)}")

    peaks["response_ratio"] = peaks["peak_area"] / peaks["internal_standard_area"].replace(0, np.nan)

    records = []
    model_records = []

    for analyte, group in cal.groupby("analyte"):
        sub_peaks = peaks[peaks["analyte"] == analyte].copy()
        if len(sub_peaks) == 0:
            continue

        X = group[["response_ratio"]].values
        y = group["concentration"].values

        model = LinearRegression()
        model.fit(X, y)

        sub_peaks["predicted_concentration"] = model.predict(sub_peaks[["response_ratio"]].values)
        records.append(sub_peaks)

        model_records.append({
            "analyte": analyte,
            "slope": model.coef_[0],
            "intercept": model.intercept_,
            "r2": model.score(X, y),
        })

    quantified = pd.concat(records, ignore_index=True) if records else pd.DataFrame()
    model_summary = pd.DataFrame(model_records)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    quantified.to_csv(args.output, index=False)
    model_summary.to_csv(Path(args.output).with_name("calibration_model_summary.csv"), index=False)

    print(f"Quantified concentrations written to: {args.output}")


if __name__ == "__main__":
    main()
