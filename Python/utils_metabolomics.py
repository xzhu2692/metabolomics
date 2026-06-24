#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Common utility functions for metabolomics analysis.
"""

from pathlib import Path
from typing import List, Tuple, Optional, Dict

import numpy as np
import pandas as pd
from scipy import stats


def read_feature_table(path: str, feature_id_col: str = "feature_id") -> pd.DataFrame:
    """Read metabolomics feature table."""
    df = pd.read_csv(path)
    if feature_id_col not in df.columns:
        raise ValueError(f"Feature ID column '{feature_id_col}' was not found.")
    return df


def get_sample_columns(feature_table: pd.DataFrame, metadata: pd.DataFrame, sample_id_col: str = "sample_id") -> List[str]:
    """Return sample columns present in both feature table and metadata."""
    samples = metadata[sample_id_col].astype(str).tolist()
    return [s for s in samples if s in feature_table.columns]


def split_feature_metadata(
    feature_table: pd.DataFrame,
    sample_cols: List[str],
    feature_id_col: str = "feature_id",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Split feature annotation columns and intensity matrix."""
    feature_meta_cols = [c for c in feature_table.columns if c not in sample_cols]
    feature_meta = feature_table[feature_meta_cols].copy()
    intensity = feature_table[sample_cols].copy()
    intensity.index = feature_table[feature_id_col].astype(str)
    return feature_meta, intensity


def filter_missing_values(
    intensity: pd.DataFrame,
    max_missing_fraction: float = 0.50,
) -> pd.DataFrame:
    """Remove features with too many missing values."""
    missing_fraction = intensity.isna().mean(axis=1)
    return intensity.loc[missing_fraction <= max_missing_fraction].copy()


def impute_missing_values(intensity: pd.DataFrame, method: str = "half_min") -> pd.DataFrame:
    """Impute missing values in intensity matrix."""
    X = intensity.copy()

    if method == "half_min":
        for idx in X.index:
            row = X.loc[idx]
            positive_values = row[row > 0].dropna()
            fill_value = positive_values.min() / 2 if len(positive_values) > 0 else 0.0
            X.loc[idx] = row.fillna(fill_value)
        return X

    if method == "median":
        return X.apply(lambda row: row.fillna(row.median()), axis=1)

    if method == "zero":
        return X.fillna(0)

    raise ValueError(f"Unsupported imputation method: {method}")


def normalize_total_area(intensity: pd.DataFrame) -> pd.DataFrame:
    """Normalize each sample by total ion signal."""
    totals = intensity.sum(axis=0)
    median_total = np.median(totals[totals > 0])
    return intensity.divide(totals, axis=1) * median_total


def normalize_median(intensity: pd.DataFrame) -> pd.DataFrame:
    """Median normalization across samples."""
    medians = intensity.median(axis=0)
    global_median = np.median(medians[medians > 0])
    return intensity.divide(medians, axis=1) * global_median


def normalize_pqn(intensity: pd.DataFrame) -> pd.DataFrame:
    """
    Probabilistic quotient normalization.

    This implementation uses the median spectrum as reference.
    """
    X = intensity.copy()
    reference = X.median(axis=1)
    quotients = X.divide(reference.replace(0, np.nan), axis=0)
    factors = quotients.median(axis=0)
    return X.divide(factors, axis=1)


def log_transform(intensity: pd.DataFrame, base: float = 2.0) -> pd.DataFrame:
    """Apply log transformation with a small offset."""
    X = intensity.copy()
    positive_min = X[X > 0].min().min()
    offset = positive_min / 2 if pd.notna(positive_min) and positive_min > 0 else 1.0
    if base == 2:
        return np.log2(X + offset)
    if base == 10:
        return np.log10(X + offset)
    return np.log(X + offset)


def scale_features(intensity: pd.DataFrame, method: str = "pareto") -> pd.DataFrame:
    """Scale features across samples."""
    X = intensity.copy()
    means = X.mean(axis=1)
    stds = X.std(axis=1).replace(0, np.nan)

    if method == "autoscale":
        return X.sub(means, axis=0).divide(stds, axis=0).fillna(0)

    if method == "pareto":
        return X.sub(means, axis=0).divide(np.sqrt(stds), axis=0).fillna(0)

    if method == "center":
        return X.sub(means, axis=0)

    if method == "none":
        return X

    raise ValueError(f"Unsupported scaling method: {method}")


def calculate_qc_rsd(intensity: pd.DataFrame, metadata: pd.DataFrame, sample_id_col: str = "sample_id", qc_col: str = "is_qc") -> pd.Series:
    """Calculate QC relative standard deviation percentage for each feature."""
    if qc_col not in metadata.columns:
        raise ValueError(f"QC column '{qc_col}' was not found in metadata.")

    qc_mask = metadata[qc_col].astype(str).str.lower().isin(["true", "1", "yes", "qc"])
    qc_samples = metadata.loc[qc_mask, sample_id_col].astype(str).tolist()
    qc_samples = [s for s in qc_samples if s in intensity.columns]

    if len(qc_samples) < 2:
        return pd.Series(index=intensity.index, dtype=float)

    qc_data = intensity[qc_samples]
    rsd = qc_data.std(axis=1) / qc_data.mean(axis=1).replace(0, np.nan) * 100
    return rsd


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    """Apply Benjamini-Hochberg FDR correction."""
    pvalues = np.asarray(pvalues, dtype=float)
    n = len(pvalues)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n)
    out[order] = q
    return out


def fold_change(case_values: np.ndarray, control_values: np.ndarray) -> float:
    """Calculate fold change using group means."""
    case_mean = np.nanmean(case_values)
    control_mean = np.nanmean(control_values)
    if control_mean == 0:
        return np.nan
    return case_mean / control_mean


def ppm_error(observed_mz: float, theoretical_mz: float) -> float:
    """Calculate mass error in ppm."""
    return (observed_mz - theoretical_mz) / theoretical_mz * 1e6
