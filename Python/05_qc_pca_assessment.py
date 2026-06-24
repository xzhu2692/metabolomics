#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
QC assessment and PCA visualization for metabolomics feature table.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

from utils_metabolomics import get_sample_columns, split_feature_metadata


def parse_args():
    parser = argparse.ArgumentParser(description="QC and PCA assessment.")
    parser.add_argument("--feature-table", required=True, help="Processed feature table CSV.")
    parser.add_argument("--metadata", required=True, help="Sample metadata CSV.")
    parser.add_argument("--output-dir", required=True, help="Output directory.")
    parser.add_argument("--feature-id-col", default="feature_id")
    parser.add_argument("--sample-id-col", default="sample_id")
    parser.add_argument("--group-col", default="group")
    parser.add_argument("--batch-col", default="batch")
    parser.add_argument("--qc-col", default="is_qc")
    return parser.parse_args()


def plot_pca(scores, metadata, color_col, output_file, title):
    """Save PCA score plot."""
    plt.figure(figsize=(7, 6))
    groups = metadata[color_col].astype(str) if color_col in metadata.columns else pd.Series(["All"] * len(metadata))
    for group in sorted(groups.unique()):
        idx = groups == group
        plt.scatter(scores[idx, 0], scores[idx, 1], label=group, alpha=0.8)
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.title(title)
    plt.legend(bbox_to_anchor=(1.05, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    feature_table = pd.read_csv(args.feature_table)
    metadata = pd.read_csv(args.metadata)
    metadata[args.sample_id_col] = metadata[args.sample_id_col].astype(str)

    sample_cols = get_sample_columns(feature_table, metadata, args.sample_id_col)
    feature_meta, intensity = split_feature_metadata(feature_table, sample_cols, args.feature_id_col)

    X = intensity.T
    X = X.apply(pd.to_numeric, errors="coerce").fillna(0)
    metadata_matched = metadata.set_index(args.sample_id_col).loc[X.index].reset_index()

    pca = PCA(n_components=5)
    scores = pca.fit_transform(X.values)

    explained = pca.explained_variance_ratio_
    pd.DataFrame({
        "PC": [f"PC{i+1}" for i in range(len(explained))],
        "explained_variance_ratio": explained,
    }).to_csv(outdir / "pca_explained_variance.csv", index=False)

    score_df = metadata_matched.copy()
    score_df["PC1"] = scores[:, 0]
    score_df["PC2"] = scores[:, 1]
    score_df["PC3"] = scores[:, 2] if scores.shape[1] > 2 else np.nan
    score_df.to_csv(outdir / "pca_scores.csv", index=False)

    if args.group_col in metadata_matched.columns:
        plot_pca(scores, metadata_matched, args.group_col, outdir / "pca_by_group.png", "PCA by group")

    if args.batch_col in metadata_matched.columns:
        plot_pca(scores, metadata_matched, args.batch_col, outdir / "pca_by_batch.png", "PCA by batch")

    if args.qc_col in metadata_matched.columns:
        plot_pca(scores, metadata_matched, args.qc_col, outdir / "pca_by_qc_status.png", "PCA by QC status")

    # Total signal plot.
    total_signal = intensity.sum(axis=0)
    total_df = metadata_matched.copy()
    total_df["total_signal"] = total_signal.loc[metadata_matched[args.sample_id_col]].values
    total_df.to_csv(outdir / "total_signal_by_sample.csv", index=False)

    plt.figure(figsize=(9, 5))
    x = np.arange(len(total_df))
    plt.plot(x, total_df["total_signal"].values, marker="o")
    plt.xlabel("Injection order")
    plt.ylabel("Total signal")
    plt.title("Total metabolomics signal by sample order")
    plt.tight_layout()
    plt.savefig(outdir / "total_signal_by_order.png", dpi=300)
    plt.close()

    print(f"QC and PCA results written to: {outdir}")


if __name__ == "__main__":
    main()
