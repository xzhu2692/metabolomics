#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Correlation network analysis for metabolomics features.

Output:
- Pairwise correlation edge table
- Network summary
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import networkx as nx

from utils_metabolomics import get_sample_columns, split_feature_metadata


def parse_args():
    parser = argparse.ArgumentParser(description="Metabolomics correlation network analysis.")
    parser.add_argument("--feature-table", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--feature-id-col", default="feature_id")
    parser.add_argument("--sample-id-col", default="sample_id")
    parser.add_argument("--cor-threshold", type=float, default=0.70)
    return parser.parse_args()


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    feature_table = pd.read_csv(args.feature_table)
    metadata = pd.read_csv(args.metadata)

    sample_cols = get_sample_columns(feature_table, metadata, args.sample_id_col)
    feature_meta, intensity = split_feature_metadata(feature_table, sample_cols, args.feature_id_col)
    X = intensity.apply(pd.to_numeric, errors="coerce").fillna(0)

    corr = X.T.corr(method="spearman")

    edges = []
    features = corr.index.tolist()

    for i in range(len(features)):
        for j in range(i + 1, len(features)):
            r = corr.iloc[i, j]
            if abs(r) >= args.cor_threshold:
                edges.append({
                    "source": features[i],
                    "target": features[j],
                    "spearman_r": r,
                    "abs_r": abs(r),
                })

    edge_df = pd.DataFrame(edges)
    edge_df.to_csv(outdir / "correlation_network_edges.csv", index=False)

    G = nx.Graph()
    for _, row in edge_df.iterrows():
        G.add_edge(row["source"], row["target"], weight=row["abs_r"])

    centrality = nx.degree_centrality(G) if G.number_of_nodes() > 0 else {}
    summary = pd.DataFrame({
        "feature_id": list(centrality.keys()),
        "degree_centrality": list(centrality.values()),
    }).sort_values("degree_centrality", ascending=False)

    summary.to_csv(outdir / "network_degree_centrality.csv", index=False)

    graphml_path = outdir / "metabolomics_correlation_network.graphml"
    if G.number_of_edges() > 0:
        nx.write_graphml(G, graphml_path)

    print(f"Correlation network results written to: {outdir}")


if __name__ == "__main__":
    main()
