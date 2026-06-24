#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Pathway enrichment template for annotated metabolites.

Input annotated feature table:
- metabolite_id or metabolite_name
- pathway

Input pathway database:
- pathway
- metabolite_id or metabolite_name

This script performs over-representation analysis using Fisher's exact test.
"""

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact
from utils_metabolomics import benjamini_hochberg


def parse_args():
    parser = argparse.ArgumentParser(description="Metabolomics pathway enrichment template.")
    parser.add_argument("--annotated-features", required=True, help="Annotated significant feature CSV.")
    parser.add_argument("--pathway-db", required=True, help="Pathway database CSV.")
    parser.add_argument("--output", required=True, help="Output enrichment CSV.")
    parser.add_argument("--metabolite-col", default="metabolite_id", help="Metabolite identifier column.")
    parser.add_argument("--pathway-col", default="pathway", help="Pathway column.")
    return parser.parse_args()


def main():
    args = parse_args()
    sig = pd.read_csv(args.annotated_features)
    db = pd.read_csv(args.pathway_db)

    if args.metabolite_col not in sig.columns:
        raise ValueError(f"{args.metabolite_col} was not found in annotated feature table.")
    if args.metabolite_col not in db.columns or args.pathway_col not in db.columns:
        raise ValueError("Pathway database must contain metabolite and pathway columns.")

    sig_mets = set(sig[args.metabolite_col].dropna().astype(str))
    background = set(db[args.metabolite_col].dropna().astype(str))

    records = []
    for pathway, group in db.groupby(args.pathway_col):
        pathway_mets = set(group[args.metabolite_col].dropna().astype(str))

        a = len(sig_mets & pathway_mets)
        b = len(sig_mets - pathway_mets)
        c = len((background - sig_mets) & pathway_mets)
        d = len((background - sig_mets) - pathway_mets)

        if a == 0:
            continue

        odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")

        records.append({
            "pathway": pathway,
            "overlap_count": a,
            "significant_metabolites": len(sig_mets),
            "pathway_size": len(pathway_mets),
            "background_size": len(background),
            "odds_ratio": odds,
            "p_value": p,
            "overlap_metabolites": ";".join(sorted(sig_mets & pathway_mets)),
        })

    out = pd.DataFrame(records)
    if len(out) > 0:
        out["fdr"] = benjamini_hochberg(out["p_value"].values)
        out = out.sort_values("fdr")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    print(f"Pathway enrichment results written to: {args.output}")


if __name__ == "__main__":
    main()
