#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Metabolite annotation by accurate mass and optional retention time.

Input feature table should contain:
- feature_id
- mz
- rt, optional

Library should contain:
- metabolite_id
- metabolite_name
- exact_mass
- rt, optional
- pathway, optional

This is a putative annotation template and does not replace MS/MS confirmation.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from utils_metabolomics import ppm_error


ADDUCTS_POSITIVE = {
    "M+H": 1.007276,
    "M+Na": 22.989218,
    "M+K": 38.963158,
    "M+NH4": 18.033823,
}

ADDUCTS_NEGATIVE = {
    "M-H": -1.007276,
    "M+Cl": 34.969402,
    "M+FA-H": 44.998201,
}


def parse_args():
    parser = argparse.ArgumentParser(description="Putative metabolite annotation by mass and RT.")
    parser.add_argument("--features", required=True, help="Feature CSV containing mz and optional rt.")
    parser.add_argument("--library", required=True, help="Metabolite library CSV.")
    parser.add_argument("--output", required=True, help="Output annotation CSV.")
    parser.add_argument("--ion-mode", choices=["positive", "negative"], default="positive")
    parser.add_argument("--mz-col", default="mz")
    parser.add_argument("--rt-col", default="rt")
    parser.add_argument("--mz-tolerance-ppm", type=float, default=10.0)
    parser.add_argument("--rt-tolerance", type=float, default=30.0, help="RT tolerance in seconds.")
    return parser.parse_args()


def main():
    args = parse_args()

    features = pd.read_csv(args.features)
    library = pd.read_csv(args.library)

    required_lib = {"metabolite_id", "metabolite_name", "exact_mass"}
    missing = required_lib - set(library.columns)
    if missing:
        raise ValueError(f"Library missing columns: {missing}")

    adducts = ADDUCTS_POSITIVE if args.ion_mode == "positive" else ADDUCTS_NEGATIVE

    records = []

    for _, feat in features.iterrows():
        observed_mz = float(feat[args.mz_col])
        observed_rt = feat[args.rt_col] if args.rt_col in features.columns else np.nan

        for _, met in library.iterrows():
            neutral_mass = float(met["exact_mass"])

            for adduct_name, shift in adducts.items():
                theoretical_mz = neutral_mass + shift
                error_ppm = ppm_error(observed_mz, theoretical_mz)

                if abs(error_ppm) > args.mz_tolerance_ppm:
                    continue

                rt_match = True
                rt_error = np.nan
                if args.rt_col in features.columns and "rt" in library.columns and pd.notna(observed_rt) and pd.notna(met["rt"]):
                    rt_error = float(observed_rt) - float(met["rt"])
                    rt_match = abs(rt_error) <= args.rt_tolerance

                if not rt_match:
                    continue

                rec = feat.to_dict()
                rec.update({
                    "metabolite_id": met["metabolite_id"],
                    "metabolite_name": met["metabolite_name"],
                    "adduct": adduct_name,
                    "theoretical_mz": theoretical_mz,
                    "mz_error_ppm": error_ppm,
                    "rt_error": rt_error,
                    "annotation_level": "putative_mass_rt" if pd.notna(rt_error) else "putative_mass",
                })

                for optional_col in ["formula", "class", "pathway", "kegg_id", "hmdb_id", "lipidmaps_id"]:
                    if optional_col in library.columns:
                        rec[optional_col] = met[optional_col]

                records.append(rec)

    out = pd.DataFrame(records)
    if len(out) > 0:
        out = out.sort_values(["feature_id", "mz_error_ppm"], key=lambda s: s.abs() if s.name == "mz_error_ppm" else s)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    print(f"Annotation results written to: {args.output}")


if __name__ == "__main__":
    main()
