#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Multivariate and machine-learning modeling for metabolomics.

Models:
- PCA
- PLS-DA-style PLSRegression classifier
- Elastic-net logistic regression
- Random forest
- SVM with RBF kernel
"""

import argparse
from pathlib import Path
import json

import numpy as np
import pandas as pd
import joblib
import matplotlib.pyplot as plt

from sklearn.decomposition import PCA
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import train_test_split, StratifiedKFold, cross_val_predict
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.metrics import (
    roc_auc_score,
    accuracy_score,
    precision_recall_fscore_support,
    roc_curve,
    confusion_matrix,
)

from utils_metabolomics import get_sample_columns, split_feature_metadata


def parse_args():
    parser = argparse.ArgumentParser(description="Metabolomics multivariate and ML modeling.")
    parser.add_argument("--feature-table", required=True, help="Processed feature table CSV.")
    parser.add_argument("--metadata", required=True, help="Sample metadata CSV.")
    parser.add_argument("--target-col", default="group")
    parser.add_argument("--case", required=True)
    parser.add_argument("--control", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--feature-id-col", default="feature_id")
    parser.add_argument("--sample-id-col", default="sample_id")
    parser.add_argument("--test-size", type=float, default=0.2)
    parser.add_argument("--random-state", type=int, default=42)
    return parser.parse_args()


def plot_roc(y_true, y_score, output_file):
    """Save ROC curve."""
    fpr, tpr, _ = roc_curve(y_true, y_score)
    auc = roc_auc_score(y_true, y_score)

    plt.figure(figsize=(6, 6))
    plt.plot(fpr, tpr, label=f"AUC={auc:.3f}")
    plt.plot([0, 1], [0, 1], linestyle="--")
    plt.xlabel("False positive rate")
    plt.ylabel("True positive rate")
    plt.title("ROC curve")
    plt.legend()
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

    X = intensity.T.apply(pd.to_numeric, errors="coerce").fillna(0)
    metadata_matched = metadata.set_index(args.sample_id_col).loc[X.index].reset_index()

    keep = metadata_matched[args.target_col].astype(str).isin([args.case, args.control])
    X = X.loc[keep.values]
    metadata_matched = metadata_matched.loc[keep.values].reset_index(drop=True)

    y_raw = metadata_matched[args.target_col].astype(str).values
    y = (y_raw == args.case).astype(int)

    X_train, X_test, y_train, y_test = train_test_split(
        X,
        y,
        test_size=args.test_size,
        random_state=args.random_state,
        stratify=y,
    )

    # PCA.
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)
    pca = PCA(n_components=5)
    scores = pca.fit_transform(X_scaled)
    pca_df = metadata_matched.copy()
    pca_df["PC1"] = scores[:, 0]
    pca_df["PC2"] = scores[:, 1]
    pca_df.to_csv(outdir / "pca_scores.csv", index=False)

    plt.figure(figsize=(7, 6))
    for group in sorted(np.unique(y_raw)):
        idx = y_raw == group
        plt.scatter(scores[idx, 0], scores[idx, 1], label=group)
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.title("PCA score plot")
    plt.legend()
    plt.tight_layout()
    plt.savefig(outdir / "pca_score_plot.png", dpi=300)
    plt.close()

    # PLS-DA style model.
    pls = Pipeline([
        ("scaler", StandardScaler()),
        ("pls", PLSRegression(n_components=2)),
    ])
    pls.fit(X_train, y_train)
    pls_score = pls.predict(X_test).ravel()
    pls_pred = (pls_score >= 0.5).astype(int)

    metrics = []

    def evaluate_binary(name, pred, score, model):
        precision, recall, f1, _ = precision_recall_fscore_support(y_test, pred, average="binary", zero_division=0)
        row = {
            "model": name,
            "AUC": float(roc_auc_score(y_test, score)),
            "Accuracy": float(accuracy_score(y_test, pred)),
            "Precision": float(precision),
            "Recall": float(recall),
            "F1": float(f1),
        }
        metrics.append(row)
        pd.DataFrame({"y_true": y_test, "y_pred": pred, "y_score": score}).to_csv(outdir / f"{name}_test_predictions.csv", index=False)
        pd.DataFrame(confusion_matrix(y_test, pred)).to_csv(outdir / f"{name}_confusion_matrix.csv", index=False)
        plot_roc(y_test, score, outdir / f"{name}_roc.png")
        joblib.dump(model, outdir / f"{name}_model.joblib")

    evaluate_binary("plsda", pls_pred, pls_score, pls)

    models = {
        "elastic_net_logistic": Pipeline([
            ("scaler", StandardScaler()),
            ("model", LogisticRegression(
                penalty="elasticnet",
                solver="saga",
                l1_ratio=0.5,
                class_weight="balanced",
                max_iter=5000,
                random_state=args.random_state,
            )),
        ]),
        "random_forest": RandomForestClassifier(
            n_estimators=500,
            class_weight="balanced",
            random_state=args.random_state,
            n_jobs=-1,
        ),
        "svm_rbf": Pipeline([
            ("scaler", StandardScaler()),
            ("model", SVC(kernel="rbf", probability=True, class_weight="balanced", random_state=args.random_state)),
        ]),
    }

    for name, model in models.items():
        model.fit(X_train, y_train)
        pred = model.predict(X_test)
        score = model.predict_proba(X_test)[:, 1]
        evaluate_binary(name, pred, score, model)

        if name == "random_forest":
            imp = pd.DataFrame({
                "feature_id": X.columns,
                "importance": model.feature_importances_,
            }).sort_values("importance", ascending=False)
            imp.to_csv(outdir / "random_forest_feature_importance.csv", index=False)

    pd.DataFrame(metrics).to_csv(outdir / "model_metrics.csv", index=False)

    with open(outdir / "feature_columns.json", "w", encoding="utf-8") as f:
        json.dump(X.columns.tolist(), f, indent=2)

    print(f"Multivariate and ML results written to: {outdir}")


if __name__ == "__main__":
    main()
