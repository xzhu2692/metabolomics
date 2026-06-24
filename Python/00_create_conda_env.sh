#!/usr/bin/env bash
# ============================================================
# Create a conda environment for metabolomics analysis
# ============================================================

conda create -n metabolomics_env python=3.10 -y
conda activate metabolomics_env

conda install -c conda-forge numpy pandas scipy scikit-learn matplotlib seaborn pyyaml joblib statsmodels networkx lifelines tqdm openpyxl -y
pip install pymzml

# Optional packages.
# pyOpenMS is useful for advanced LC-MS workflows but can be platform-dependent.
# conda install -c conda-forge pyopenms -y

echo "Environment metabolomics_env is ready."
