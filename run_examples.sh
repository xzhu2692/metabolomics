#!/usr/bin/env bash
# Example commands for metabolomics workflow.
# Edit paths before running.

python Python/01_msconvert_raw_to_mzml_template.py \
  --raw-dir data/raw \
  --output-dir data/mzML

python Python/02_mzml_qc_summary.py \
  --mzml-dir data/mzML \
  --metadata data/metadata/sample_metadata.csv \
  --output results/02_mzml_qc_summary.csv

python Python/04_feature_table_preprocessing.py \
  --feature-table data/feature_tables/feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --output results/04_preprocessed_feature_table.csv \
  --normalize total_area \
  --impute half_min \
  --scaling pareto

python Python/05_qc_pca_assessment.py \
  --feature-table results/04_preprocessed_feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --output-dir results/05_qc_pca

python Python/06_univariate_differential_metabolomics.py \
  --feature-table results/04_preprocessed_feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --group-col group \
  --case Case \
  --control Control \
  --output results/06_differential_metabolites.csv

python Python/07_multivariate_ml_modeling.py \
  --feature-table results/04_preprocessed_feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --target-col group \
  --case Case \
  --control Control \
  --output-dir results/07_ml_modeling

python Python/08_metabolite_annotation_mass_rt.py \
  --features results/06_differential_metabolites.csv \
  --library data/libraries/metabolite_library.csv \
  --output results/08_metabolite_annotation.csv

python Python/09_pathway_enrichment_template.py \
  --annotated-features results/08_metabolite_annotation.csv \
  --pathway-db data/libraries/pathway_database.csv \
  --output results/09_pathway_enrichment.csv

python Python/10_correlation_network_analysis.py \
  --feature-table results/04_preprocessed_feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --output-dir results/10_correlation_network
