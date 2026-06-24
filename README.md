# Full R and Python Code Templates for Metabolomics Analysis

This repository provides a complete research template for metabolomics analysis, including LC-MS, GC-MS, targeted metabolomics, and untargeted metabolomics workflows.

All code comments are written in English.

## Main modules

- Raw MS data conversion template
- mzML quality-control summary
- LC-MS peak detection template
- Feature table preprocessing
- Missing-value filtering
- Imputation
- Normalization
- Log transformation
- Scaling
- QC-based assessment
- Batch correction template
- PCA and clustering
- Univariate statistics
- Multiple-testing correction
- Fold-change analysis
- PLS-DA / OPLS-DA style modeling
- Random forest and SVM biomarker modeling
- ROC curve and feature importance
- Metabolite annotation by accurate mass and retention time
- Adduct matching
- Pathway enrichment template
- Correlation network analysis
- Longitudinal/time-series metabolomics
- Targeted metabolomics quantification
- R visualization and statistical analysis

## Recommended folder structure

```text
project/
├── data/
│   ├── raw/
│   │   ├── sample_001.raw
│   │   └── sample_002.raw
│   ├── mzML/
│   │   ├── sample_001.mzML
│   │   └── sample_002.mzML
│   ├── feature_tables/
│   │   └── feature_table.csv
│   ├── metadata/
│   │   └── sample_metadata.csv
│   └── libraries/
│       ├── metabolite_library.csv
│       └── pathway_database.csv
├── results/
├── Python/
├── R/
├── configs/
└── docs/
```

## Example sample metadata

Save as `data/metadata/sample_metadata.csv`.

```csv
sample_id,file_name,group,batch,injection_order,is_qc
S001,S001.mzML,Control,Batch1,1,false
S002,S002.mzML,Control,Batch1,2,false
S003,S003.mzML,Case,Batch1,3,false
QC01,QC01.mzML,QC,Batch1,4,true
```

## Example feature table

Rows are features/metabolites; columns are samples.

```csv
feature_id,mz,rt,S001,S002,S003,QC01
M100T250,100.1234,250.5,120000,118000,250000,130000
M150T300,150.0789,300.1,50000,51000,30000,52000
```

## Python environment

```bash
bash Python/00_create_conda_env.sh
conda activate metabolomics_env
```

Or:

```bash
pip install -r Python/requirements.txt
```

Some workflows require external software:

- ProteoWizard `msconvert` for vendor raw file conversion
- XCMS/CAMERA/MS-DIAL/OpenMS/MZmine for production-grade untargeted peak picking
- KEGG/HMDB/LipidMaps libraries for high-confidence annotation

## R environment

```r
source("R/00_install_packages.R")
```

## Typical workflow

### 1. Convert vendor raw files to mzML

```bash
python Python/01_msconvert_raw_to_mzml_template.py \
  --raw-dir data/raw \
  --output-dir data/mzML
```

### 2. mzML QC summary

```bash
python Python/02_mzml_qc_summary.py \
  --mzml-dir data/mzML \
  --metadata data/metadata/sample_metadata.csv \
  --output results/02_mzml_qc_summary.csv
```

### 3. Preprocess feature table

```bash
python Python/04_feature_table_preprocessing.py \
  --feature-table data/feature_tables/feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --output results/04_preprocessed_feature_table.csv
```

### 4. QC assessment and PCA

```bash
python Python/05_qc_pca_assessment.py \
  --feature-table results/04_preprocessed_feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --output-dir results/05_qc_pca
```

### 5. Differential metabolomics

```bash
python Python/06_univariate_differential_metabolomics.py \
  --feature-table results/04_preprocessed_feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --group-col group \
  --case Case \
  --control Control \
  --output results/06_differential_metabolites.csv
```

### 6. Multivariate and ML modeling

```bash
python Python/07_multivariate_ml_modeling.py \
  --feature-table results/04_preprocessed_feature_table.csv \
  --metadata data/metadata/sample_metadata.csv \
  --target-col group \
  --case Case \
  --control Control \
  --output-dir results/07_ml_modeling
```

### 7. Metabolite annotation

```bash
python Python/08_metabolite_annotation_mass_rt.py \
  --features results/06_differential_metabolites.csv \
  --library data/libraries/metabolite_library.csv \
  --output results/08_metabolite_annotation.csv
```

### 8. Pathway enrichment

```bash
python Python/09_pathway_enrichment_template.py \
  --annotated-features results/08_metabolite_annotation.csv \
  --pathway-db data/libraries/pathway_database.csv \
  --output results/09_pathway_enrichment.csv
```

### 9. R visualization

```r
source("R/01_metabolomics_visualization.R")
source("R/02_differential_metabolomics_R.R")
source("R/03_multivariate_modeling_R.R")
```

## Important scientific notes

1. Untargeted metabolomics is strongly affected by sample preparation, instrument drift, batch effects, missing values, adducts, isotopes, and annotation uncertainty.
2. QC samples are essential for signal drift assessment and feature filtering.
3. Feature annotation should be reported according to confidence levels, such as confirmed standards, putatively annotated compounds, compound classes, or unknowns.
4. PLS-DA and OPLS-DA require careful validation to avoid overfitting.
5. Feature selection must be performed inside cross-validation for final biomarker models.
6. External validation is strongly recommended.
7. This repository is a research template and must be adapted to the instrument platform and study design.
