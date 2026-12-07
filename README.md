Breast Cancer vs. Normal Tissue Classification (RNA-Seq + DESeq2 + scikit-learn)

A reproducible pipeline demonstrating how to download public RNA-seq gene expression datasets, harmonize raw counts for **DESeq2** differential expression analysis, and train **scikit-learn** classifiers to distinguish breast cancer (`tumor`) from normal breast tissue (`healthy`).

## Data Sources

* **TCGA-BRCA** (NCI GDC API): Open-access RNA-seq `STAR - Counts` (`Primary Tumor` and `Solid Tissue Normal`).
* **GEO GSE205725** (NCBI GEO): Normal breast tissue `featureCounts` raw counts (`190` samples).
* **GTEx v11** (GTEx Portal): Adult Breast – Mammary Tissue raw gene read counts (`gene_reads_adult_gtex_v11_breast_mammary_tissue.gct` / `.gct.gz`) and subject phenotypes (`GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt`, filtered to female donors `SEX == 2`).

## Setup

### Python environment
Python 3.10+ (tested on Python 3.14):

```bash
python -m venv .venv
# Windows PowerShell:
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
# macOS / Linux:
# source .venv/bin/activate && pip install -r requirements.txt
```

### R (for DESeq2 differential expression)
Install `DESeq2` from Bioconductor before running the DE step:

```r
install.packages("BiocManager")
BiocManager::install("DESeq2")
```

## Scripts Overview

| Step | Script | Purpose |
|---|---|---|
| 1a | `request_data.py` | Query GDC API and download TCGA-BRCA raw STAR count `.tsv` files |
| 1b | `request_GSE.py` | Query NCBI GEO `acc.cgi` for `GSE205725` metadata and extract `GSE205725_RAW.tar` |
| 2a | `prepare_tcga.py` | Extract `unstranded` counts, strip Ensembl versions, deduplicate `(case_id, condition)` |
| 2b | `prepare_geo.py` | Read `GSM*.ftcounts.txt.gz` files and label as `Solid Tissue Normal` (`healthy`) |
| 2c | `prepare_gtex.py` | Parse GTEx v11 GCT matrix, filter to female donors (`SEX == 2`), label `Solid Tissue Normal` |
| 3 | `concat_deseq2.py` | Intersect common genes across all 3 cohorts and align `deseq2_counts.tsv` + `deseq2_coldata.csv` |
| 4 | *(R / DESeq2)* | Run `DESeq2` on `deseq2_counts.tsv` and `deseq2_coldata.csv` to produce `deseq_results.csv` |
| 5 | `prepare_ml_top50.py` | Select top 50 DE genes (`padj < 0.05`, ranked by `|log2FoldChange|`) for scikit-learn |
| 6 | `train_models.py` | Train & save KNN, Decision Tree, and Linear SVM using a patient-grouped 80/20 split |

## How to Run

Run all commands from the folder containing your data directories (or adjust the `Path(...)` constants at the top of the scripts):

### 1. Download data
```bash
python request_data.py
python request_GSE.py
```
*(Download the GTEx v11 breast mammary tissue GCT and subject phenotype file from the [GTEx Portal](https://gtexportal.org/home/downloads/adult-gtex/) into `gtex_breast/`.)*

### 2. Prepare each cohort & concatenate for DESeq2
```bash
python prepare_tcga.py
python prepare_geo.py
python prepare_gtex.py
python concat_deseq2.py
```

Outputs in `prepared_datasets/deseq2_ready/`:
* `deseq2_counts.tsv` — raw integer counts (`gene_id` rows × `sample_key` columns)
* `deseq2_coldata.csv` — sample metadata aligned to count columns

### 3. Run DESeq2 in R
In R, load `prepared_datasets/deseq2_ready/deseq2_counts.tsv` and `deseq2_coldata.csv` and export `deseq_results.csv` (controlling for study/cohort batch effects with `design = ~ cohort + sample_type` or `~ cohort + condition`):

```r
library(DESeq2)

counts_data <- read.delim("prepared_datasets/deseq2_ready/deseq2_counts.tsv", row.names = "gene_id", check.names = FALSE)
sample_info <- read.csv("prepared_datasets/deseq2_ready/deseq2_coldata.csv", row.names = "sample_key", check.names = FALSE)
sample_info$sample_type <- relevel(factor(sample_info$sample_type), ref = "Solid Tissue Normal")
sample_info$cohort <- factor(sample_info$cohort)

dds <- DESeqDataSetFromMatrix(countData = counts_data, colData = sample_info, design = ~ cohort + sample_type)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("sample_type", "Primary Tumor", "Solid Tissue Normal"))
write.csv(res, "prepared_datasets/deseq2_ready/deseq_results.csv")
```

### 4. Prepare top 50 DE features & train scikit-learn models
```bash
python prepare_ml_top50.py
python train_models.py
```

Outputs in `prepared_datasets/ml_ready/`:
* `ml_dataset_top50.csv` — samples × (`condition`, `patient`, top 50 `ENSG...` gene counts)
* `top50_genes.csv` — selected genes and their DESeq2 statistics
* `models/knn.joblib`, `models/decision_tree.joblib`, `models/linear_svm.joblib` — fitted `StandardScaler` + classifier pipelines
* `model_metrics.csv` — test accuracy and balanced accuracy summary

### Loading a saved model for inference
```python
import joblib

model = joblib.load("prepared_datasets/ml_ready/models/decision_tree.joblib")
predictions = model.predict(X_new)  # X_new must contain the same 50 gene columns in order
```

## Methodological Notes
* **No patient ID memorization:** `train_models.py` passes only `ENSG...` expression columns into the models (`patient` and `sample_key` are excluded from `X`) and uses `StratifiedGroupKFold(n_splits=5)` grouped by `patient` so paired samples from the same patient never appear in both train and test.
* **Data leakage reminder:** For strict ML evaluation without optimistic bias, run DESeq2 **only on the training split** rather than across all samples before splitting.
* **GitHub hygiene:** Raw downloaded files, `.venv/`, and generated count matrices (>100 MB) are excluded via `.gitignore`.
