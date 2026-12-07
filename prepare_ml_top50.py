import numpy as np
import pandas as pd
from pathlib import Path

TOP_N = 50
PADJ_THRESHOLD = 0.05

# Use prepared_datasets/deseq2_ready if available, otherwise fall back to DeSeq2_Test
DATA_DIR = Path("prepared_datasets/deseq2_ready")
if not (DATA_DIR / "deseq2_counts.tsv").exists():
    DATA_DIR = Path("DeSeq2_Test")

DESEQ_RESULTS = DATA_DIR / "deseq_results.csv"
if not DESEQ_RESULTS.exists():
    DESEQ_RESULTS = Path("DeSeq2_Test/deseq_results.csv")

COUNTS_FILE = DATA_DIR / "deseq2_counts.tsv"
COLDATA_FILE = DATA_DIR / "deseq2_coldata.csv"

OUT_DIR = Path("prepared_datasets/ml_ready")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# -------------------------
# 1. Select top 50 DE genes (padj < 0.05)
# -------------------------

print(f"Reading DESeq2 results from {DESEQ_RESULTS}...")
de = pd.read_csv(DESEQ_RESULTS, index_col=0)
de.index = de.index.astype(str)

de = de.dropna(subset=["padj", "log2FoldChange"])
de = de[(de["padj"] < PADJ_THRESHOLD) & np.isfinite(de["log2FoldChange"])].copy()
de["abs_log2FoldChange"] = de["log2FoldChange"].abs()

# -------------------------
# 2. Load counts & sample labels
# -------------------------

print(f"Reading counts from {COUNTS_FILE}...")
coldata = pd.read_csv(COLDATA_FILE, index_col="sample_key")
counts = pd.read_csv(COUNTS_FILE, sep="\t", index_col=0)
counts.index = counts.index.astype(str)

# Keep only significant genes present in the count matrix, ranked by |log2FoldChange|
de = de.loc[de.index.intersection(counts.index)]
top_genes = de.sort_values("abs_log2FoldChange", ascending=False).head(TOP_N)

if len(top_genes) < TOP_N:
    raise ValueError(f"Only found {len(top_genes)} genes with padj < {PADJ_THRESHOLD}")

# -------------------------
# 3. Build scikit-learn table (rows = samples, columns = label + top 50 genes)
# -------------------------

# Transpose so rows are samples and columns are genes
X = counts.loc[top_genes.index, coldata.index].T
ml_dataset = pd.concat([coldata[["condition"]], X], axis=1)

ml_dataset.to_csv(OUT_DIR / f"ml_dataset_top{TOP_N}.csv", index_label="sample_key")
top_genes.to_csv(OUT_DIR / f"top{TOP_N}_genes.csv", index_label="gene_id")

print(f"Saved scikit-learn dataset: {ml_dataset.shape[0]} samples x {X.shape[1]} genes")
print(f"Output file: {OUT_DIR / f'ml_dataset_top{TOP_N}.csv'}")
