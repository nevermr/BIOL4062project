import pandas as pd
from pathlib import Path

PREP_DIR = Path("prepared_datasets")
OUT_DIR = PREP_DIR / "deseq2_ready"
OUT_DIR.mkdir(parents=True, exist_ok=True)

print("Loading prepared datasets...")

tcga_counts = pd.read_csv(PREP_DIR / "tcga/tcga_counts.tsv", sep="\t", index_col=0).astype("int32")
tcga_meta = pd.read_csv(PREP_DIR / "tcga/tcga_coldata.csv", index_col="sample_key")

geo_counts = pd.read_csv(PREP_DIR / "geo/geo_counts.tsv", sep="\t", index_col=0).astype("int32")
geo_meta = pd.read_csv(PREP_DIR / "geo/geo_coldata.csv", index_col="sample_key")

gtex_counts = pd.read_csv(PREP_DIR / "gtex/gtex_counts.tsv", sep="\t", index_col=0).astype("int32")
gtex_meta = pd.read_csv(PREP_DIR / "gtex/gtex_coldata.csv", index_col="sample_key")

# -------------------------
# Concatenate into one DESeq2 input
# -------------------------

# Keep only genes present in all 3 datasets
common_genes = (
    tcga_counts.index
    .intersection(geo_counts.index)
    .intersection(gtex_counts.index)
)

all_counts = pd.concat(
    [tcga_counts.loc[common_genes], geo_counts.loc[common_genes], gtex_counts.loc[common_genes]],
    axis=1,
)
all_coldata = pd.concat([tcga_meta, geo_meta, gtex_meta], axis=0)

# Match count columns to coldata row order (required by DESeq2)
all_counts = all_counts.loc[:, all_coldata.index]

all_counts.to_csv(OUT_DIR / "deseq2_counts.tsv", sep="\t", index_label="gene_id")
all_coldata.to_csv(OUT_DIR / "deseq2_coldata.csv")

print(f"Saved DESeq2 table: {all_counts.shape[0]} genes x {all_counts.shape[1]} samples")
print(all_coldata.groupby(["cohort", "condition"]).size())
