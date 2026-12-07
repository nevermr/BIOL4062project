import pandas as pd
from pathlib import Path

OUT_DIR = Path("prepared_datasets/tcga")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Load sample metadata
manifest_file = Path("download_metadata/tcga_samples.csv")
single_folder_meta = Path("tcga_brca_counts/sample_metadata.csv")

if manifest_file.exists():
    meta = pd.read_csv(manifest_file)
elif single_folder_meta.exists():
    meta = pd.read_csv(single_folder_meta)
    meta["folder"] = "tcga_brca_counts"
else:
    tumor_meta = pd.read_csv("tcga_brca_tumor_counts/sample_metadata.csv")
    tumor_meta["folder"] = "tcga_brca_tumor_counts"
    healthy_meta = pd.read_csv("tcga_brca_healthy_counts/sample_metadata.csv")
    healthy_meta["folder"] = "tcga_brca_healthy_counts"
    meta = pd.concat([tumor_meta, healthy_meta], ignore_index=True)

meta["condition"] = meta["sample_type"].map({
    "Primary Tumor": "tumor",
    "Solid Tissue Normal": "healthy",
})
meta = meta.sort_values(["case_id", "sample_id", "file_id"])
meta = meta.drop_duplicates(["case_id", "condition"], keep="first")

print(f"Processing {len(meta)} TCGA-BRCA files...")

all_counts = []
coldata_rows = []

# -------------------------
# Read count files
# -------------------------

for i, (_, row) in enumerate(meta.iterrows(), start=1):
    file_path = Path(row["folder"]) / row["file_name"]
    df = pd.read_csv(file_path, sep="\t", comment="#", usecols=["gene_id", "unstranded"])

    # Remove STAR summary rows (N_unmapped, N_multimapping, etc.)
    df = df[df["gene_id"].str.startswith("ENSG")].copy()

    # Remove Ensembl version suffix (ENSG00000141510.18 -> ENSG00000141510), keep _PAR_Y distinct
    df["gene_id"] = df["gene_id"].str.replace(r"\.\d+(?=_PAR_Y$|$)", "", regex=True)

    counts = df.set_index("gene_id")["unstranded"].astype("int32")
    counts.name = row["file_id"]
    all_counts.append(counts)

    coldata_rows.append({
        "sample_key": row["file_id"],
        "condition": row["condition"],
        "cohort": "TCGA-BRCA",
        "patient": row["case_id"],
        "sample_type": row["sample_type"],
        "source_file": row["file_name"],
    })

    if i % 200 == 0 or i == len(meta):
        print(f"[{i}/{len(meta)}] Processed")

count_matrix = pd.concat(all_counts, axis=1)
coldata = pd.DataFrame(coldata_rows).set_index("sample_key")

count_matrix.to_csv(OUT_DIR / "tcga_counts.tsv", sep="\t", index_label="gene_id")
coldata.to_csv(OUT_DIR / "tcga_coldata.csv")

print(f"Saved TCGA matrix: {count_matrix.shape[0]} genes x {count_matrix.shape[1]} samples")
