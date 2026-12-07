import pandas as pd
from pathlib import Path

GEO_DIR = Path("GSE205725_raw_counts/sample_files")
if not GEO_DIR.exists():
    GEO_DIR = Path("GSE205725/samples")

OUT_DIR = Path("prepared_datasets/geo")
OUT_DIR.mkdir(parents=True, exist_ok=True)

files = sorted(GEO_DIR.glob("GSM*.ftcounts.txt.gz"))
if not files:
    raise FileNotFoundError(f"No GSE205725 sample files found in {GEO_DIR}. Run request_GSE.py first.")
print(f"Processing {len(files)} GSE205725 files...")

all_counts = []
coldata_rows = []

# -------------------------
# Read count files
# -------------------------

for i, file_path in enumerate(files, start=1):
    df = pd.read_csv(file_path, sep="\t", index_col=0)
    df.index = df.index.astype(str).str.replace(r"\.\d+(?=_PAR_Y$|$)", "", regex=True)
    df = df[df.index.str.startswith("ENSG")]

    sample_key = file_path.name.split("_")[0]
    counts = df.iloc[:, 0].astype("int32")
    counts.name = sample_key
    all_counts.append(counts)

    coldata_rows.append({
        "sample_key": sample_key,
        "condition": "healthy",
        "cohort": "GSE205725",
        "patient": sample_key,
        "sample_type": "Solid Tissue Normal",
        "source_file": file_path.name,
    })

    if i % 50 == 0 or i == len(files):
        print(f"[{i}/{len(files)}] Processed")

count_matrix = pd.concat(all_counts, axis=1)
coldata = pd.DataFrame(coldata_rows).set_index("sample_key")

count_matrix.to_csv(OUT_DIR / "geo_counts.tsv", sep="\t", index_label="gene_id")
coldata.to_csv(OUT_DIR / "geo_coldata.csv")

print(f"Saved GEO matrix: {count_matrix.shape[0]} genes x {count_matrix.shape[1]} samples")
