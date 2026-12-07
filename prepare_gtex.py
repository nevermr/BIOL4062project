import pandas as pd
from pathlib import Path

GCT_CANDIDATES = [
    Path("gene_reads_adult_gtex_v11_breast_mammary_tissue.gct/gene_reads_adult_gtex_v11_breast_mammary_tissue.gct"),
    Path("gene_reads_adult_gtex_v11_breast_mammary_tissue.gct"),
    Path("gene_reads_adult_gtex_v11_breast_mammary_tissue.gct.gz"),
    Path("gtex_breast/gene_reads_adult_gtex_v11_breast_mammary_tissue.gct"),
    Path("gtex_breast/gene_reads_adult_gtex_v11_breast_mammary_tissue.gct.gz"),
]
GCT_FILE = next((p for p in GCT_CANDIDATES if p.is_file()), None)
if GCT_FILE is None:
    raise FileNotFoundError("GTEx .gct or .gct.gz file not found. Place it in gtex_breast/ or the project root.")

PHENO_CANDIDATES = [
    Path("gtex_breast/GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt"),
    Path("GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt"),
]
PHENO_FILE = next((p for p in PHENO_CANDIDATES if p.is_file()), None)
if PHENO_FILE is None:
    raise FileNotFoundError("GTEx subject phenotype file not found. Place GTEx_Analysis_v11_Annotations_SubjectPhenotypesDS.txt in gtex_breast/ or the project root.")

OUT_DIR = Path("prepared_datasets/gtex")
OUT_DIR.mkdir(parents=True, exist_ok=True)

print(f"Reading {GCT_FILE.name}...")

# Skip the first 2 GCT header lines (#1.2 and matrix dimensions)
df = pd.read_csv(GCT_FILE, sep="\t", skiprows=2)

# Strip Ensembl version suffix (keep _PAR_Y distinct) and drop Description text column
df["Name"] = df["Name"].astype(str).str.replace(r"\.\d+(?=_PAR_Y$|$)", "", regex=True)
df = df[df["Name"].str.startswith("ENSG")]
counts = df.drop(columns=["Description"]).set_index("Name").astype("int32")
counts.index.name = "gene_id"

# -------------------------
# Keep female donors only (SEX == 2)
# -------------------------

subjects = pd.read_csv(PHENO_FILE, sep="\t", index_col="SUBJID")
donors = counts.columns.to_series().str.split("-").str[:2].str.join("-")
female_mask = donors.map(subjects["SEX"]) == 2

counts = counts.loc[:, female_mask]
donors = donors.loc[counts.columns]

coldata = pd.DataFrame({
    "condition": "healthy",
    "cohort": "GTEx-v11",
    "patient": donors.values,
    "sample_type": "Solid Tissue Normal",
    "source_file": GCT_FILE.name,
}, index=counts.columns)
coldata.index.name = "sample_key"

counts.to_csv(OUT_DIR / "gtex_counts.tsv", sep="\t", index_label="gene_id")
coldata.to_csv(OUT_DIR / "gtex_coldata.csv")

print(f"Saved GTEx matrix: {counts.shape[0]} genes x {counts.shape[1]} samples")
