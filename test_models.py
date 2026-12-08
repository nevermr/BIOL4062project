from pathlib import Path
import joblib
import pandas as pd
import requests
from sklearn.metrics import accuracy_score, balanced_accuracy_score, classification_report, confusion_matrix

DATA_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE351nnn/GSE351089/suppl/GSE351089_gene_counts_matrix.txt.gz"
TEST_DIR = Path("test_data")
COUNTS_FILE = TEST_DIR / "GSE351089_gene_counts_matrix.txt.gz"

TOP50_FILE = Path("prepared_datasets/ml_ready/top50_genes.csv")
MODEL_DIR = Path("prepared_datasets/ml_ready/models")
OUT_DIR = Path("prepared_datasets/ml_ready")

MODEL_NAMES = ["knn", "decision_tree", "linear_svm"]


def download_test_data(url: str, dest: Path) -> None:
    """Download the external GEO raw count matrix if not already present."""
    if dest.exists():
        print(f"Using existing test file: {dest}")
        return

    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {dest.name} from NCBI GEO...")
    with requests.get(url, stream=True, timeout=(20, 120)) as response:
        response.raise_for_status()
        with open(dest, "wb") as f:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)


# -------------------------
# 1. Download & prepare unseen test matrix
# -------------------------

download_test_data(DATA_URL, COUNTS_FILE)

top50_genes = pd.read_csv(TOP50_FILE)["gene_id"].astype(str).tolist()

counts = pd.read_csv(COUNTS_FILE, sep="\t", index_col="gene_id")
counts.index = counts.index.astype(str).str.replace(r"\.\d+(?=_PAR_Y$|$)", "", regex=True)
counts = counts.groupby(level=0).sum()

overlap = len(set(top50_genes).intersection(counts.index))
print(f"Loaded {counts.shape[1]} samples | Top-50 gene overlap: {overlap}/50")

# Transpose so rows = samples and columns = exact 50 training genes in order
X_test = counts.reindex(top50_genes, fill_value=0).T
y_true = pd.Series(
    ["tumor" if s.startswith("BC-PT") else "healthy" for s in X_test.index],
    index=X_test.index,
    name="true_condition",
)

# -------------------------
# 2. Evaluate saved unnormalized models
# -------------------------

predictions = pd.DataFrame({"true_condition": y_true}, index=X_test.index)
predictions.index.name = "sample_key"
metrics = []

for name in MODEL_NAMES:
    model_path = MODEL_DIR / f"{name}.joblib"
    model = joblib.load(model_path)
    y_pred = model.predict(X_test)

    acc = accuracy_score(y_true, y_pred)
    bal_acc = balanced_accuracy_score(y_true, y_pred)

    print(f"\nTesting {name}...")
    print(f"Accuracy:          {acc:.4f}")
    print(f"Balanced accuracy: {bal_acc:.4f}")
    print(classification_report(y_true, y_pred, digits=4, zero_division=0))
    print("Confusion matrix (rows=true [healthy, tumor], cols=pred):")
    print(confusion_matrix(y_true, y_pred, labels=["healthy", "tumor"]))

    predictions[f"pred_{name}"] = y_pred
    metrics.append({
        "model": name,
        "accuracy": acc,
        "balanced_accuracy": bal_acc,
        "model_file": str(model_path),
    })

metrics_df = pd.DataFrame(metrics)
predictions.to_csv(OUT_DIR / "unseen_test_predictions.csv")
metrics_df.to_csv(OUT_DIR / "unseen_test_metrics.csv", index=False)

print("\nSummary:")
print(metrics_df.to_string(index=False))
