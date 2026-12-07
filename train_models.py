import joblib
import pandas as pd
from pathlib import Path
from sklearn.metrics import accuracy_score, balanced_accuracy_score, classification_report, confusion_matrix
from sklearn.model_selection import train_test_split
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.tree import DecisionTreeClassifier

DATA_FILE = Path("prepared_datasets/ml_ready/ml_dataset_top50.csv")
MODEL_DIR = Path("prepared_datasets/ml_ready/models")
MODEL_DIR.mkdir(parents=True, exist_ok=True)

# -------------------------
# 1. Load prepared dataset
# -------------------------

print(f"Loading dataset from {DATA_FILE}...")
df = pd.read_csv(DATA_FILE, index_col="sample_key")

X = df.drop(columns=["condition"])
y = df["condition"]

X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.2,
    random_state=42,
    stratify=y,
)

print(f"Samples: {len(X_train)} train / {len(X_test)} test | Genes: {X.shape[1]}")

# -------------------------
# 2. Define the 3 models
# -------------------------

models = {
    "knn": KNeighborsClassifier(n_neighbors=3),
    "decision_tree": DecisionTreeClassifier(max_depth=5, random_state=42),
    "linear_svm": SVC(kernel="linear", C=0.025, random_state=42),
}

# -------------------------
# 3. Train, evaluate, and save models
# -------------------------

metrics = []

for name, classifier in models.items():
    print(f"\nTraining {name}...")
    pipeline = make_pipeline(StandardScaler(), classifier)
    pipeline.fit(X_train, y_train)

    y_pred = pipeline.predict(X_test)
    acc = accuracy_score(y_test, y_pred)
    bal_acc = balanced_accuracy_score(y_test, y_pred)

    print(f"Accuracy:          {acc:.4f}")
    print(f"Balanced accuracy: {bal_acc:.4f}")
    print(classification_report(y_test, y_pred, digits=4))
    print("Confusion matrix:")
    print(confusion_matrix(y_test, y_pred, labels=["healthy", "tumor"]))

    model_path = MODEL_DIR / f"{name}.joblib"
    joblib.dump(pipeline, model_path)
    print(f"Saved model to: {model_path}")

    metrics.append({
        "model": name,
        "accuracy": acc,
        "balanced_accuracy": bal_acc,
        "model_file": str(model_path),
    })

metrics_df = pd.DataFrame(metrics)
metrics_df.to_csv(MODEL_DIR.parent / "model_metrics.csv", index=False)

print("\nSummary:")
print(metrics_df.to_string(index=False))
