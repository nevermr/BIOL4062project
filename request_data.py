import json
import pandas as pd
import requests
from pathlib import Path
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

FILES_ENDPOINT = "https://api.gdc.cancer.gov/files"
DATA_ENDPOINT = "https://api.gdc.cancer.gov/data"

OUT_DIR = Path("tcga_brca_counts")
OUT_DIR.mkdir(exist_ok=True)

# Reuse TCP connections and automatically retry dropped/rate-limited requests
session = requests.Session()
retries = Retry(
    total=5,
    backoff_factor=1,
    status_forcelist=[429, 500, 502, 503, 504],
)
session.mount("https://", HTTPAdapter(max_retries=retries))

filters = {
    "op": "and",
    "content": [
        {
            "op": "in",
            "content": {
                "field": "cases.project.project_id",
                "value": ["TCGA-BRCA"]
            }
        },
        {
            "op": "in",
            "content": {
                "field": "files.data_category",
                "value": ["Transcriptome Profiling"]
            }
        },
        {
            "op": "in",
            "content": {
                "field": "files.data_type",
                "value": ["Gene Expression Quantification"]
            }
        },
        {
            "op": "in",
            "content": {
                "field": "files.experimental_strategy",
                "value": ["RNA-Seq"]
            }
        },
        {
            "op": "in",
            "content": {
                "field": "files.analysis.workflow_type",
                "value": ["STAR - Counts"]
            }
        },
        {
            "op": "in",
            "content": {
                "field": "files.access",
                "value": ["open"]
            }
        },
        {
            "op": "in",
            "content": {
                "field": "cases.samples.sample_type",
                "value": [
                    "Primary Tumor",
                    "Solid Tissue Normal"
                ]
            }
        }
    ]
}

fields = ",".join([
    "file_id",
    "file_name",
    "cases.submitter_id",
    "cases.samples.submitter_id",
    "cases.samples.sample_type",
    "analysis.workflow_type"
])

params = {
    "filters": json.dumps(filters),
    "fields": fields,
    "format": "JSON",
    "size": "5000"
}

response = session.get(FILES_ENDPOINT, params=params, timeout=60)
response.raise_for_status()

hits = response.json()["data"]["hits"]

print(f"Found {len(hits)} files")

# Save sample metadata so prepare_tcga.py knows which file is tumor vs healthy
rows = []
for hit in hits:
    matches = [
        (case, sample)
        for case in hit["cases"]
        for sample in case["samples"]
        if sample["sample_type"] in ("Primary Tumor", "Solid Tissue Normal")
    ]
    if len(matches) == 1:
        case, sample = matches[0]
        rows.append({
            "file_name": hit["file_name"],
            "file_id": hit["file_id"],
            "case_id": case["submitter_id"],
            "sample_id": sample["submitter_id"],
            "sample_type": sample["sample_type"],
        })

pd.DataFrame(rows).to_csv(OUT_DIR / "sample_metadata.csv", index=False)

# -------------------------
# Download files
# -------------------------

for i, hit in enumerate(hits, start=1):

    file_id = hit["file_id"]
    file_name = hit["file_name"]

    output_path = OUT_DIR / file_name

    if output_path.exists():
        print(f"[{i}/{len(hits)}] Already downloaded: {file_name}")
        continue

    print(f"[{i}/{len(hits)}] Downloading {file_name}")

    url = f"{DATA_ENDPOINT}/{file_id}"
    part_path = output_path.with_name(file_name + ".part")

    with session.get(url, stream=True, timeout=(20, 120)) as r:
        r.raise_for_status()

        with open(part_path, "wb") as f:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)

    part_path.replace(output_path)

print("Finished downloading.")
