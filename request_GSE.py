import json
import tarfile
from pathlib import Path

import requests

GEO_ENDPOINT = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
ACCESSION = "GSE205725"

OUT_DIR = Path("GSE205725_raw_counts")
OUT_DIR.mkdir(exist_ok=True)

params = {
    "acc": ACCESSION,
    "targ": "self",
    "form": "text",
    "view": "full",
}

response = requests.get(GEO_ENDPOINT, params=params, timeout=60)
response.raise_for_status()

# Parse SOFT text metadata returned by GEO acc.cgi
sample_ids = []
suppl_urls = []
series_title = ""

for line in response.text.splitlines():
    if line.startswith("!Series_title = "):
        series_title = line.split(" = ", 1)[1].strip()
    elif line.startswith("!Series_sample_id = "):
        sample_ids.append(line.split(" = ", 1)[1].strip())
    elif line.startswith("!Series_supplementary_file = "):
        url = line.split(" = ", 1)[1].strip()
        if url.startswith("ftp://"):
            url = "https://" + url[len("ftp://"):]
        suppl_urls.append(url)

metadata = {
    "accession": ACCESSION,
    "title": series_title,
    "sample_count": len(sample_ids),
    "sample_ids": sample_ids,
    "supplementary_files": suppl_urls,
}
(OUT_DIR / f"{ACCESSION}_metadata.json").write_text(
    json.dumps(metadata, indent=2),
    encoding="utf-8",
)

print(f"Found {len(sample_ids)} samples and {len(suppl_urls)} supplementary file(s) for {ACCESSION}")

# -------------------------
# Download files
# -------------------------

for i, url in enumerate(suppl_urls, start=1):
    file_name = url.rstrip("/").split("/")[-1]
    output_path = OUT_DIR / file_name

    if output_path.exists():
        print(f"[{i}/{len(suppl_urls)}] Already downloaded: {file_name}")
    else:
        print(f"[{i}/{len(suppl_urls)}] Downloading {file_name}")

        with requests.get(url, stream=True, timeout=(20, 120)) as r:
            r.raise_for_status()

            with open(output_path, "wb") as f:
                for chunk in r.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        f.write(chunk)

    if file_name.endswith(".tar"):
        extract_dir = OUT_DIR / "sample_files"
        extract_dir.mkdir(exist_ok=True)
        print(f"Extracting {file_name} to {extract_dir}")
        with tarfile.open(output_path, "r") as tar:
            tar.extractall(path=extract_dir, filter="data")

print("Finished downloading.")