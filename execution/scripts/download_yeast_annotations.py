import requests
from pathlib import Path
import pandas as pd

url = "https://downloads.yeastgenome.org/curation/chromosomal_feature/SGD_features.tab"

output = Path("data/geo/GSE99884/processed")
output.mkdir(parents=True, exist_ok=True)

destination = output / "SGD_features.tab"

print("Downloading SGD annotations...")
print("URL:", url)

response = requests.get(url, timeout=90)
response.raise_for_status()

if len(response.content) < 1000:
    raise RuntimeError("Downloaded file is unexpectedly small.")

destination.write_bytes(response.content)

print("Download successful.")
print("File size:", len(response.content))

df = pd.read_csv(
    destination,
    sep="\t",
    header=None,
    dtype=str
)

print("Dimensions:", df.shape)
print("\nFirst five rows:")
print(df.head().to_string(index=False))
