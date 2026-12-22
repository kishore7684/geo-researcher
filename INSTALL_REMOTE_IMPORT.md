# GEO Researcher — public dataset URL import (local workspace)

Incremental add-on for v2.23.1 + QA Hotfix v1.2. The authenticated local
workspace gains a background downloader. It does not remove existing uploads,
change the LLM or Docker engine, alter existing analysis workflows, or deploy
anything on Google Cloud. Existing projects and accounts remain intact.
One additive SQLite table stores import history (last 40 per account).

## Windows CMD installation

Finish active jobs; stop both workspace servers with Ctrl+C. If you have
edited either workspace_app.py locally, back it up and merge the differences
as needed. From the repository root:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_url_import
copy backend\workspace_app.py backup_url_import\backend_workspace_app.py
copy frontend\workspace_app.py backup_url_import\frontend_workspace_app.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_researcher_url_import_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p test_remote_import.py -v
```

No new pip libraries, Docker build or Ollama setup. The download itself
does not require Docker or Ollama; analysis still does.

Start the API (CMD 1; from repository root, activated venv):

```cmd
python -m uvicorn backend.workspace_app:app --host 127.0.0.1 --port 8011
```

Start UI (CMD 2; repository root, activated venv):

```cmd
python -m streamlit run frontend/workspace_app.py --server.address 127.0.0.1 --server.port 8502
```

Open http://127.0.0.1:8502 and sign in as before. Keep the existing invite/model
configuration if needed. Go to Projects → existing or new project →
Processed input files → Import public dataset from download link.

Paste an actual direct file link, for example the GEO supplementary-file
path for the known GSE99884 workbook:

https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99884/suppl/GSE99884_counts.xlsx

The example follows the GEO path convention; live availability is not tested
in this development environment. If the file already exists in your selected
project, choose a different project or remove the old input first.

Leave Save as blank for links with a supported data filename. For opaque file
IDs, enter the real filename and extension. Click Download into project,
then Refresh download status. The download runs in the backend while you use
the UI. Once completed, the file appears alongside uploaded inputs and can
be reviewed and queued normally. Source URL, final URL, bytes and SHA-256
are persisted. No file is automatically analyzed or declared scientifically
valid. The existing local/private file upload option remains unchanged.

## Supported sources and formats

- Exact public HTTPS hosts for NCBI GEO, EMBL-EBI, Zenodo, raw GitHub,
  public Google Cloud Storage and selected Figshare download hosts.
- Legacy ftp://ftp.ncbi.nlm.nih.gov GEO series links are converted to HTTPS.
  Official GEO download-page links with acc, format=file and file are
  converted directly to the supplementary file using the accession.
- CSV, TSV, TXT, TAB, SOFT, XLSX, HDF5/H5AD, MTX and the existing supported
  gzip variants; content signature checks where applicable. No raw FASTQ,
  general archives, landing pages or credentialed/signed URLs.
- Some repositories redirect to signed third-party object stores. Those
  redirects are rejected if outside approved hosts or with unsupported
  query strings. Use a stable direct public link or manual upload instead.
- Extra exact hostnames may be approved by the local administrator in
  the backend CMD BEFORE startup, e.g.:
  `set "GEO_IMPORT_ALLOWED_HOSTS=data.example.org,downloads.example.org"`
  Use only trusted public repositories that actually serve your dataset.
  No wildcards, private IPs, custom ports, credentials or arbitrary queries.

## Local storage and security

Remote imports stream in small chunks, no full-file in-memory copy, and
are capped at 128 MiB or the remaining local project/account/disk allowance,
whichever is smaller. Existing local upload cap remains 32 MiB/file and
project cap remains 128 MiB total. The downloader admits one active import
at a time, with connection timeouts, a best-effort 10-minute elapsed budget,
size checks, cancellation and temporary file cleanup. A crash may leave
an interrupted receipt; on restart partial temp files are removed and
published inputs are never removed automatically. Retry starts the
download again (not resumable). Completed inputs are published without
overwriting any existing file. Analysis still freezes copies and hashes
as before.

TLS verifies the approved hostname while connecting to a checked public
DNS address, and redirects are checked independently. No HTTP proxy,
private network addresses, or remote credentials. This is defense-in-depth
for the existing trusted localhost workspace, not a production security
certification. Do not expose this backend publicly. Data format signatures
do not certify the scientific content. The source receipt is stored in the
workspace database; existing execution bundle behavior is unchanged.

The requested 2–3 GB import and compute workload remains the next cloud
storage/worker upgrade. Raising only the input size would break existing
project quotas, snapshot storage, resource limits and some processing
methods. This patch deliberately keeps these constraints intact.

## Tests

The test suite uses simulated HTTPS downloads and isolated SQLite/temporary
workspaces; it tests URL validation, DNS restrictions, redirects, owner
authorization, source receipts, upload coexistence, frozen job inputs,
quota enforcement, failure cleanup, cancellation, restart and overwrite
protection. No external website or cloud account is needed. Real HTTPS
downloads, Windows filesystem behavior, and Streamlit rendering still need
a local smoke test. No Google Cloud changes have been made.

Final assembled regression suite: 167 passed (156 previous + 11 new).
