import os
import ftplib
import gzip
import shutil
import requests
from pathlib import Path

DATA_DIR = os.path.expanduser("~/geo_data")

def get_dataset_dir(accession: str) -> str:
    path = os.path.join(DATA_DIR, accession)
    os.makedirs(path, exist_ok=True)
    return path

def download_geo_idat(accession: str, ftp_link: str) -> dict:
    """
    Download IDAT files from GEO FTP for a given accession.
    Returns local directory path containing IDAT files.
    """
    dataset_dir = get_dataset_dir(accession)
    idat_dir = os.path.join(dataset_dir, "idat")

    # check if already downloaded
    if os.path.exists(idat_dir):
        idat_files = list(Path(idat_dir).glob("*.idat"))
        if len(idat_files) > 0:
            return {
                "status": "cached",
                "idat_dir": idat_dir,
                "n_files": len(idat_files)
            }

    os.makedirs(idat_dir, exist_ok=True)

    # parse FTP URL
    # e.g. ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE90nnn/GSE90496/
    if not ftp_link:
        return {"status": "error", "message": "No FTP link available"}

    ftp_link = ftp_link.replace("ftp://", "")
    host = ftp_link.split("/")[0]
    base_path = "/" + "/".join(ftp_link.split("/")[1:])

    try:
        ftp = ftplib.FTP(host, timeout=60)
        ftp.login()

        # look for supplementary files directory
        supp_path = base_path.rstrip("/") + "/suppl/"

        try:
            ftp.cwd(supp_path)
            files = ftp.nlst()
        except Exception:
            ftp.cwd(base_path)
            files = ftp.nlst()

        # find IDAT tar.gz file
        idat_archives = [f for f in files if "idat" in f.lower() and (f.endswith(".tar.gz") or f.endswith(".gz"))]

        if not idat_archives:
            ftp.quit()
            return {
                "status": "error",
                "message": f"No IDAT files found in GEO FTP. Available files: {files[:10]}"
            }

        # download first IDAT archive (could be multiple)
        downloaded = []
        for archive in idat_archives[:1]:  # start with one to save time
            local_path = os.path.join(dataset_dir, archive)

            if not os.path.exists(local_path):
                with open(local_path, "wb") as f:
                    ftp.retrbinary(f"RETR {archive}", f.write)

            downloaded.append(local_path)

        ftp.quit()

        # extract archives
        for archive_path in downloaded:
            if archive_path.endswith(".tar.gz"):
                import tarfile
                with tarfile.open(archive_path, "r:gz") as tar:
                    tar.extractall(idat_dir)
            elif archive_path.endswith(".gz"):
                out_path = os.path.join(idat_dir, os.path.basename(archive_path[:-3]))
                with gzip.open(archive_path, "rb") as f_in:
                    with open(out_path, "wb") as f_out:
                        shutil.copyfileobj(f_in, f_out)

        idat_files = list(Path(idat_dir).glob("**/*.idat"))

        return {
            "status": "success",
            "idat_dir": idat_dir,
            "n_files": len(idat_files),
            "files": [str(f) for f in idat_files[:5]]
        }

    except Exception as e:
        return {"status": "error", "message": str(e)}
