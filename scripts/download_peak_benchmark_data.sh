#!/usr/bin/env bash
# QA inputs only; never run inside generated-code containers.
set -euo pipefail
cd "$(dirname "$0")/.."
mode="${1:-all}"
case "$mode" in atac|chip|all) ;; *) echo "Usage: bash scripts/download_peak_benchmark_data.sh [atac|chip|all]" >&2; exit 2;; esac
temporary=""
trap 'if [[ -n "$temporary" ]]; then rm -f -- "$temporary"; fi' EXIT
download() {
    local url="$1" dest="$2"
    mkdir -p "$(dirname "$dest")"
    if [[ -s "$dest" ]] && gzip -t "$dest" 2>/dev/null; then
        echo "Reusing $dest"
        return
    fi
    temporary="$(mktemp "$dest.part.XXXXXX")"
    curl -fL --retry 3 --connect-timeout 30 "$url" -o "$temporary"
    gzip -t "$temporary"
    mv -f -- "$temporary" "$dest"
    temporary=""
    echo "Verified gzip: $dest"
}
base="https://ftp.ncbi.nlm.nih.gov/geo/samples"
if [[ "$mode" == atac || "$mode" == all ]]; then
    a="GSM8269959_B2B_group1_peaks.narrowPeak.gz"
    b="GSM8269960_B2B_group2_peaks.narrowPeak.gz"
    download "$base/GSM8269nnn/GSM8269959/suppl/$a" "data/geo/GSE267596/$a"
    download "$base/GSM8269nnn/GSM8269960/suppl/$b" "data/geo/GSE267596/$b"
fi
if [[ "$mode" == chip || "$mode" == all ]]; then
    a="GSM6600732_XPC_WT_3H_Rep1.broadPeak.gz"
    b="GSM6600733_XPC_WT_3H_Rep2.broadPeak.gz"
    download "$base/GSM6600nnn/GSM6600732/suppl/$a" "data/geo/GSE214182/$a"
    download "$base/GSM6600nnn/GSM6600733/suppl/$b" "data/geo/GSE214182/$b"
fi
download "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz" \
    "data/reference/gencode.v47.annotation.gtf.gz"
