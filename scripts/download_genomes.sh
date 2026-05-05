#!/usr/bin/env bash
# download_genomes.sh - fetch or verify all benchmark genomes.
# Run from the repository root:
#   bash scripts/download_genomes.sh
#   bash scripts/download_genomes.sh --check
set -euo pipefail

mkdir -p data/samples

BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id"

EXPECTED_FASTA=(
    data/samples/phiX174.fa
    data/samples/lambda_phage.fa
    data/samples/mycoplasma.fa
    data/samples/ecoli_k12.fa
    data/samples/mtb_h37rv.fa
    data/samples/lplantarum.fa
    data/samples/pfalciparum_chr13.fa
    data/samples/human_chr1.fa
    data/samples/grape.fa
    data/samples/zebrafish.fa
    data/samples/sorghum.fa
    data/samples/synthetic_repetitive.fa
)

check_all() {
    local missing=0
    echo "=== Genome inventory ==="
    for fasta in "${EXPECTED_FASTA[@]}"; do
        if [[ -s "$fasta" ]] && grep -q "^>" "$fasta" 2>/dev/null; then
            printf "  OK      %-42s %8s\n" "$fasta" "$(du -h "$fasta" | cut -f1)"
        else
            printf "  MISSING %-42s\n" "$fasta"
            missing=1
        fi
    done
    return "$missing"
}

if [[ "${1:-}" == "--check" ]]; then
    check_all
    exit $?
fi

fetch() {
    local acc="$1" out="$2"
    if [[ -f "$out" ]]; then
        if grep -q "^>" "$out" 2>/dev/null; then
            echo "  already present: $out"
            return
        fi
        echo "  invalid FASTA found, re-downloading: $out"
        rm -f "$out"
    fi
    echo "  downloading $acc -> $out"
    curl -sL --retry 3 "${BASE}=${acc}" -o "$out"
    # Verify non-empty FASTA
    if ! grep -q "^>" "$out" 2>/dev/null; then
        echo "ERROR: download failed or empty for $acc" >&2
        rm -f "$out"
        exit 1
    fi
}

echo "=== Small scaling-benchmark genomes ==="
fetch NC_001422.1 data/samples/phiX174.fa
fetch NC_001416   data/samples/lambda_phage.fa
fetch NC_000908   data/samples/mycoplasma.fa
fetch NC_000913   data/samples/ecoli_k12.fa

echo ""
echo "=== Repetitive-genome benchmarks ==="
fetch NC_000962.3  data/samples/mtb_h37rv.fa          # M. tuberculosis H37Rv ~4.4 Mb (CRISPR + IS6110)
fetch AL935263     data/samples/lplantarum.fa          # L. plantarum WCFS1   ~3.3 Mb (ISP1/ISP2 IS elements)
fetch AL844509.2   data/samples/pfalciparum_chr13.fa   # P. falciparum chr 13 ~3.3 Mb (var gene repeats)

echo ""
echo "=== Large eukaryotic genomes (require gunzip) ==="
# Human chr1 GRCh38 (~248 MB FASTA; indexing peaks ~4 GB RAM)
fetch_large() {
    local url="$1" out="$2" label="$3"
    if [[ -f "$out" ]]; then
        if grep -q "^>" "$out" 2>/dev/null; then
            echo "  already present: $out"
            return
        fi
        echo "  invalid FASTA found, re-downloading: $out"
        rm -f "$out"
    fi
    echo "  downloading $label -> $out"
    local tmp="${out}.gz"
    curl -L --retry 3 --progress-bar "$url" -o "$tmp"
    echo "  decompressing..."
    gunzip -c "$tmp" > "$out"
    rm -f "$tmp"
    if ! grep -q "^>" "$out" 2>/dev/null; then
        echo "ERROR: download failed or not a valid FASTA: $out" >&2
        rm -f "$out"
        exit 1
    fi
    echo "  done: $(du -h "$out" | cut -f1)"
}

fetch_large \
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr1.fa.gz" \
    data/samples/human_chr1.fa \
    "human chr1 GRCh38 (~248 MB)"

# Zebrafish GRCz11 full genome (~1.4 GB FASTA; indexing peaks ~15 GB RAM)
fetch_large \
    "https://hgdownload.soe.ucsc.edu/goldenPath/danRer11/bigZips/danRer11.fa.gz" \
    data/samples/zebrafish.fa \
    "zebrafish GRCz11 full genome (~1.4 GB)"

# Grape Vitis vinifera PN40024 12X.v2 (~490 MB FASTA; indexing peaks ~9 GB RAM)
fetch_large \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/003/745/GCF_000003745.3_12X/GCF_000003745.3_12X_genomic.fna.gz" \
    data/samples/grape.fa \
    "grape Vitis vinifera PN40024 12X.v2 (~490 MB)"

# Sorghum bicolor BTx623 NCBIv3 (~730 MB FASTA; indexing peaks ~13 GB RAM)
fetch_large \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/003/195/GCF_000003195.3_Sorghum_bicolor_NCBIv3/GCF_000003195.3_Sorghum_bicolor_NCBIv3_genomic.fna.gz" \
    data/samples/sorghum.fa \
    "sorghum bicolor BTx623 (~730 MB)"

echo ""
echo "Done."
check_all
