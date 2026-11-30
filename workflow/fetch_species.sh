#!/usr/bin/env bash
# Usage: workflow/fetch_species.sh "Genus species" shortname
# Run from the repo root (~/nlr-project) with the nlr environment active.
set -euo pipefail
SP="$1"; SHORT="$2"

# 1. find an assembly (reference first, then best chromosome-level one)
JSON=$(datasets summary genome taxon "$SP" --reference --as-json-lines 2>/dev/null | head -n 1 || true)
if [ -z "$JSON" ]; then
  echo "No reference assembly for $SP; trying chromosome-level assemblies..."
  JSON=$(datasets summary genome taxon "$SP" --assembly-level chromosome --as-json-lines | head -n 1 || true)
fi
[ -n "$JSON" ] || { echo "No assembly found for $SP"; exit 1; }

ACC=$(echo "$JSON" | grep -oE '"accession": ?"GC[FA]_[0-9]+\.[0-9]+"' | head -n 1 | grep -oE 'GC[FA]_[0-9]+\.[0-9]+')
NAME=$(echo "$JSON" | grep -oE '"assembly_name": ?"[^"]*"' | head -n 1 | sed 's/.*: *"\(.*\)"/\1/')
echo "$SP -> $ACC ($NAME)"

# 2. add to species table (once)
if ! grep -q "^$SP"$'\t' species_table.tsv; then
  printf "%s\t%s\t%s\tNCBI\t%s\n" "$SP" "$ACC" "$NAME" "$(date +%F)" >> species_table.tsv
fi

# 3. download
mkdir -p data/raw data/proteomes
datasets download genome accession "$ACC" --include protein,gff3 --filename "data/raw/$SHORT.zip"
rm -rf "data/raw/$SHORT"
unzip -q "data/raw/$SHORT.zip" -d "data/raw/$SHORT"
D="data/raw/$SHORT/ncbi_dataset/data/$ACC"

if [ ! -s "$D/protein.faa" ]; then
  echo "WARNING: no protein.faa for $ACC. This assembly has no NCBI protein annotation."
  echo "Look for the proteome on Ensembl Plants or Sol Genomics Network instead."
  exit 2
fi

# 4. longest isoform per gene
GFF=$(ls "$D"/*.gff | head -n 1)
python3 workflow/longest_isoform.py "$D/protein.faa" "$GFF" "data/proteomes/$SHORT.longest.faa"
seqkit stats "data/proteomes/$SHORT.longest.faa"
