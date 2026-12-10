#!/usr/bin/env bash
set -euo pipefail

GENOME_DIR=${1:-./genomes}
REF_FASTA=${2:-./reference/ref.fna}
OUT_DIR=${3:-./results/qc}
CHECKM2_DB=${CHECKM2_DB:-./databases/checkm2}
THREADS=${THREADS:-4}

[ -d "$GENOME_DIR" ] || { echo "Genome directory not found: $GENOME_DIR" >&2; exit 1; }
[ -f "$REF_FASTA" ] || { echo "Reference FASTA not found: $REF_FASTA" >&2; exit 1; }

if [ -d "$CHECKM2_DB" ]; then
  DB_FILE=$(find "$CHECKM2_DB" -name "*.dmnd" | head -n 1)
else
  DB_FILE="$CHECKM2_DB"
fi
[ -n "${DB_FILE:-}" ] && [ -f "$DB_FILE" ] || { echo "CheckM2 database not found: $CHECKM2_DB" >&2; exit 1; }

mkdir -p "$OUT_DIR/checkm2_out"

echo "[1/4] seqkit stats"
seqkit stats -a -T "$GENOME_DIR"/*.fna > "$OUT_DIR/assembly_stats.tsv"

echo "[2/4] skani vs reference"
skani dist -q "$GENOME_DIR"/*.fna -r "$REF_FASTA" -t "$THREADS" -o "$OUT_DIR/ani_vs_ref.tsv"

echo "[3/4] CheckM2"
checkm2 predict \
  --threads "$THREADS" \
  -x fna \
  --input "$GENOME_DIR" \
  --output-directory "$OUT_DIR/checkm2_out" \
  --database_path "$DB_FILE" \
  --force

echo "[4/4] skani pairwise triangle"
skani triangle -E -q "$GENOME_DIR"/*.fna -t "$THREADS" -o "$OUT_DIR/skani_triangle.tsv"