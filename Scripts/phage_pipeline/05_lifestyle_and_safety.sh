#!/usr/bin/env bash
set -euo pipefail

W="${1:?Usage: $0 <WORK_DIR> [DB_DIR] [THREADS]}"

if [[ "${2:-}" =~ ^[0-9]+$ ]]; then
  DB_DIR=""
  T="$2"
else
  DB_DIR="${2:-/mnt/d/klebsiella/phage_dbs}"
  T="${3:-8}"
fi

if ! [[ "$T" =~ ^[0-9]+$ ]]; then
  echo "ERROR: THREADS must be an integer, got: '$T'" >&2
  exit 1
fi

mkdir -p "$W/05_safety/bacphlip" "$W/05_safety"

for fna in "$W/fasta"/*.fna; do
  [ -e "$fna" ] || continue
  acc=$(basename "$fna" .fna)
  cp "$fna" "$W/05_safety/bacphlip/$acc.fna"

  n_seqs=$(grep -c '^>' "$W/05_safety/bacphlip/$acc.fna" || true)
  if [ "$n_seqs" -gt 1 ]; then
    bacphlip -i "$W/05_safety/bacphlip/$acc.fna" -f --multi_fasta || echo "bacphlip failed for $acc"
  else
    bacphlip -i "$W/05_safety/bacphlip/$acc.fna" -f || echo "bacphlip failed for $acc"
  fi
done

AMR_DB_FLAG=()
if [ -n "$DB_DIR" ] && [ -d "$DB_DIR/amrfinder" ]; then
  AMR_DB_FLAG=(-d "$DB_DIR/amrfinder")
fi

amrfinder \
  -p "$W/04_rbp/all_proteins.faa" \
  "${AMR_DB_FLAG[@]}" \
  --threads "$T" \
  -o "$W/05_safety/amrfinder_phage_proteins.tsv" || true

echo "done"
