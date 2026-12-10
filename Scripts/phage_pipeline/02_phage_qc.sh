#!/usr/bin/env bash
set -euo pipefail
W="${1:?workdir}"; DB="${2:?db dir}"; T="${3:-4}"
[[ "$T" =~ ^[0-9]+$ ]] || { echo "ERROR: THREADS must be an integer, got: '$T'" >&2; exit 1; }
mkdir -p "$W/02_qc"
seqkit stats -a -T "$W"/fasta/*.fna > "$W/02_qc/seqkit_stats.tsv"
cat "$W"/fasta/*.fna > "$W/02_qc/all_phages.fna"
CHECKV_DB=$(ls -d "$DB"/checkv/checkv-db-v* | tail -n1)
checkv end_to_end "$W/02_qc/all_phages.fna" "$W/02_qc/checkv_out" -d "$CHECKV_DB" -t "$T"
echo "CheckV table: $W/02_qc/checkv_out/quality_summary.tsv"
