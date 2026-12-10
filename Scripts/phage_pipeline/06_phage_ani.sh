#!/usr/bin/env bash
set -euo pipefail
W="${1:?workdir}"; T="${2:-4}"
[[ "$T" =~ ^[0-9]+$ ]] || { echo "ERROR: THREADS must be an integer, got: '$T'" >&2; exit 1; }
mkdir -p "$W/06_relatedness"
ls "$W"/fasta/*.fna > "$W/06_relatedness/list.txt"
if skani triangle --help 2>&1 | grep -q -- '--small-genomes'; then P="--small-genomes"; else P="-c 30"; fi
skani triangle -l "$W/06_relatedness/list.txt" -E -s 50 $P -t "$T" -o "$W/06_relatedness/skani_edges.tsv"
echo "Edge list: $W/06_relatedness/skani_edges.tsv"
