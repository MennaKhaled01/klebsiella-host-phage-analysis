#!/usr/bin/env bash
set -euo pipefail

GEN=${1:-./genomes}
OUT=${2:-./results/defensefinder}
PASS=${3:-}
THREADS=${THREADS:-4}
DF_ENV=${DF_ENV:-defensefinder}
EXCLUDE_REGEX=${EXCLUDE_REGEX:-SAMEA123108066|SAMEA123108081}

[ -d "$GEN" ] || { echo "Genome directory not found: $GEN" >&2; exit 1; }
mkdir -p "$OUT/runs" "$OUT/logs"
LIST="$OUT/genomes_to_scan.txt"
: > "$LIST"

resolve_fasta() {
  local raw base ext candidate
  raw=$(echo "$1" | tr -d '\r' | xargs)
  [ -z "$raw" ] && return 0
  [[ "$raw" =~ ^# ]] && return 0
  [ -f "$raw" ] && { echo "$raw"; return 0; }

  base=$(basename "$raw")
  base="${base%.fna}"; base="${base%.fasta}"; base="${base%.fa}"
  for ext in fna fasta fa; do
    candidate="$GEN/${base}.${ext}"
    [ -f "$candidate" ] && { echo "$candidate"; return 0; }
  done
  echo "missing FASTA for '$raw' in $GEN" >&2
  return 1
}

if [ -n "$PASS" ]; then
  while IFS= read -r line || [ -n "$line" ]; do
    resolved=$(resolve_fasta "$line") || exit 1
    [ -z "$resolved" ] && continue
    [ -n "$EXCLUDE_REGEX" ] && echo "$resolved" | grep -qE "$EXCLUDE_REGEX" && continue
    echo "$resolved" >> "$LIST"
  done < "$PASS"
else
  shopt -s nullglob
  for f in "$GEN"/*.fna "$GEN"/*.fasta "$GEN"/*.fa; do
    [ -n "$EXCLUDE_REGEX" ] && echo "$f" | grep -qE "$EXCLUDE_REGEX" && continue
    echo "$f" >> "$LIST"
  done
  shopt -u nullglob
fi

sort -u -o "$LIST" "$LIST"
N=$(wc -l < "$LIST")
[ "$N" -gt 0 ] || { echo "No assemblies found to scan." >&2; exit 1; }
while IFS= read -r f; do [ -s "$f" ] || { echo "Empty file: $f" >&2; exit 1; }; done < "$LIST"

{ date -I; conda run -n "$DF_ENV" defensefinder version; } > "$OUT/logs/versions.txt" 2>&1 || true

: > "$OUT/failed_defensefinder.txt"
while IFS= read -r f; do
  fname=$(basename "$f")
  s="${fname%.fna}"; s="${s%.fasta}"; s="${s%.fa}"
  run_dir="$OUT/runs/${s}"
  [ -s "$run_dir/${s}_defense_finder_systems.tsv" ] && continue
  mkdir -p "$run_dir"
  conda run -n "$DF_ENV" defensefinder run \
    --workers "$THREADS" \
    --out-dir "$run_dir" \
    --prefix "$s" \
    "$f" > "$OUT/logs/df_${s}.out" 2> "$OUT/logs/df_${s}.log" \
    || echo "$s" >> "$OUT/failed_defensefinder.txt"
done < "$LIST"

echo "Scanned: $N | Failed DefenseFinder: $(wc -l < "$OUT/failed_defensefinder.txt")"
