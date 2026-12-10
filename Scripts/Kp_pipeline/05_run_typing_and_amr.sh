#!/usr/bin/env bash
set -euo pipefail

GEN=${1:-./genomes}
OUT=${2:-./results/typing}
PASS=${3:-}
THREADS=${THREADS:-4}
KK=${KAPTIVE_K:-kpsc_k}
KO=${KAPTIVE_O:-kpsc_o}
SCHEME=${MLST_SCHEME:-klebsiella}
EXCLUDE_REGEX=${EXCLUDE_REGEX:-SAMEA123108066|SAMEA123108081}

[ -d "$GEN" ] || { echo "Genome directory not found: $GEN" >&2; exit 1; }
mkdir -p "$OUT/amr" "$OUT/logs"
LIST="$OUT/genomes_to_type.txt"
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
[ "$N" -gt 0 ] || { echo "No assemblies found to type." >&2; exit 1; }
while IFS= read -r f; do [ -s "$f" ] || { echo "Empty file: $f" >&2; exit 1; }; done < "$LIST"

{ date -I; kaptive --version; mlst --version; amrfinder --version; } > "$OUT/logs/versions.txt" 2>&1 || true

echo "[1/4] Kaptive K ($KK)"
xargs -a "$LIST" kaptive assembly "$KK" -o "$OUT/kaptive_k.tsv" > "$OUT/logs/kaptive_k.out" 2> "$OUT/logs/kaptive_k.log"

echo "[2/4] Kaptive O ($KO)"
xargs -a "$LIST" kaptive assembly "$KO" -o "$OUT/kaptive_o.tsv" > "$OUT/logs/kaptive_o.out" 2> "$OUT/logs/kaptive_o.log"

echo "[3/4] mlst ($SCHEME)"
xargs -a "$LIST" mlst --scheme "$SCHEME" --threads "$THREADS" > "$OUT/mlst.tsv" 2> "$OUT/logs/mlst.log"

echo "[4/4] AMRFinderPlus"
: > "$OUT/failed_amrfinder.txt"
while IFS= read -r f; do
  fname=$(basename "$f")
  s="${fname%.fna}"; s="${s%.fasta}"; s="${s%.fa}"
  [ -s "$OUT/amr/${s}.amrfinder.tsv" ] && continue
  amrfinder -n "$f" -O Klebsiella_pneumoniae --plus --threads "$THREADS" \
    -o "$OUT/amr/${s}.amrfinder.tsv" > "$OUT/logs/amr_${s}.out" 2> "$OUT/logs/amr_${s}.log" \
    || echo "$s" >> "$OUT/failed_amrfinder.txt"
done < "$LIST"

echo "Typed: $N | Failed AMRFinderPlus: $(wc -l < "$OUT/failed_amrfinder.txt")"
