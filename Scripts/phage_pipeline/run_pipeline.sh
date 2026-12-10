#!/usr/bin/env bash
set -euo pipefail

WORK_DIR="/mnt/d/klebsiella/phage_work"
DB_DIR="/mnt/d/klebsiella/phage_dbs"
DATA_DIR=""
THREADS=8
PHAGE_ENV="phage_env"
SAFETY_ENV="safety_env"
SKIP_DONE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --workdir) WORK_DIR="$2"; shift 2 ;;
    --db-dir) DB_DIR="$2"; shift 2 ;;
    --data-dir) DATA_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --phage-env) PHAGE_ENV="$2"; shift 2 ;;
    --safety-env) SAFETY_ENV="$2"; shift 2 ;;
    --skip-done) SKIP_DONE=1; shift ;;
    *) echo "Unknown arg: $1" >&2; exit 1 ;;
  esac
done

[[ "$THREADS" =~ ^[0-9]+$ ]] || { echo "ERROR: --threads must be numeric, got '$THREADS'" >&2; exit 1; }
mkdir -p "$WORK_DIR"
LOG="$WORK_DIR/pipeline.log"

run_step() {
  local marker="$1"
  shift
  if [[ "$SKIP_DONE" -eq 1 && -f "$WORK_DIR/.done_${marker}" ]]; then
    echo "[SKIP] $marker (already marked done)" | tee -a "$LOG"
    return 0
  fi
  echo "[RUN ] $marker ($(date '+%F %T'))" | tee -a "$LOG"
  "$@" 2>&1 | tee -a "$LOG"
  touch "$WORK_DIR/.done_${marker}"
  echo "[DONE] $marker" | tee -a "$LOG"
}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

run_step "00_setup" bash "$SCRIPT_DIR/00_setup_and_check.sh" "$DB_DIR" "$PHAGE_ENV" "$SAFETY_ENV"
if [[ -n "$DATA_DIR" ]]; then
  run_step "01_metadata" conda run -n "$PHAGE_ENV" python "$SCRIPT_DIR/01_phage_metadata.py" --data-dir "$DATA_DIR" --outdir "$WORK_DIR"
fi
run_step "02_qc" conda run -n "$PHAGE_ENV" bash "$SCRIPT_DIR/02_phage_qc.sh" "$WORK_DIR" "$DB_DIR" "$THREADS"
run_step "02b_qc_summary" conda run -n "$PHAGE_ENV" python "$SCRIPT_DIR/02b_qc_summary.py" --workdir "$WORK_DIR"
run_step "03_annotation" conda run -n "$PHAGE_ENV" bash "$SCRIPT_DIR/03_phage_annotation.sh" "$WORK_DIR" "$DB_DIR" "$THREADS"
run_step "04_rbp" conda run -n "$PHAGE_ENV" python "$SCRIPT_DIR/04_rbp_candidates.py" --workdir "$WORK_DIR"
run_step "05_safety" conda run -n "$SAFETY_ENV" bash "$SCRIPT_DIR/05_lifestyle_and_safety.sh" "$WORK_DIR" "$DB_DIR" "$THREADS"
run_step "05b_safety_summary" conda run -n "$PHAGE_ENV" python "$SCRIPT_DIR/05b_safety_summary.py" --workdir "$WORK_DIR"
run_step "06_ani" conda run -n "$PHAGE_ENV" bash "$SCRIPT_DIR/06_phage_ani.sh" "$WORK_DIR" "$THREADS"
run_step "06b_ani_pairs" conda run -n "$PHAGE_ENV" python "$SCRIPT_DIR/06b_phage_ani_pairs.py" --workdir "$WORK_DIR"
run_step "07_rbp_similarity" conda run -n "$PHAGE_ENV" python "$SCRIPT_DIR/07_rbp_similarity.py" --workdir "$WORK_DIR" --threads "$THREADS"
run_step "08_synthesis" conda run -n "$PHAGE_ENV" python "$SCRIPT_DIR/08_comparative_synthesis.py" --workdir "$WORK_DIR"
