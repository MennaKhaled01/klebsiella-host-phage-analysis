#!/usr/bin/env bash
set -euo pipefail

BASE=${1:-./results}
DB=${DB_DIR:-./databases}
LOG="$BASE/logs"
mkdir -p "$DB" "$LOG"

if command -v mamba >/dev/null 2>&1; then PM=mamba; else PM=conda; fi
CH="-c conda-forge -c bioconda"

make_env() {
  local name=$1; shift
  if conda env list | awk '{print $1}' | grep -qx "$name"; then
    $PM install -y -n "$name" $CH "$@"
  else
    $PM create -y -n "$name" $CH "$@"
  fi
}

make_env kp_qc python=3.10 pandas seqkit skani checkm2
if ! find "$DB/checkm2" -name '*.dmnd' 2>/dev/null | grep -q .; then
  conda run -n kp_qc checkm2 database --download --path "$DB/checkm2"
fi

make_env kp_typing python=3.11 pandas seqkit skani kaptive mlst ncbi-amrfinderplus
conda run -n kp_typing amrfinder -u

{
  date -I
  conda run -n kp_qc seqkit version
  conda run -n kp_qc skani --version
  conda run -n kp_qc checkm2 --version
  conda run -n kp_typing kaptive --version
  conda run -n kp_typing mlst --version
  conda run -n kp_typing amrfinder --version
  conda run -n kp_typing skani --version
  conda run -n kp_typing mlst --list | tr ' ' '\n' | grep -i klebsiella || true
} 2>&1 | tee "$LOG/tool_versions.txt"
