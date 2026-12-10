#!/usr/bin/env bash
set -euo pipefail

BASE=${1:-./results}
LOG="$BASE/logs"
mkdir -p "$LOG"

if command -v mamba >/dev/null 2>&1; then PM=mamba; else PM=conda; fi
CH="-c conda-forge -c bioconda"
PKGS=(python=3.11 pandas seqkit skani mlst ncbi-amrfinderplus kaptive)

if conda env list | awk '{print $1}' | grep -qx "kp_typing"; then
  $PM install -y -n kp_typing $CH "${PKGS[@]}" || {
    $PM install -y -n kp_typing $CH "${PKGS[@]:0:6}"
    conda run -n kp_typing pip install --upgrade kaptive
  }
else
  $PM create -y -n kp_typing $CH "${PKGS[@]}" || {
    $PM create -y -n kp_typing $CH "${PKGS[@]:0:6}"
    conda run -n kp_typing pip install --upgrade kaptive
  }
fi

conda run -n kp_typing amrfinder -u

{
  date -I
  conda run -n kp_typing which kaptive mlst amrfinder skani seqkit
  conda run -n kp_typing kaptive --version
  conda run -n kp_typing mlst --version
  conda run -n kp_typing amrfinder --version
  conda run -n kp_typing skani --version
  conda run -n kp_typing seqkit version
  conda run -n kp_typing mlst --list | tr ' ' '\n' | grep -i klebsiella || true
} 2>&1 | tee "$LOG/typing_tool_versions.txt"
