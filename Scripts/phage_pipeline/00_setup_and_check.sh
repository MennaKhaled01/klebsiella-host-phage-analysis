#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DB_DIR="${1:-/mnt/d/klebsiella/phage_dbs}"
PHAGE_ENV="${2:-phage_env}"
SAFETY_ENV="${3:-safety_env}"

if ! command -v conda >/dev/null 2>&1; then
  echo "ERROR: conda not found in PATH" >&2
  exit 1
fi

eval "$(conda shell.bash hook)"

if ! conda env list | awk '{print $1}' | grep -qx "$PHAGE_ENV"; then
  echo "=== Creating $PHAGE_ENV from $SCRIPT_DIR/phage_env.yml ==="
  conda env create -n "$PHAGE_ENV" -f "$SCRIPT_DIR/phage_env.yml"
fi

if ! conda env list | awk '{print $1}' | grep -qx "$SAFETY_ENV"; then
  echo "=== Creating $SAFETY_ENV from $SCRIPT_DIR/safety_env.yml ==="
  conda env create -n "$SAFETY_ENV" -f "$SCRIPT_DIR/safety_env.yml"
fi

echo "=== Checking phage_env ($PHAGE_ENV) and Pharokka dnaapler version parser ==="
conda run -n "$PHAGE_ENV" python - <<'PY'
from pathlib import Path
import re
import pharokka

pkg_dir = Path(pharokka.__file__).resolve().parent
target = pkg_dir / "input_commands.py"
if target.exists():
    txt = target.read_text()
    if "re.search(r\"dnaapler,\\s*version\\s+(\\d+)\\.(\\d+)(?:\\.(\\d+))?\"" not in txt:
        pattern = re.compile(
            r"(?P<indent>[ \t]*)dnaapler_major_version\s*=.*?(?=\n(?P=indent)\S|\Z)",
            re.S,
        )
        m = pattern.search(txt)
        if m:
            ind = m.group("indent")
            replacement = (
                f"{ind}m_ver = re.search(r\"dnaapler,\\s*version\\s+(\\d+)\\.(\\d+)(?:\\.(\\d+))?\", str(dnaapler_out))\n"
                f"{ind}if not m_ver:\n"
                f"{ind}    raise ValueError(f\"Could not parse dnaapler version from: {{dnaapler_out!r}}\")\n"
                f"{ind}dnaapler_major_version = int(m_ver.group(1))\n"
                f"{ind}dnaapler_minor_version = int(m_ver.group(2))\n"
                f"{ind}dnaapler_minorest_version = int(m_ver.group(3) or 0)"
            )
            new_txt = txt[:m.start()] + replacement + txt[m.end():]
            if "import re\n" not in new_txt:
                new_txt = "import re\n" + new_txt
            target.write_text(new_txt)
            print(f"Patched {target}")
        else:
            print(f"Note: dnaapler version block not matched automatically in {target}; verify manually.")
    else:
        print(f"Already patched: {target}")
PY

echo "=== Checking safety_env ($SAFETY_ENV) pins & np.float safety ==="
conda run -n "$SAFETY_ENV" python - <<'PY'
import numpy as np
import sklearn
import bacphlip
from pathlib import Path
import re

print(f"numpy={np.__version__}, sklearn={sklearn.__version__}, bacphlip import ok")
if np.__version__ != "1.23.5" or sklearn.__version__ != "0.23.1":
    print("WARNING: Recommended pins for BACPHLIP compatibility are numpy==1.23.5 and scikit-learn==0.23.1")

pkg_dir = Path(bacphlip.__file__).resolve().parent
patched = 0
for py_file in pkg_dir.rglob("*.py"):
    raw = py_file.read_text()
    fixed = re.sub(r"\bnp\.float\b", "float", raw)
    if fixed != raw:
        py_file.write_text(fixed)
        patched += 1
if patched:
    print(f"Patched np.float in {patched} bacphlip file(s)")
PY

echo "=== Checking databases under $DB_DIR ==="
ls -d "$DB_DIR"/checkv/checkv-db-v* 2>/dev/null || echo "WARNING: CheckV DB not found under $DB_DIR/checkv"
[ -d "$DB_DIR/pharokka" ] && echo "Pharokka DB OK: $DB_DIR/pharokka" || echo "WARNING: Pharokka DB missing at $DB_DIR/pharokka"
[ -d "$DB_DIR/amrfinder" ] && echo "AMRFinder DB OK: $DB_DIR/amrfinder" || echo "Note: $DB_DIR/amrfinder not found (will use default AMRFinder DB if initialized)"
