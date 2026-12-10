#!/usr/bin/env bash
set -euo pipefail
W="${1:?workdir}"; DB="${2:?db dir}"; T="${3:-4}"
[[ "$T" =~ ^[0-9]+$ ]] || { echo "ERROR: THREADS must be an integer, got: '$T'" >&2; exit 1; }
mkdir -p "$W/03_pharokka"

python - <<'PY'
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
PY

while read -r acc; do
  [ -z "$acc" ] && continue
  out="$W/03_pharokka/$acc"
  if [ -s "$out/${acc}.gbk" ]; then echo "skip $acc (done)"; continue; fi
  nc=$(grep -c '^>' "$W/fasta/$acc.fna")
  extra=""; [ "$nc" -gt 1 ] && extra="-m"
  pharokka run -i "$W/fasta/$acc.fna" -o "$out" -d "$DB/pharokka" -t "$T" -p "$acc" -f $extra
done < "$W/phage_ids.txt"
echo "Pharokka outputs in $W/03_pharokka/<accession>/"
