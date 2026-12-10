#!/usr/bin/env python3
import argparse, glob, os, re
import pandas as pd
from Bio import SeqIO

ap = argparse.ArgumentParser()
ap.add_argument("--workdir", required=True)
a = ap.parse_args()
W = a.workdir
os.makedirs(f"{W}/05_safety", exist_ok=True)
ids = [l.strip() for l in open(f"{W}/phage_ids.txt") if l.strip()]
LYS = re.compile(r"integrase|recombinase|excisionase|repressor|CI-like|CII|anti-repressor|parA|parB|plasmid partition", re.I)
TOX = re.compile(r"toxin|hemolysin|haemolysin|enterotoxin|cytolysin|colicin", re.I)
LYS_CORE = re.compile(r"integrase|excisionase|recombinase|ci-like|cii|anti-repressor", re.I)
TOX_CORE = re.compile(r"(?<!anti)toxin|hemolysin|haemolysin|enterotoxin|cytolysin|colicin", re.I)


def read_tsv(p):
    try:
        return pd.read_csv(p, sep="\t")
    except Exception:
        return pd.DataFrame()


amr = read_tsv(f"{W}/05_safety/amrfinder_phage_proteins.tsv")
rows = []
for acc in ids:
    r = {"accession": acc}
    bp = glob.glob(f"{W}/05_safety/bacphlip/{acc}.fna.bacphlip")
    if bp:
        b = read_tsv(bp[0])
        if len(b):
            v = pd.to_numeric(b.get("Virulent"), errors="coerce").mean()
            t = pd.to_numeric(b.get("Temperate"), errors="coerce").mean()
            r.update(bacphlip_virulent=round(v, 3), bacphlip_temperate=round(t, 3),
                     lifestyle_call="temperate" if t > 0.5 else "virulent")
    gbk = f"{W}/03_pharokka/{acc}/{acc}.gbk"
    lys, tox, ctx_notes, ntrna = [], [], [], 0
    if os.path.exists(gbk):
        for rec in SeqIO.parse(gbk, "genbank"):
            ntrna += sum(1 for f in rec.features if f.type == "tRNA")
            cds = [f for f in rec.features if f.type == "CDS"]
            prods = [" ".join(f.qualifiers.get("product", [])) for f in cds]
            for idx, txt in enumerate(prods):
                flank = " ".join(prods[max(0, idx - 3): idx] + prods[idx + 1: idx + 4])
                if LYS.search(txt):
                    lys.append(txt)
                    if not LYS_CORE.search(txt):
                        flank_lys = bool(LYS_CORE.search(flank))
                        ctx_notes.append(f"{txt}:flank_lysogeny_module={flank_lys}")
                if TOX.search(txt):
                    tox.append(txt)
                    if "antitoxin" in txt.lower():
                        flank_tox = bool(TOX_CORE.search(flank))
                        ctx_notes.append(f"{txt}:flank_toxin={flank_tox}")
    r.update(lysogeny_gene_annotations=";".join(sorted(set(lys))), n_lysogeny_genes=len(lys),
             toxin_like_annotations=";".join(sorted(set(tox))),
             flanking_context_notes=";".join(sorted(set(ctx_notes))), n_trna=ntrna)
    for tag, pat in (("card", "top_hits_card"), ("vfdb", "top_hits_vfdb")):
        fs = glob.glob(f"{W}/03_pharokka/{acc}/*{pat}.tsv")
        d = read_tsv(fs[0]) if fs else pd.DataFrame()
        r[f"pharokka_{tag}_hits"] = len(d)
    if len(amr):
        col = next((c for c in amr.columns if c.lower().startswith("protein")), amr.columns[0])
        sub = amr[amr[col].astype(str).str.startswith(acc + "|")]
        gcol = next((c for c in amr.columns if "symbol" in c.lower()), None)
        r["amrfinder_hits"] = len(sub)
        r["amrfinder_symbols"] = ";".join(sub[gcol].astype(str)) if gcol and len(sub) else ""
    else:
        r["amrfinder_hits"] = 0
        r["amrfinder_symbols"] = ""
    rows.append(r)
df = pd.DataFrame(rows)
df.to_csv(f"{W}/05_safety/phage_safety_summary.tsv", sep="\t", index=False)
print(df.to_string(index=False))
