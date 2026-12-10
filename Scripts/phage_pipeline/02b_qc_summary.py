#!/usr/bin/env python3
import argparse, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--workdir", required=True)
ap.add_argument("--min-completeness", type=float, default=90)
ap.add_argument("--max-contamination", type=float, default=5)
a = ap.parse_args()
W = a.workdir

man = pd.read_csv(f"{W}/phage_metadata.tsv", sep="\t")
cv_path = f"{W}/02_qc/checkv_out/quality_summary.tsv"
cv = pd.read_csv(cv_path, sep="\t") if os.path.exists(cv_path) else pd.DataFrame()
if len(cv):
    hdr = {}
    for acc in man.accession:
        with open(f"{W}/fasta/{acc}.fna") as fh:
            for line in fh:
                if line.startswith(">"):
                    hdr[line[1:].split()[0]] = acc
    cv["accession"] = cv.contig_id.map(hdr)
    keep = [c for c in ["accession", "contig_id", "contig_length", "checkv_quality", "completeness",
                        "completeness_method", "contamination", "provirus", "warnings"] if c in cv.columns]
    cv = cv[keep]
    cv = cv.sort_values("contig_length", ascending=False).drop_duplicates("accession")
    man = man.merge(cv, on="accession", how="left")


def flags(r):
    f = []
    if "checkv_quality" not in r or pd.isna(r.get("checkv_quality")):
        f.append("no_checkv")
    c = pd.to_numeric(r.get("completeness"), errors="coerce")
    if pd.notna(c) and c < a.min_completeness:
        f.append(f"completeness<{a.min_completeness:g}")
    k = pd.to_numeric(r.get("contamination"), errors="coerce")
    if pd.notna(k) and k > a.max_contamination:
        f.append(f"contamination>{a.max_contamination:g}")
    L = r.get("length_bp")
    if pd.notna(L) and not (10_000 <= L <= 300_000):
        f.append("length_outside_10-300kb")
    if r.get("n_contigs", 1) and r.get("n_contigs", 1) > 1:
        f.append("multi_contig")
    return ";".join(f) if f else "PASS"


man["qc_flags"] = man.apply(flags, axis=1)
man.to_csv(f"{W}/phage_qc_summary.tsv", sep="\t", index=False)
cols = [c for c in ["accession", "length_bp", "n_contigs", "checkv_quality", "completeness", "contamination", "qc_flags"] if c in man.columns]
print(man[cols].to_string(index=False))
