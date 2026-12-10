#!/usr/bin/env python3
import argparse
import glob
import os
import re
import sys
import pandas as pd


def sample_id(x):
    x = os.path.basename(str(x).strip())
    return re.sub(r"\.(fna|fa|fasta)(\.gz)?$", "", x)


def need(df, cols, label):
    low = {c.lower(): c for c in df.columns}
    out = {}
    for key, options in cols.items():
        hit = next((low[o] for o in options if o in low), None)
        if hit is None:
            sys.exit(f"{label}: no column like {options} (found: {list(df.columns)})")
        out[key] = hit
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qc-dir", default="./results/qc")
    ap.add_argument("--seqkit", default=None)
    ap.add_argument("--skani", default=None)
    ap.add_argument("--checkm2", default=None)
    ap.add_argument("--metadata", default=None)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--min-ani", type=float, default=95.0)
    ap.add_argument("--min-af", type=float, default=80.0)
    ap.add_argument("--min-compl", type=float, default=95.0)
    ap.add_argument("--max-contam", type=float, default=5.0)
    ap.add_argument("--min-len", type=float, default=4.9e6)
    ap.add_argument("--max-len", type=float, default=6.3e6)
    ap.add_argument("--max-contigs", type=int, default=300)
    a = ap.parse_args()

    if a.qc_dir:
        d = a.qc_dir
        def first(pattern, label):
            hits = sorted(glob.glob(os.path.join(d, pattern)))
            if not hits:
                sys.exit(f"{label}: nothing matching {pattern} in {d}")
            return hits[0]
        a.seqkit = a.seqkit or first("assembly_stats.tsv", "seqkit")
        a.skani = a.skani or first("ani*.tsv", "skani")
        a.checkm2 = a.checkm2 or first("checkm2_out/quality_report.tsv", "checkm2")
        if a.outdir is None:
            a.outdir = d

    for name in ("seqkit", "skani", "checkm2"):
        if not getattr(a, name):
            sys.exit(f"missing --{name}")

    s = pd.read_csv(a.seqkit, sep="\t")
    c = need(s, {"file": ["file"], "n": ["num_seqs"], "len": ["sum_len"], "n50": ["n50"], "gc": ["gc(%)", "gc"], "nn": ["sum_n"]}, "seqkit")
    s = pd.DataFrame({
        "sample": s[c["file"]].map(sample_id),
        "contigs": s[c["n"]],
        "length": s[c["len"]],
        "n50": s[c["n50"]],
        "gc": s[c["gc"]],
        "n_bases": s[c["nn"]],
    })

    k = pd.read_csv(a.skani, sep="\t")
    c = need(k, {"q": ["query_file"], "ani": ["ani"], "afq": ["align_fraction_query"]}, "skani")
    k = pd.DataFrame({
        "sample": k[c["q"]].map(sample_id),
        "ani": k[c["ani"]],
        "aligned_fraction_query": k[c["afq"]],
    }).sort_values("ani", ascending=False).drop_duplicates("sample")

    q = pd.read_csv(a.checkm2, sep="\t")
    c = need(q, {"name": ["name"], "comp": ["completeness"], "cont": ["contamination"]}, "checkm2")
    q = pd.DataFrame({
        "sample": q[c["name"]].map(sample_id),
        "completeness": q[c["comp"]],
        "contamination": q[c["cont"]],
    })

    t = s.merge(k, on="sample", how="left").merge(q, on="sample", how="left")
    if a.metadata and os.path.exists(a.metadata):
        md = pd.read_csv(a.metadata, sep="\t", dtype=str)
        t = t.merge(md, on="sample", how="left")

    def verdict(r):
        fail, warn = [], []
        if pd.isna(r["ani"]):
            fail.append("no_skani_hit")
        else:
            if r["ani"] < a.min_ani:
                fail.append(f"ANI<{a.min_ani:g}")
            if r["aligned_fraction_query"] < a.min_af:
                fail.append(f"aligned_fraction<{a.min_af:g}")
        if pd.isna(r["completeness"]):
            warn.append("no_checkm2")
        else:
            if r["completeness"] < a.min_compl:
                fail.append(f"completeness<{a.min_compl:g}")
            if r["contamination"] > a.max_contam:
                fail.append(f"contamination>{a.max_contam:g}")
        if not (a.min_len <= r["length"] <= a.max_len):
            fail.append("length_out_of_range")
        if r["contigs"] > a.max_contigs:
            fail.append(f"contigs>{a.max_contigs}")
        return pd.Series({"qc_status": "FAIL" if fail else "PASS", "qc_reasons": ";".join(fail + warn)})

    t = pd.concat([t, t.apply(verdict, axis=1)], axis=1)
    os.makedirs(a.outdir, exist_ok=True)
    t.to_csv(os.path.join(a.outdir, "qc_summary.tsv"), sep="\t", index=False)
    t.loc[t.qc_status == "PASS", "sample"].to_csv(os.path.join(a.outdir, "qc_pass_samples.txt"), index=False, header=False)

    print(f"{len(t)} genomes: {(t.qc_status == 'PASS').sum()} PASS, {(t.qc_status == 'FAIL').sum()} FAIL")
    if (t.qc_status == "FAIL").any():
        print(t.loc[t.qc_status == "FAIL", ["sample", "length", "contigs", "ani", "completeness", "contamination", "qc_reasons"]].to_string(index=False))


if __name__ == "__main__":
    main()
