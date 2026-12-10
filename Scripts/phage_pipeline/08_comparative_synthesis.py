#!/usr/bin/env python3
import argparse, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--workdir", required=True)
a = ap.parse_args()
W = a.workdir
out_dir = f"{W}/08_synthesis"
os.makedirs(out_dir, exist_ok=True)


def load_tsv(path):
    return pd.read_csv(path, sep="\t") if os.path.exists(path) and os.path.getsize(path) > 0 else pd.DataFrame()


qc = load_tsv(f"{W}/phage_qc_summary.tsv")
saf = load_tsv(f"{W}/05_safety/phage_safety_summary.tsv")
rbp = load_tsv(f"{W}/04_rbp/rbp_candidates.tsv")
ani_pairs = load_tsv(f"{W}/06_relatedness/phage_pairs.tsv")
rbp_pairs = load_tsv(f"{W}/07_rbp_compare/rbp_pairs.tsv")

master = qc.copy() if len(qc) else pd.DataFrame({"accession": [l.strip() for l in open(f"{W}/phage_ids.txt") if l.strip()]})
if len(saf):
    master = master.merge(saf, on="accession", how="left")
if len(rbp):
    counts = rbp.groupby("accession").size().rename("n_rbp_candidates").reset_index()
    ann_counts = rbp[rbp["candidate_class"] == "annotated"].groupby("accession").size().rename("n_annotated_rbps").reset_index()
    master = master.merge(counts, on="accession", how="left").merge(ann_counts, on="accession", how="left")
    master["n_rbp_candidates"] = master["n_rbp_candidates"].fillna(0).astype(int)
    master["n_annotated_rbps"] = master["n_annotated_rbps"].fillna(0).astype(int)

master.to_csv(f"{out_dir}/master_phage_summary.tsv", sep="\t", index=False)

pair_rows = []
if len(ani_pairs):
    for _, r in ani_pairs.iterrows():
        pair_rows.append({
            "phage_a": r["phage_a"],
            "phage_b": r["phage_b"],
            "ani": r.get("ani"),
            "min_aligned_fraction": r.get("min_aligned_fraction"),
            "ani_reading": r.get("reading", ""),
        })
ani_df = pd.DataFrame(pair_rows)

rbp_agg = pd.DataFrame()
if len(rbp_pairs):
    sub = rbp_pairs.copy()
    sub["p1"] = sub[["phage_a", "phage_b"]].min(axis=1)
    sub["p2"] = sub[["phage_a", "phage_b"]].max(axis=1)
    agg_map = {c: "max" for c in ["full_pident", "nterm_pident", "cterm_pident"] if c in sub.columns}
    agg_map["rbp_a"] = "count"
    rbp_agg = sub.groupby(["p1", "p2"], as_index=False).agg(agg_map).rename(columns={"p1": "phage_a", "p2": "phage_b", "rbp_a": "n_rbp_pair_hits"})

if len(ani_df):
    ani_df["p1"] = ani_df[["phage_a", "phage_b"]].min(axis=1)
    ani_df["p2"] = ani_df[["phage_a", "phage_b"]].max(axis=1)
    syn = ani_df.drop(columns=["phage_a", "phage_b"]).rename(columns={"p1": "phage_a", "p2": "phage_b"})
    if len(rbp_agg):
        syn = syn.merge(rbp_agg, on=["phage_a", "phage_b"], how="outer")
    else:
        syn["n_rbp_pair_hits"] = 0
elif len(rbp_agg):
    syn = rbp_agg.copy()
else:
    syn = pd.DataFrame()

if len(syn):
    def pattern(row):
        ani_val = pd.to_numeric(row.get("ani"), errors="coerce")
        rbp_id = pd.to_numeric(row.get("full_pident"), errors="coerce")
        if pd.notna(ani_val) and ani_val >= 85 and (pd.isna(rbp_id) or rbp_id < 70):
            return "high_ani_divergent_rbp_candidate"
        if (pd.isna(ani_val) or ani_val < 70) and pd.notna(rbp_id) and rbp_id >= 70:
            return "low_ani_shared_rbp_module"
        if pd.notna(ani_val) and ani_val >= 85 and pd.notna(rbp_id) and rbp_id >= 70:
            return "concordant_genome_and_rbp"
        return "intermediate_or_unlinked"

    syn["comparative_pattern"] = syn.apply(pattern, axis=1)
    syn.to_csv(f"{out_dir}/ani_rbp_synthesis.tsv", sep="\t", index=False)
    print(syn.to_string(index=False))

print(f"\nwrote {out_dir}/master_phage_summary.tsv")
