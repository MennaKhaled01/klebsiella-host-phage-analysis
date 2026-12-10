#!/usr/bin/env python3
import argparse, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--workdir", required=True)
a = ap.parse_args()
W = a.workdir
p = f"{W}/06_relatedness/skani_edges.tsv"
ids = [l.strip() for l in open(f"{W}/phage_ids.txt") if l.strip()]
if not os.path.exists(p) or os.path.getsize(p) == 0:
    print("no skani edges (all pairs below the -s threshold or run failed)")
    edges = pd.DataFrame()
else:
    edges = pd.read_csv(p, sep="\t")
rows = []
for _, e in edges.iterrows():
    r = os.path.basename(e["Ref_file"]).replace(".fna", "")
    q = os.path.basename(e["Query_file"]).replace(".fna", "")
    af = min(e["Align_fraction_ref"], e["Align_fraction_query"])
    ani = e["ANI"]
    label = ("same species range" if ani >= 95 and af >= 85 else
             "same genus range" if ani >= 70 and af >= 50 else "partial or low similarity")
    rows.append(dict(phage_a=r, phage_b=q, ani=ani, min_aligned_fraction=round(af, 1), reading=label))
df = pd.DataFrame(rows)
df.to_csv(f"{W}/06_relatedness/phage_pairs.tsv", sep="\t", index=False)
print(df.to_string(index=False) if len(df) else "")
linked = set(df.phage_a) | set(df.phage_b) if len(df) else set()
print("phages with no related partner above threshold:", ", ".join(sorted(set(ids) - linked)) or "none")
