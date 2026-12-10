#!/usr/bin/env python3
import argparse, subprocess, os
import pandas as pd
from Bio import SeqIO

ap = argparse.ArgumentParser()
ap.add_argument("--workdir", required=True)
ap.add_argument("--threads", default="4")
a = ap.parse_args()
W = a.workdir
d = f"{W}/07_rbp_compare"
os.makedirs(d, exist_ok=True)
recs = list(SeqIO.parse(f"{W}/04_rbp/rbp_candidates.faa", "fasta"))
if len(recs) < 2:
    raise SystemExit("fewer than two RBP candidates; nothing to compare")


def write(name, seqs):
    with open(f"{d}/{name}.faa", "w") as fh:
        for i, s in seqs:
            fh.write(f">{i}\n{s}\n")


full = [(r.id, str(r.seq)) for r in recs]
nterm = [(r.id, str(r.seq)[: len(r.seq) // 2]) for r in recs if len(r.seq) >= 100]
cterm = [(r.id, str(r.seq)[len(r.seq) // 2:]) for r in recs if len(r.seq) >= 100]
res = {}
for name, seqs in (("full", full), ("nterm", nterm), ("cterm", cterm)):
    write(name, seqs)
    subprocess.run(["diamond", "makedb", "--in", f"{d}/{name}.faa", "-d", f"{d}/{name}", "--quiet"], check=True)
    subprocess.run(["diamond", "blastp", "-q", f"{d}/{name}.faa", "-d", f"{d}/{name}", "-o", f"{d}/{name}.tsv",
                    "--very-sensitive", "--evalue", "1e-5", "-p", str(a.threads), "--quiet",
                    "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"], check=True)
    df = pd.read_csv(f"{d}/{name}.tsv", sep="\t", header=None,
                     names=["a", "b", "pident", "alen", "alen_a", "alen_b", "evalue", "bits"])
    df = df[df.a < df.b]
    df["cov"] = 100 * df.alen / df[["alen_a", "alen_b"]].max(axis=1)
    res[name] = df.set_index(["a", "b"])[["pident", "cov"]].rename(columns=lambda c: f"{name}_{c}")
out = pd.concat(res.values(), axis=1).reset_index().rename(columns={"a": "rbp_a", "b": "rbp_b"})
out["phage_a"] = out.rbp_a.str.split("|").str[0]
out["phage_b"] = out.rbp_b.str.split("|").str[0]
out = out[out.phage_a != out.phage_b]
out.round(1).to_csv(f"{d}/rbp_pairs.tsv", sep="\t", index=False)
print(out.round(1).to_string(index=False) if len(out) else "no cross-phage RBP similarity found")
