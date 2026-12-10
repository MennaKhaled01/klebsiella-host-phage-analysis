#!/usr/bin/env python3
import argparse, os, re
import pandas as pd
from Bio import SeqIO

RBP = re.compile(r"tail ?fib(er|re)|tail ?spike|receptor[- ]binding|depolymerase|pectate lyase|pectin lyase|"
                 r"endosialidase|sialidase|hyaluronidase|polysaccharide|lyase|baseplate (wedge|hub)?.*(fib|spike)", re.I)
TAIL = re.compile(r"tail|baseplate|portal|neck|sheath|tube", re.I)

ap = argparse.ArgumentParser()
ap.add_argument("--workdir", required=True)
ap.add_argument("--min-unannotated-aa", type=int, default=400)
a = ap.parse_args()
W = a.workdir
os.makedirs(f"{W}/04_rbp", exist_ok=True)
ids = [l.strip() for l in open(f"{W}/phage_ids.txt") if l.strip()]

allp = open(f"{W}/04_rbp/all_proteins.faa", "w")
rows, rbp_fa = [], open(f"{W}/04_rbp/rbp_candidates.faa", "w")
for acc in ids:
    gbk = f"{W}/03_pharokka/{acc}/{acc}.gbk"
    if not os.path.exists(gbk):
        print("missing", gbk)
        continue
    for rec in SeqIO.parse(gbk, "genbank"):
        cds = [f for f in rec.features if f.type == "CDS"]
        names = []
        for f in cds:
            q = f.qualifiers
            names.append(" ".join(q.get("product", []) + q.get("function", [])))
        for i, f in enumerate(cds):
            q = f.qualifiers
            prot = q.get("translation", [""])[0]
            if not prot:
                continue
            tag = q.get("locus_tag", [f"{acc}_{i+1}"])[0]
            pid = f"{acc}|{rec.id}|{tag}"
            allp.write(f">{pid}\n{prot}\n")
            prod = q.get("product", [""])[0]
            cls = ""
            if RBP.search(prod):
                cls = "annotated"
            elif ("hypothetical" in prod.lower() or not prod) and len(prot) >= a.min_unannotated_aa:
                near = names[max(0, i - 5): i] + names[i + 1: i + 6]
                if any(TAIL.search(n) for n in near):
                    cls = "unannotated_large_near_tail"
            if cls:
                rows.append(dict(accession=acc, contig=rec.id, locus_tag=tag, product=prod,
                                 phrog=";".join(q.get("phrog", [])), start=int(f.location.start) + 1,
                                 end=int(f.location.end), strand=f.location.strand, aa_length=len(prot),
                                 candidate_class=cls, protein_id=pid))
                rbp_fa.write(f">{pid}\n{prot}\n")
allp.close()
rbp_fa.close()
df = pd.DataFrame(rows)
df.to_csv(f"{W}/04_rbp/rbp_candidates.tsv", sep="\t", index=False)
print(df.groupby(["accession", "candidate_class"]).size().to_string() if len(df) else "no candidates found")
print(f"wrote {W}/04_rbp/rbp_candidates.tsv ({len(df)} candidates)")
