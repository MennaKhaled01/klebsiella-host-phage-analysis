#!/usr/bin/env python3
import argparse
import glob
import os
import re
import sys
import pandas as pd

CARBAPENEMASE = re.compile(
    r"(?i)^bla(KPC|NDM|VIM|IMP|GES|SIM|SPM|GIM|OXA-(23|24|40|58|143|235|72|27|133|134|164|165"
    r"|48|162|163|181|204|232|244|245|370|405|484|519|535|547))(?![0-9])"
)
ESBL = re.compile(r"(?i)^bla(CTX-M|SHV-(2|5|12)|TEM-(3|4|10|12|26|52)|VEB|PER|GES)(?![0-9])")


def norm(c):
    return re.sub(r"[^a-z0-9]+", "_", str(c).lower()).strip("_")


def sid(x):
    x = os.path.basename(str(x).strip())
    return re.sub(r"\.(fna|fa|fasta)(\.gz)?$", "", x)


def pick(df, options, label, required=True):
    cols = {norm(c): c for c in df.columns}
    for o in options:
        if o in cols:
            return cols[o]
    if required:
        sys.exit(f"{label}: none of {options} found in {list(df.columns)}")
    return None


def standardize_sample_col(df, label):
    col = pick(df, ["sample", "sample_id", "biosample", "accession", "isolate", "assembly"], label)
    out = df.copy()
    out["sample"] = out[col].map(sid)
    return out


def read_kaptive(path, prefix):
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    a = pick(df, ["assembly", "sample", "input"], f"kaptive {prefix}")
    loc = pick(df, ["best_match_locus", "locus", "best_match"], f"kaptive {prefix}")
    conf = pick(df, ["match_confidence", "confidence"], f"kaptive {prefix}")
    out = pd.DataFrame({"sample": df[a].map(sid), f"{prefix}": df[loc], f"{prefix}_confidence": df[conf]})
    for suffix, opts in [
        ("problems", ["problems"]),
        ("missing_genes", ["missing_expected_genes", "missing_genes"]),
        ("identity", ["identity"]),
        ("coverage", ["coverage"]),
    ]:
        col = pick(df, opts, f"kaptive {prefix}", required=False)
        if col:
            out[f"{prefix}_{suffix}"] = df[col]
    return out.drop_duplicates("sample")


def read_mlst(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            st = p[2].strip()
            rows.append({
                "sample": sid(p[0]),
                "mlst_scheme": p[1].strip(),
                "st": "" if st in ("-", "") else st,
                "mlst_alleles": ",".join(p[3:]),
            })
    return pd.DataFrame(rows).drop_duplicates("sample")


def read_amr(path):
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    if df.empty:
        return {"n_amr_genes": 0, "carbapenemase_genes": "", "other_carbapenem_genes": "", "esbl_genes": "", "amr_classes": ""}
    sym = pick(df, ["element_symbol", "gene_symbol"], "amrfinder")
    typ = pick(df, ["type", "element_type"], "amrfinder", required=False)
    sub = pick(df, ["subclass"], "amrfinder", required=False)
    cls = pick(df, ["class"], "amrfinder", required=False)
    carb, other, esbl, classes, amr_genes = set(), set(), set(), set(), set()
    for _, r in df.iterrows():
        g = r[sym].strip()
        if not g:
            continue
        t = r[typ].strip() if typ else ""
        if t and t.upper() not in ("AMR", ""):
            continue
        amr_genes.add(g)
        if CARBAPENEMASE.match(g):
            carb.add(g)
        elif sub and "CARBAPENEM" in r[sub].upper():
            other.add(g)
        if ESBL.match(g):
            esbl.add(g)
        if cls and r[cls].strip():
            classes.add(r[cls].strip())
    return {
        "n_amr_genes": len(amr_genes),
        "carbapenemase_genes": ";".join(sorted(carb)),
        "other_carbapenem_genes": ";".join(sorted(other)),
        "esbl_genes": ";".join(sorted(esbl)),
        "amr_classes": ";".join(sorted(classes)),
    }


def clusters(path, samples, thresholds):
    df = pd.read_csv(path, sep="\t")
    a = pick(df, ["ref_file", "ref_name"], "skani")
    b = pick(df, ["query_file", "query_name"], "skani")
    ani = pick(df, ["ani"], "skani")
    pairs = [(sid(x), sid(y), float(z)) for x, y, z in zip(df[a], df[b], df[ani])]
    out = pd.DataFrame({"sample": samples})
    for t in thresholds:
        parent = {s: s for s in samples}
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for x, y, z in pairs:
            if z >= t and x in parent and y in parent:
                parent[find(x)] = find(y)
        roots = {s: find(s) for s in samples}
        ids = {r: f"C{i + 1:03d}" for i, r in enumerate(sorted(set(roots.values())))}
        out[f"cluster_ani{t:g}"] = [ids[roots[s]] for s in samples]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--qc", required=True)
    ap.add_argument("--kaptive-k", required=True)
    ap.add_argument("--kaptive-o", default=None)
    ap.add_argument("--mlst", required=True)
    ap.add_argument("--amr-dir", required=True)
    ap.add_argument("--skani-triangle", default=None)
    ap.add_argument("--thresholds", default="99.5,99.9,99.99")
    ap.add_argument("--exclude", default="SAMEA123108066,SAMEA123108081")
    ap.add_argument("--out", default="./results/master_isolates.tsv")
    a = ap.parse_args()

    m = standardize_sample_col(pd.read_csv(a.metadata, sep="\t", dtype=str).fillna(""), "metadata")
    q = standardize_sample_col(pd.read_csv(a.qc, sep="\t", dtype=str).fillna(""), "qc")
    excl = {x.strip() for x in a.exclude.split(",") if x.strip()}
    if excl:
        m = m[~m["sample"].isin(excl)].copy()
        q = q[~q["sample"].isin(excl)].copy()

    q = q.drop(columns=[c for c in q.columns if c in m.columns and c != "sample"])
    t = m.merge(q, on="sample", how="left")
    t = t.merge(read_kaptive(a.kaptive_k, "kl"), on="sample", how="left")
    if a.kaptive_o and os.path.exists(a.kaptive_o):
        t = t.merge(read_kaptive(a.kaptive_o, "ocl"), on="sample", how="left")
    t = t.merge(read_mlst(a.mlst), on="sample", how="left")

    amr_rows = []
    for f in sorted(glob.glob(os.path.join(a.amr_dir, "*.amrfinder.tsv"))):
        r = read_amr(f)
        r["sample"] = sid(os.path.basename(f).replace(".amrfinder.tsv", ""))
        amr_rows.append(r)
    if amr_rows:
        t = t.merge(pd.DataFrame(amr_rows).drop_duplicates("sample"), on="sample", how="left")
    else:
        for col in ["n_amr_genes", "carbapenemase_genes", "other_carbapenem_genes", "esbl_genes", "amr_classes"]:
            t[col] = pd.NA if col == "n_amr_genes" else ""

    if a.skani_triangle and os.path.exists(a.skani_triangle):
        t = t.merge(
            clusters(a.skani_triangle, list(t["sample"]), [float(x) for x in a.thresholds.split(",")]),
            on="sample",
            how="left",
        )

    carb_series = t["carbapenemase_genes"].fillna("") if "carbapenemase_genes" in t else pd.Series("", index=t.index)
    t["carbapenemase_positive"] = (carb_series != "").map({True: "yes", False: "no"})
    qc_ok = (t["qc_status"] == "PASS") if "qc_status" in t else pd.Series(True, index=t.index)
    country_ok = (t["country_ok"] != "no") if "country_ok" in t else pd.Series(True, index=t.index)
    t["in_analysis"] = (qc_ok & country_ok).map({True: "yes", False: "no"})

    out_dir = os.path.dirname(os.path.abspath(a.out))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    t.to_csv(a.out, sep="\t", index=False)
    print(f"{len(t)} isolates -> {a.out} (in_analysis={(t['in_analysis'] == 'yes').sum()})")


if __name__ == "__main__":
    main()
