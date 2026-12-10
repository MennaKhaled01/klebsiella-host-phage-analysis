#!/usr/bin/env python3
import argparse
import csv
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
MISSING = {
    "", "not collected", "not applicable", "not available", "missing", "na",
    "n/a", "unknown", "none", "not provided", "restricted access", "not determined",
}
SOURCE_RULES = [
    ("csf", ["csf", "cerebrospinal", "meninge"]),
    ("blood", ["blood", "bacteremia", "bacteraemia", "septic"]),
    ("device", ["cvc", "catheter", "line tip", "tip of", "central line", "tube tip", "drain tip"]),
    ("respiratory", [
        "sputum", "bal", "minibal", "bronch", "tracheal", "endotracheal",
        "respiratory", "lung", "pleural", "chest tube", "throat", "nasal", "aspirate",
    ]),
    ("urine", ["urine", "urinary"]),
    ("wound_skin", ["wound", "swab", "pus", "abscess", "skin", "ulcer", "burn", "foot"]),
    ("body_fluid_other", ["fluid", "ascit", "peritoneal", "drain", "tissue", "bile"]),
]
CLEAN_COLS = [
    "sample", "biosample", "bioproject", "assembly_name", "organism", "year",
    "country", "country_ok", "source_raw", "source_group", "host", "strain",
    "genotype_label", "submitter_center",
]


def get(url, retries=5, delay=1.0):
    err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "kp-metadata/2.0"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:
            err = e
            time.sleep(delay * 2 ** i)
    raise RuntimeError(f"failed after {retries} attempts: {url[:120]} ({err})")


def clean(v):
    v = (v or "").strip()
    return "" if v.lower() in MISSING else v


def year_of(v):
    m = re.search(r"(?<!\d)(19|20)\d{2}(?!\d)", clean(v))
    return m.group(0) if m else ""


def country_of(v):
    return clean(v).split(":")[0].strip()


def source_group(v):
    s = clean(v).lower()
    if not s:
        return ""
    for name, keys in SOURCE_RULES:
        if any(re.search(r"\b" + re.escape(k), s) for k in keys):
            return name
    return "other"


def load_accessions(path):
    seen, out = set(), []
    pat = re.compile(r"\b(?:GC[FA]_\d+\.\d+|SAM[NED][A-Z]?\d+)\b")
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip().startswith("#"):
                continue
            for m in pat.findall(line):
                if m not in seen:
                    seen.add(m)
                    out.append(m)
    return out


def chunks(x, n):
    for i in range(0, len(x), n):
        yield x[i:i + n]


def params(extra, a):
    p = dict(extra)
    p["tool"] = "kp_metadata"
    if a.email:
        p["email"] = a.email
    if a.api_key:
        p["api_key"] = a.api_key
    return urllib.parse.urlencode(p)


def project_of(d):
    for key in ("gb_bioprojects", "rs_bioprojects"):
        for item in d.get(key) or []:
            acc = (item.get("bioprojectaccn") or "").strip() if isinstance(item, dict) else ""
            if acc:
                return acc
    return (d.get("bioprojectaccn") or "").strip()


def assembly_info(accs, a):
    res = {}
    for batch in chunks(accs, 40):
        term = " OR ".join(f"{x}[Assembly Accession]" for x in batch)
        ids = json.loads(get(EUTILS + "esearch.fcgi?" + params(
            {"db": "assembly", "term": term, "retmax": 500, "retmode": "json"}, a
        ))).get("esearchresult", {}).get("idlist", [])
        time.sleep(a.sleep)
        if not ids:
            continue
        doc = json.loads(get(EUTILS + "esummary.fcgi?" + params(
            {"db": "assembly", "id": ",".join(ids), "retmode": "json"}, a
        ))).get("result", {})
        time.sleep(a.sleep)
        for uid in doc.get("uids", ids):
            d = doc.get(uid, {})
            acc = (d.get("assemblyaccession") or "").strip()
            if acc:
                res[acc] = {
                    "assembly_name": d.get("assemblyname", ""),
                    "organism": d.get("organism", ""),
                    "biosample": (d.get("biosampleaccn") or "").strip(),
                    "bioproject": project_of(d),
                    "assembly_level": d.get("assemblystatus", ""),
                }
    return res


def biosample_attrs(bs_accs, a):
    res = {}
    for batch in chunks(sorted(set(bs_accs)), 40):
        term = " OR ".join(f"{x}[Accession]" for x in batch)
        ids = json.loads(get(EUTILS + "esearch.fcgi?" + params(
            {"db": "biosample", "term": term, "retmax": 500, "retmode": "json"}, a
        ))).get("esearchresult", {}).get("idlist", [])
        time.sleep(a.sleep)
        if not ids:
            continue
        root = ET.fromstring(get(EUTILS + "efetch.fcgi?" + params(
            {"db": "biosample", "id": ",".join(ids), "retmode": "xml"}, a
        )))
        time.sleep(a.sleep)
        for bs in root.iter("BioSample"):
            acc = bs.attrib.get("accession", "").strip()
            rec = {}
            for at in bs.iter("Attribute"):
                k = (at.attrib.get("harmonized_name") or at.attrib.get("attribute_name") or "").strip()
                if k and k not in rec:
                    rec[k] = (at.text or "").strip()
            owner = bs.find(".//Owner/Name")
            rec["_center"] = (owner.text or "").strip() if owner is not None else ""
            if acc:
                res[acc] = rec
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--accessions", required=True)
    ap.add_argument("--outprefix", default="./results/metadata")
    ap.add_argument("--expect-country", default="Egypt")
    ap.add_argument("--email", default=None)
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--sleep", type=float, default=None)
    a = ap.parse_args(argv)
    if a.sleep is None:
        a.sleep = 0.12 if a.api_key else 0.4

    raw = load_accessions(a.accessions)
    if not raw:
        sys.exit("no accessions found in " + a.accessions)

    out_dir = os.path.dirname(os.path.abspath(a.outprefix))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    asm_accs = [x for x in raw if x.startswith(("GCF_", "GCA_"))]
    bs_only = [x for x in raw if x.startswith("SAM")]
    ainfo = assembly_info(asm_accs, a) if asm_accs else {}
    bs_all = [v["biosample"] for v in ainfo.values() if v["biosample"]] + bs_only
    battr = biosample_attrs(bs_all, a)

    rows, full_cols, problems = [], [], []
    for acc in raw:
        if acc.startswith(("GCF_", "GCA_")):
            ai = ainfo.get(acc)
            if not ai:
                problems.append(f"{acc}: assembly not found")
                ai = {}
            bsacc = ai.get("biosample", "")
        else:
            ai, bsacc = {}, acc
        at = battr.get(bsacc, {})
        if bsacc and not at:
            problems.append(f"{acc}: BioSample {bsacc} not found")
        for k in at:
            if k not in full_cols:
                full_cols.append(k)
        country = country_of(at.get("geo_loc_name", ""))
        rows.append({
            "sample": acc,
            "biosample": bsacc,
            "bioproject": ai.get("bioproject", ""),
            "assembly_name": ai.get("assembly_name", ""),
            "organism": ai.get("organism", ""),
            "year": year_of(at.get("collection_date", "")),
            "country": country,
            "country_ok": ("yes" if country.lower() == a.expect_country.lower() else "no") if country else "unknown",
            "source_raw": clean(at.get("isolation_source", "")),
            "source_group": source_group(at.get("isolation_source", "")),
            "host": clean(at.get("host", "")),
            "strain": clean(at.get("strain", "") or at.get("isolate", "")),
            "genotype_label": clean(at.get("genotype", "")),
            "submitter_center": at.get("_center", ""),
            "_attrs": at,
        })

    with open(a.outprefix + ".tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, CLEAN_COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    full_cols = [c for c in full_cols if c != "_center"]
    with open(a.outprefix + "_full.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample", "biosample", "bioproject"] + full_cols)
        for r in rows:
            w.writerow([r["sample"], r["biosample"], r["bioproject"]] + [r["_attrs"].get(c, "") for c in full_cols])

    def tab(key):
        d = {}
        for r in rows:
            d[r[key] or "(empty)"] = d.get(r[key] or "(empty)", 0) + 1
        return ", ".join(f"{k}: {v}" for k, v in sorted(d.items()))

    print(f"{len(rows)} accessions -> {a.outprefix}.tsv and {a.outprefix}_full.tsv")
    for key in ["bioproject", "country", "country_ok", "year", "source_group", "organism"]:
        print(f"{key}: {tab(key)}")
    if problems:
        print("\nPROBLEMS:")
        for p in problems:
            print("  " + p)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
