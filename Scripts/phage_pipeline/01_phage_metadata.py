#!/usr/bin/env python3
import argparse, glob, json, os, shutil, sys
import pandas as pd


def dig(d, *path):
    for p in path:
        if not isinstance(d, dict) or p not in d:
            return ""
        d = d[p]
    return d if d is not None else ""


def attrs(rec):
    out = {}
    for a in dig(rec, "assemblyInfo", "biosample", "attributes") or []:
        out[str(a.get("name", "")).lower()] = a.get("value", "")
    return out


def fasta_stats(path):
    n = tot = gc = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
            else:
                s = line.strip().upper()
                tot += len(s)
                gc += s.count("G") + s.count("C")
    return n, tot, (100.0 * gc / tot if tot else 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    rpt = os.path.join(a.data_dir, "assembly_data_report.jsonl")
    if not os.path.exists(rpt):
        sys.exit(f"missing {rpt}")
    recs = [json.loads(l) for l in open(rpt) if l.strip()]
    fa_dir = os.path.join(a.outdir, "fasta")
    os.makedirs(fa_dir, exist_ok=True)

    rows = []
    for r in recs:
        acc = r.get("accession", "")
        at = attrs(r)
        fnas = sorted(glob.glob(os.path.join(a.data_dir, acc, "*.fna")))
        row = {
            "accession": acc,
            "source_db": "RefSeq" if acc.startswith("GCF") else "GenBank",
            "organism": dig(r, "organism", "organismName"),
            "taxid": dig(r, "organism", "taxId"),
            "assembly_name": dig(r, "assemblyInfo", "assemblyName"),
            "assembly_level": dig(r, "assemblyInfo", "assemblyLevel"),
            "release_date": dig(r, "assemblyInfo", "releaseDate"),
            "submitter": dig(r, "assemblyInfo", "submitter") or dig(r, "assemblyInfo", "biosample", "owner", "name"),
            "bioproject": dig(r, "assemblyInfo", "bioprojectAccession"),
            "biosample": dig(r, "assemblyInfo", "biosample", "accession"),
            "isolate_or_strain": at.get("strain") or at.get("isolate") or dig(r, "organism", "infraspecificNames", "isolate"),
            "country": at.get("geo_loc_name", ""),
            "collection_date": at.get("collection_date") or dig(r, "assemblyInfo", "biosample", "collectionDate"),
            "host": at.get("host", "") or at.get("lab_host", ""),
            "isolation_source": at.get("isolation_source", ""),
            "n_contigs_report": dig(r, "assemblyStats", "numberOfContigs"),
            "length_report": dig(r, "assemblyStats", "totalSequenceLength"),
            "fasta_found": bool(fnas),
        }
        if fnas:
            dst = os.path.join(fa_dir, acc + ".fna")
            shutil.copyfile(fnas[0], dst)
            n, tot, gc = fasta_stats(dst)
            row.update(n_contigs=n, length_bp=tot, gc_percent=round(gc, 2))
        rows.append(row)

    df = pd.DataFrame(rows)
    out = os.path.join(a.outdir, "phage_metadata.tsv")
    df.to_csv(out, sep="\t", index=False)
    with open(os.path.join(a.outdir, "phage_ids.txt"), "w") as fh:
        fh.write("\n".join(df.loc[df.fasta_found, "accession"]) + "\n")
    print(df[["accession", "organism", "assembly_name", "country", "host", "length_bp", "gc_percent", "n_contigs"]]
          .to_string(index=False) if "length_bp" in df else df.to_string(index=False))
    print(f"\nwrote {out} ({len(df)} records, {int(df.fasta_found.sum())} with FASTA)")
    miss = df[~df.fasta_found]
    if len(miss):
        print("WARNING: no FASTA for", ", ".join(miss.accession))
        sys.exit(1)


if __name__ == "__main__":
    main()
