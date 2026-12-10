#!/usr/bin/env python3

import argparse
import os
import pandas as pd


def load_tsv(path):
    return pd.read_csv(path, sep="\t") if os.path.exists(path) and os.path.getsize(path) > 0 else pd.DataFrame()


def main():
    ap = argparse.ArgumentParser(description="Correlate Klebsiella phage outputs with host isolate metadata/typing.")
    ap.add_argument("--phage-workdir", required=True, help="Path to phage_work directory")
    ap.add_argument("--kp-table", required=True, help="Path to Klebsiella master_isolates.tsv")
    ap.add_argument("--outdir", default="", help="Output directory (defaults to <phage-workdir>/09_host_correlation)")
    ap.add_argument("--rbp-blast", default="", help="Optional DIAMOND/BLASTp TSV of rbp_candidates vs Klebsiella proteins")
    a = ap.parse_args()

    W = a.phage_workdir
    out_dir = a.outdir or os.path.join(W, "09_host_correlation")
    os.makedirs(out_dir, exist_ok=True)

    # 1. Load phage pipeline outputs
    ph_master = load_tsv(os.path.join(W, "08_synthesis", "master_phage_summary.tsv"))
    rbp_cand = load_tsv(os.path.join(W, "04_rbp", "rbp_candidates.tsv"))

    # 2. Load & filter Klebsiella host cohort
    kp = load_tsv(a.kp_table)
    if kp.empty:
        raise SystemExit(f"ERROR: Could not read or empty Klebsiella table: {a.kp_table}")

    if "in_analysis" in kp.columns:
        kp_clean = kp[kp["in_analysis"].astype(str).str.lower() == "yes"].copy()
    else:
        kp_clean = kp.copy()

    kp_clean["st_label"] = kp_clean["st"].apply(
        lambda x: f"ST{int(float(x))}" if pd.notna(x) and str(x).replace(".", "", 1).isdigit() else "Unassigned"
    )
    kp_clean["kl_clean"] = kp_clean["kl"].fillna("Unknown")
    kp_clean["ocl_clean"] = kp_clean["ocl"].fillna("Unknown")
    kp_clean["lineage"] = kp_clean["st_label"] + "-" + kp_clean["kl_clean"]
    kp_clean["source_clean"] = kp_clean["source_group"].fillna("other")

    # Save cleaned analysis host cohort for plotting
    kp_clean.to_csv(os.path.join(out_dir, "kp_analysis_cohort.tsv"), sep="\t", index=False)

    # 3. Host Surface Receptor (KL x OCL) Summary
    surf_summary = (
        kp_clean.groupby(["kl_clean", "ocl_clean"], as_index=False)
        .agg(
            n_isolates=("sample", "count"),
            pct_cohort=("sample", lambda s: round(100.0 * len(s) / len(kp_clean), 1)),
            n_carbapenemase_pos=("carbapenemase_positive", lambda s: int((s == "yes").sum())),
            pct_carbapenemase_pos=("carbapenemase_positive", lambda s: round(100.0 * (s == "yes").mean(), 1)),
            median_amr_genes=("n_amr_genes", "median"),
            dominant_sts=("st_label", lambda s: ";".join(s.value_counts().head(3).index)),
        )
        .sort_values("n_isolates", ascending=False)
    )
    surf_summary.to_csv(os.path.join(out_dir, "kp_surface_receptor_summary.tsv"), sep="\t", index=False)

    # 4. Clinical Lineage (ST-KL-OCL) & AMR Burden Summary
    lin_summary = (
        kp_clean.groupby(["lineage", "st_label", "kl_clean", "ocl_clean"], as_index=False)
        .agg(
            n_isolates=("sample", "count"),
            n_carbapenemase_pos=("carbapenemase_positive", lambda s: int((s == "yes").sum())),
            mean_amr_genes=("n_amr_genes", "mean"),
            median_amr_genes=("n_amr_genes", "median"),
            top_sources=("source_clean", lambda s: ";".join(s.value_counts().head(3).index)),
        )
        .sort_values("n_isolates", ascending=False)
    )
    lin_summary["mean_amr_genes"] = lin_summary["mean_amr_genes"].round(1)
    lin_summary.to_csv(os.path.join(out_dir, "kp_lineage_amr_summary.tsv"), sep="\t", index=False)

    # 5. Phage RBP & Genomic Profile Summary Table
    if not ph_master.empty:
        ph_out = ph_master.copy()
        if not rbp_cand.empty:
            hyp_counts = (
                rbp_cand[rbp_cand["candidate_class"] != "annotated"]
                .groupby("accession")
                .size()
                .rename("n_tail_proximal_hypothetical_rbps")
                .reset_index()
            )
            ph_out = ph_out.merge(hyp_counts, on="accession", how="left")
            ph_out["n_tail_proximal_hypothetical_rbps"] = ph_out["n_tail_proximal_hypothetical_rbps"].fillna(0).astype(int)
        ph_out.to_csv(os.path.join(out_dir, "phage_cohort_features.tsv"), sep="\t", index=False)

    # 6. Phage-to-Host Context Table (combining Phage RBP profile with top Host KL/OCL groups)
    top_kls = surf_summary.head(6).copy()
    phage_host_rows = []
    if not ph_master.empty:
        for _, pr in ph_master.iterrows():
            acc = pr["accession"]
            pname = str(pr.get("organism", acc)).replace("Klebsiella phage ", "").replace("vB_Kpn_", "")
            n_rbp = int(pr.get("n_rbp_candidates", 0))
            n_ann = int(pr.get("n_annotated_rbps", 0))
            n_hyp = max(0, n_rbp - n_ann)
            if n_rbp >= 5:
                arch_class = "Multi-RBP + unannotated tail-proximal candidates"
            elif n_rbp == 1:
                arch_class = "Single RBP candidate"
            else:
                arch_class = "Dual annotated RBP/tail candidates"
            for _, hr in top_kls.iterrows():
                phage_host_rows.append({
                    "phage_accession": acc,
                    "phage_name": pname,
                    "phage_length_bp": pr.get("length_bp"),
                    "lifestyle_call": pr.get("lifestyle_call"),
                    "bacphlip_virulent": pr.get("bacphlip_virulent"),
                    "n_rbp_candidates": n_rbp,
                    "n_annotated_rbps": n_ann,
                    "n_hypothetical_tail_rbps": n_hyp,
                    "rbp_architecture_group": arch_class,
                    "target_kl": hr["kl_clean"],
                    "target_ocl": hr["ocl_clean"],
                    "host_isolates_in_group": int(hr["n_isolates"]),
                    "host_pct_cohort": hr["pct_cohort"],
                    "host_carbapenemase_pos": int(hr["n_carbapenemase_pos"]),
                    "host_median_amr_genes": hr["median_amr_genes"],
                    "host_dominant_sts": hr["dominant_sts"],
                })
    if phage_host_rows:
        pd.DataFrame(phage_host_rows).to_csv(
            os.path.join(out_dir, "phage_host_priority_matrix.tsv"), sep="\t", index=False
        )

    # 7. Optional RBP-to-Klebsiella sequence homology integration
    if a.rbp_blast and os.path.exists(a.rbp_blast) and os.path.getsize(a.rbp_blast) > 0:
        bh = pd.read_csv(
            a.rbp_blast,
            sep="\t",
            header=None,
            names=["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"],
        )
        bh["phage_acc"] = bh["qseqid"].str.split("|").str[0]
        bh["kp_sample"] = bh["sseqid"].str.split("|").str[0]
        bh["qcov"] = 100.0 * bh["length"] / bh["qlen"]
        bh_merged = bh.merge(
            kp_clean[["sample", "st_label", "kl_clean", "ocl_clean", "source_clean", "carbapenemase_positive", "n_amr_genes"]],
            left_on="kp_sample",
            right_on="sample",
            how="inner",
        )
        bh_merged.to_csv(os.path.join(out_dir, "rbp_kp_sequence_hits.tsv"), sep="\t", index=False)

    print(f"Correlation tables written to: {out_dir}")
    print(f"  - kp_analysis_cohort.tsv ({len(kp_clean)} isolates)")
    print(f"  - kp_surface_receptor_summary.tsv ({len(surf_summary)} KLxOCL combinations)")
    print(f"  - kp_lineage_amr_summary.tsv ({len(lin_summary)} ST-KL-OCL lineages)")
    if phage_host_rows:
        print(f"  - phage_host_priority_matrix.tsv ({len(phage_host_rows)} phage x top-surface pairs)")


if __name__ == "__main__":
    main()