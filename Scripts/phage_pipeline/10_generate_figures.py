#!/usr/bin/env python3

import argparse
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def load_tsv(path):
    return pd.read_csv(path, sep="\t") if os.path.exists(path) and os.path.getsize(path) > 0 else pd.DataFrame()


def main():
    ap = argparse.ArgumentParser(description="Generate publication figures from phage-host correlation outputs.")
    ap.add_argument("--phage-workdir", required=True, help="Path to phage_work directory")
    ap.add_argument("--corr-dir", default="", help="Path to 09_host_correlation directory")
    ap.add_argument("--fig-dir", default="", help="Output directory for figures (defaults to <phage-workdir>/10_figures)")
    ap.add_argument("--dpi", type=int, default=300, help="Output DPI (default: 300)")
    a = ap.parse_args()

    W = a.phage_workdir
    corr_dir = a.corr_dir or os.path.join(W, "09_host_correlation")
    fig_dir = a.fig_dir or os.path.join(W, "10_figures")
    os.makedirs(fig_dir, exist_ok=True)

    ph_master = load_tsv(os.path.join(corr_dir, "phage_cohort_features.tsv"))
    if ph_master.empty:
        ph_master = load_tsv(os.path.join(W, "08_synthesis", "master_phage_summary.tsv"))
    kp_clean = load_tsv(os.path.join(corr_dir, "kp_analysis_cohort.tsv"))
    ani_pairs = load_tsv(os.path.join(W, "06_relatedness", "phage_pairs.tsv"))
    rbp_pairs = load_tsv(os.path.join(W, "07_rbp_compare", "rbp_pairs.tsv"))

    if ph_master.empty or kp_clean.empty:
        raise SystemExit("ERROR: Missing phage_cohort_features.tsv or kp_analysis_cohort.tsv. Run 09_host_correlation.py first.")

    plt.rcParams["font.sans-serif"] = "DejaVu Sans"
    plt.rcParams["axes.edgecolor"] = "#333333"
    plt.rcParams["axes.linewidth"] = 0.8

    # =========================================================================
    # FIGURE 1: 4-Panel Comparative Phage & Clinical Host Overview
    # =========================================================================
    fig = plt.figure(figsize=(16, 11), dpi=a.dpi)
    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.30)

    # Panel A: Phage RBP Repertoire & tRNA Content by Genome Size
    ax1 = fig.add_subplot(gs[0, 0])
    ph_plot = ph_master.copy()
    ph_plot["short_name"] = (
        ph_plot["organism"].astype(str)
        .str.replace("Klebsiella phage ", "", regex=False)
        .str.replace("vB_Kpn_", "", regex=False)
    )
    ph_plot["n_rbp_hyp"] = (ph_plot["n_rbp_candidates"] - ph_plot["n_annotated_rbps"]).clip(lower=0)
    ph_plot = ph_plot.sort_values("length_bp", ascending=True)
    y_pos = np.arange(len(ph_plot))

    ax1.barh(y_pos - 0.18, ph_plot["n_annotated_rbps"], height=0.34, color="#2b5c8f", label="Annotated RBP / Tail Fiber / Spike")
    ax1.barh(y_pos - 0.18, ph_plot["n_rbp_hyp"], left=ph_plot["n_annotated_rbps"], height=0.34, color="#d9822b", label="Large Tail-Proximal Hypothetical")
    ax1.barh(y_pos + 0.18, ph_plot["n_trna"], height=0.34, color="#4a9b7f", label="tRNA Genes")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([f"{r['short_name']}\n({r['length_bp']/1000:.1f} kb)" for _, r in ph_plot.iterrows()], fontsize=9.5, fontweight="bold")
    for idx, (_, r) in enumerate(ph_plot.iterrows()):
        rbp_x = max(float(r["n_rbp_candidates"]), float(r["n_trna"])) + 0.25
        ax1.text(rbp_x, idx - 0.14, f"{int(r['n_rbp_candidates'])} RBPs (V={r['bacphlip_virulent']:.2f})", va="center", fontsize=8.0)
        ax1.text(rbp_x, idx + 0.18, f"{int(r['n_trna'])} tRNAs", va="center", fontsize=8.0, color="#2b5e4c")

    ax1.set_xlabel("Gene / Feature Count", fontsize=10, fontweight="bold")
    ax1.set_title("A. Phage RBP Repertoire & tRNA Content by Genome Size", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax1.set_xlim(0, max(16.0, ph_plot[["n_rbp_candidates", "n_trna"]].max().max() + 5.5))
    ax1.grid(axis="x", linestyle="--", alpha=0.4)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, fontsize=8.2)

    # Panel B: Whole-Genome ANI (Upper) vs Max RBP Identity % (Lower)
    ax2 = fig.add_subplot(gs[0, 1])
    accs = ph_master["accession"].tolist()
    labels = [
        str(o).replace("Klebsiella phage ", "").replace("vB_Kpn_", "")
        for o in ph_master["organism"].tolist()
    ]
    n = len(accs)
    idx_map = {acc: i for i, acc in enumerate(accs)}
    mat = np.eye(n) * 100.0
    for _, r in ani_pairs.iterrows():
        if r["phage_a"] in idx_map and r["phage_b"] in idx_map:
            i, j = idx_map[r["phage_a"]], idx_map[r["phage_b"]]
            mat[min(i, j), max(i, j)] = float(r["ani"])
    if not rbp_pairs.empty:
        for (pa, pb), grp in rbp_pairs.groupby(["phage_a", "phage_b"]):
            if pa in idx_map and pb in idx_map:
                i, j = idx_map[pa], idx_map[pb]
                mat[max(i, j), min(i, j)] = float(grp["full_pident"].max())

    im = ax2.imshow(mat, cmap="YlGnBu", vmin=0, vmax=100)
    ax2.set_xticks(range(n))
    ax2.set_yticks(range(n))
    ax2.set_xticklabels(labels, rotation=35, ha="right", fontsize=9.5, fontweight="bold")
    ax2.set_yticklabels(labels, fontsize=9.5, fontweight="bold")
    for i in range(n):
        for j in range(n):
            val = mat[i, j]
            txt = "100%" if i == j else (f"{val:.1f}%" if val > 0 else "<thresh")
            ax2.text(j, i, txt, ha="center", va="center", fontsize=8.3,
                     color="white" if val > 65 else "#222222", fontweight="bold" if val >= 90 else "normal")
    cbar = plt.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cbar.set_label("Sequence Identity (%)", fontsize=9)
    ax2.set_title("B. Whole-Genome ANI (Upper) vs. Max RBP Identity % (Lower)", fontsize=11, fontweight="bold", loc="left", pad=10)

    # Panel C: Host Surface Receptor Matrix (KL x OCL)
    ax3 = fig.add_subplot(gs[1, 0])
    top_kl = kp_clean["kl_clean"].value_counts().head(6).index.tolist()
    top_ocl = kp_clean["ocl_clean"].value_counts().head(4).index.tolist()
    sub_surf = kp_clean[kp_clean["kl_clean"].isin(top_kl) & kp_clean["ocl_clean"].isin(top_ocl)]
    ct_surf = pd.crosstab(sub_surf["kl_clean"], sub_surf["ocl_clean"]).reindex(index=top_kl, columns=top_ocl, fill_value=0)

    im3 = ax3.imshow(ct_surf.values, cmap="Blues")
    ax3.set_xticks(range(len(top_ocl)))
    ax3.set_yticks(range(len(top_kl)))
    ax3.set_xticklabels(top_ocl, fontsize=9.5, fontweight="bold")
    ax3.set_yticklabels(top_kl, fontsize=9.5, fontweight="bold")
    ax3.set_xlabel("O-Antigen Locus (OCL)", fontsize=10, fontweight="bold")
    ax3.set_ylabel("Capsular Locus (KL)", fontsize=10, fontweight="bold")
    ax3.set_title(f"C. Host Surface Receptor Matrix (KL × OCL, n = {len(kp_clean)})", fontsize=11, fontweight="bold", loc="left", pad=10)
    for i in range(len(top_kl)):
        for j in range(len(top_ocl)):
            v = ct_surf.values[i, j]
            ax3.text(j, i, str(v), ha="center", va="center", fontsize=9.5,
                     color="white" if v > (ct_surf.values.max() * 0.55) else "#222222", fontweight="bold" if v > 0 else "normal")
    cbar3 = plt.colorbar(im3, ax=ax3, fraction=0.046, pad=0.04)
    cbar3.set_label("Isolate Count", fontsize=9)

    # Panel D: Dominant ST-KL Lineages & Carbapenemase Burden
    ax4 = fig.add_subplot(gs[1, 1])
    top_lin = kp_clean["lineage"].value_counts().head(6).index.tolist()
    lin_df = kp_clean[kp_clean["lineage"].isin(top_lin)]
    ct_carb = pd.crosstab(lin_df["lineage"], lin_df["carbapenemase_positive"]).reindex(index=top_lin, columns=["yes", "no"], fill_value=0)

    x_pos = np.arange(len(top_lin))
    ax4.bar(x_pos, ct_carb["yes"], width=0.58, color="#b83b3b", label="Carbapenemase-Positive")
    ax4.bar(x_pos, ct_carb["no"], bottom=ct_carb["yes"], width=0.58, color="#8fa3b0", label="Carbapenemase-Negative")
    ax4.set_xticks(x_pos)
    ax4.set_xticklabels(top_lin, rotation=30, ha="right", fontsize=9, fontweight="bold")
    ax4.set_ylabel("Number of Clinical Isolates", fontsize=10, fontweight="bold")
    ax4.set_title("D. Dominant Clinical Host Lineages (ST-KL) & Carbapenemase Burden", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax4.set_ylim(0, ct_carb.sum(axis=1).max() * 1.18)
    ax4.grid(axis="y", linestyle="--", alpha=0.4)
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)
    for i, lin in enumerate(top_lin):
        tot = ct_carb.loc[lin, "yes"] + ct_carb.loc[lin, "no"]
        cp = ct_carb.loc[lin, "yes"]
        ax4.text(i, tot + 0.6, f"{tot}\n({cp} CP)", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax4.legend(loc="upper right", frameon=True, fontsize=8.5)

    fig.suptitle("Comparative Klebsiella Phage Architecture & Target Clinical Host Landscape", fontsize=13.5, fontweight="bold", y=0.98)
    fig1_png = os.path.join(fig_dir, "fig1_phage_host_correlation_overview.png")
    fig1_pdf = os.path.join(fig_dir, "fig1_phage_host_correlation_overview.pdf")
    plt.savefig(fig1_png, dpi=a.dpi, bbox_inches="tight")
    plt.savefig(fig1_pdf, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: 2-Panel Clinical AMR Load & Specimen Source Profile
    # =========================================================================
    fig2, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(14.5, 5.5), dpi=a.dpi)
    fig2.subplots_adjust(wspace=0.28)

    kl_order = kp_clean["kl_clean"].value_counts().head(6).index.tolist()
    data_box = [kp_clean.loc[kp_clean["kl_clean"] == k, "n_amr_genes"].dropna().values for k in kl_order]
    bp = ax_l.boxplot(data_box, tick_labels=kl_order, patch_artist=True, widths=0.5,
                      medianprops=dict(color="#111111", linewidth=1.8))
    colors_box = ["#3b6e8c", "#4d8fac", "#68a8ad", "#85b89a", "#a3c48c", "#c2cc85"]
    for patch, c in zip(bp["boxes"], colors_box[:len(kl_order)]):
        patch.set_facecolor(c)
        patch.set_alpha(0.85)
    ax_l.set_ylabel("Total AMR Genes per Isolate", fontsize=10, fontweight="bold")
    ax_l.set_xlabel("Host Capsular Locus (KL)", fontsize=10, fontweight="bold")
    ax_l.set_title("A. AMR Gene Load Across Dominant Klebsiella Capsule Types", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax_l.grid(axis="y", linestyle="--", alpha=0.4)
    ax_l.spines["top"].set_visible(False)
    ax_l.spines["right"].set_visible(False)

    top5_kl = kp_clean["kl_clean"].value_counts().head(5).index.tolist()
    src_sub = kp_clean[kp_clean["kl_clean"].isin(top5_kl)].copy()
    src_sub["source_clean"] = src_sub["source_clean"].fillna("other")
    top_srcs = ["respiratory", "blood", "urine", "wound_skin"]
    src_sub["src_plot"] = np.where(src_sub["source_clean"].isin(top_srcs), src_sub["source_clean"], "other")
    ct_src = pd.crosstab(src_sub["kl_clean"], src_sub["src_plot"]).reindex(
        index=top5_kl, columns=["respiratory", "blood", "urine", "wound_skin", "other"], fill_value=0
    )
    bottom_vals = np.zeros(len(ct_src))
    src_colors = {"respiratory": "#2b5c8f", "blood": "#b83b3b", "urine": "#d9822b", "wound_skin": "#4a9b7f", "other": "#9aa5b1"}
    x_k = np.arange(len(ct_src))
    for col in ct_src.columns:
        ax_r.bar(x_k, ct_src[col].values, bottom=bottom_vals, width=0.55, color=src_colors[col], label=col.replace("_", " ").title())
        bottom_vals += ct_src[col].values

    ax_r.set_xticks(x_k)
    ax_r.set_xticklabels(ct_src.index, fontsize=10, fontweight="bold")
    ax_r.set_ylabel("Isolate Count", fontsize=10, fontweight="bold")
    ax_r.set_xlabel("Host Capsular Locus (KL)", fontsize=10, fontweight="bold")
    ax_r.set_title("B. Clinical Specimen Distribution by Host Capsule Type", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax_r.grid(axis="y", linestyle="--", alpha=0.4)
    ax_r.spines["top"].set_visible(False)
    ax_r.spines["right"].set_visible(False)
    ax_r.legend(title="Clinical Source", frameon=True, fontsize=8.5)

    fig2_png = os.path.join(fig_dir, "fig2_klebsiella_host_amr_source_profile.png")
    fig2_pdf = os.path.join(fig_dir, "fig2_klebsiella_host_amr_source_profile.pdf")
    plt.savefig(fig2_png, dpi=a.dpi, bbox_inches="tight")
    plt.savefig(fig2_pdf, bbox_inches="tight")
    plt.close(fig2)

    print(f"Generated figures in: {fig_dir}")
    print(f"  - {fig1_png} (+ .pdf)")
    print(f"  - {fig2_png} (+ .pdf)")


if __name__ == "__main__":
    main()