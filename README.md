# *Klebsiella pneumoniae* genomes from Egypt and *Klebsiella* phage genomes: typing, resistance, defence and phage–host context

This repository covers three steps:
1. Analysing *K. pneumoniae* assemblies (QC, MLST, Kaptive `KL`/`OL`, AMR/carbapenemase/porin calls, anti-phage defence systems, and `master_isolates.tsv`).
2. Analysing six *Klebsiella* phage genomes (CheckV/seqkit QC, Pharokka annotation, receptor-binding protein (RBP) candidate screening, lifestyle and safety checks).
3. Relating the phage candidates to host genomic features (`KL`/`OL`, ST, AMR, defence context).

![Figure 1](results/fig1_population_resistance.png)

![Figure 2](results/fig2_defence_systems.png)

## Contents

- [Dataset](#dataset)
- [Layout](#layout)
- [Setup](#setup)
- [Step 1: *K. pneumoniae* genomes](#step-1-k-pneumoniae-genomes)
- [Step 2: *Klebsiella* phage genomes](#step-2-klebsiella-phage-genomes)
- [Step 3: Host–phage correlation](#step-3-hostphage-correlation)
- [Notes and caveats](#notes-and-caveats)
- [Planned work](#planned-work)
- [Tools](#tools)

## Dataset

- **Host assemblies:** 103 RefSeq assemblies (`GCF_…`, draft, short-read): 102 from Egypt and 1 from Germany. BioProjects: `PRJEB114677` (69 genomes, 67 in the analysis set) and `PRJNA689413` (34).
- **Analysis set (`in_analysis == yes`):** 101 genomes that pass QC and the country check (`GCF_987174425.1` fails QC on length and aligned fraction; `GCF_987173875.1` is the German isolate).
- **Sources (all 103):** respiratory 31, blood 27, urine 20, wound/skin 12, CSF 4, device 2, other body fluid 2, unrecorded 5.
- **Host reference for ANI:** *K. pneumoniae* HS11286 (`NC_016845.1`).
- **Phages:** six complete *Klebsiella* phage genomes (one contig each) in `phage_results/`, all High-quality by CheckV (95.8–100 % completeness, 0 % contamination). Five were submitted by Egyptian institutions and one by the University of Nottingham. The metadata tables do not record isolation country, host or source, so the isolation site of each phage should be taken from its original publication.

| Accession | Phage | Length (bp) | GC % | Submitter |
|---|---|---|---|---|
| `GCA_017347925.1` | KPP-5 | 38,245 | 50.8 | Al-Azhar University |
| `GCF_026411405.1` | vB_Kpn_ZC2 | 48,258 | 47.7 | Zewail City (CMP) |
| `GCF_020475275.1` | ZCKP8 | 48,490 | 47.5 | Zewail City (CMP) |
| `GCF_025630505.1` | vB_Kpn_ZCKp20p | 48,797 | 47.9 | Zewail City (CMP) |
| `GCF_003308535.1` | ZCKP1 | 150,925 | 39.1 | University of Nottingham |
| `GCA_032446425.1` | KZag1 | 157,089 | 46.4 | Zagazig University |

## Layout

```text
.
├── master_isolates.tsv        # merged per-isolate table (start here)
├── metadata.tsv, metadata_full.tsv, kp_full_metadata.tsv
├── QC_Output/                 # host QC tables (seqkit, skani, CheckM2)
├── typing/                    # mlst output, genome list, logs
├── phage_annotation/          # DefenseFinder outputs for the host genomes
├── host_pipeline/             # host scripts 00–07
├── phage_pipeline/            # phage scripts 00–10
├── phage_results/             # phage ids, metadata, QC, safety, RBP tables
├── scripts/make_figures.py    # reproduces Figures 1 and 2
└── figures/
```

## Setup

```bash
export DB_DIR=./databases
bash host_pipeline/00_setup_environments.sh ./results
```

`01_setup_typing_env.sh` rebuilds only `kp_typing` and the AMRFinderPlus database. Recorded versions: CheckM2 1.1.0, mlst 2.35.0, Kaptive 3.3.2, AMRFinderPlus 4.2.7 (database 2026-10-29.1), DefenseFinder 3.0.0 (models 3.1.0). No script creates the DefenseFinder environment or downloads its models. For the phage side, download the Pharokka, CheckV and AMRFinderPlus databases and build `phage_env` and `safety_env` (Python 3.8, `scikit-learn==0.23.1`, `numpy==1.23.5`, needed by BACPHLIP). `phage_env.yml` does not list `matplotlib`, which step 10 needs.

## Step 1: *K. pneumoniae* genomes

Run from the repository root. Assemblies must be named `./genomes/<accession>.fna`; flatten them from `ncbi_dataset/data/<acc>/` after unzipping, and put HS11286 (`NC_016845.1`) at `./reference/ref_kp.fna`.

```bash
datasets download genome accession --inputfile typing/genomes_to_type.txt --include genome \
  --filename kp_genomes.zip && unzip kp_genomes.zip -d kp_genomes_raw

python3 host_pipeline/02_fetch_metadata.py \
  --accessions typing/genomes_to_type.txt --outprefix ./results/metadata --expect-country Egypt

THREADS=4 CHECKM2_DB=./databases/checkm2 bash host_pipeline/03_run_genome_qc.sh \
  ./genomes ./reference/ref_kp.fna ./results/qc

python3 host_pipeline/04_summarize_qc.py --qc-dir ./results/qc --metadata ./results/metadata.tsv

THREADS=4 bash host_pipeline/05_run_typing_and_amr.sh \
  ./genomes ./results/typing ./results/qc/qc_pass_samples.txt

python3 host_pipeline/06_build_master_table.py \
  --metadata ./results/metadata.tsv --qc ./results/qc/qc_summary.tsv \
  --kaptive-k ./results/typing/kaptive_k.tsv --kaptive-o ./results/typing/kaptive_o.tsv \
  --mlst ./results/typing/mlst.tsv --amr-dir ./results/typing/amr \
  --skani-triangle ./results/qc/skani_triangle.tsv --out ./results/master_isolates.tsv

THREADS=4 DF_ENV=defensefinder bash host_pipeline/07_run_defensefinder.sh \
  ./genomes ./results/defensefinder ./results/qc/qc_pass_samples.txt

python3 scripts/make_figures.py --outdir figures
```

**QC pass criteria** (defaults of `04_summarize_qc.py`): ANI to reference ≥ 95 %, aligned fraction ≥ 80 %, CheckM2 completeness ≥ 95 % and contamination ≤ 5 %, genome length 4.9–6.3 Mb, ≤ 300 contigs.

### Host results (101 analysed isolates)

- **Clones and carbapenemases.** ST101 (33), ST147 (23) and ST11 (10) make up two thirds of the set, followed by ST383 (6) and ST1741 (4); 3 isolates have no ST call. 78/101 (77.2 %) carry a carbapenemase: `blaNDM-5;blaOXA-48` (27), `blaOXA-48` (20), `blaNDM-5` (16), `blaNDM-1;blaOXA-48` (6), `blaNDM-1` (6), `blaOXA-181` (2) and `blaKPC-2` (1). NDM and OXA-48-like genes are each present in 55 genomes, and 33 carry both.
- **AMR burden.** 8–39 AMR genes per isolate (median 25, IQR 19–30, mean 23.7, SD 7.1).
- **Capsule and O-antigen.** KL17 (35), KL64 (18), KL15 (11), KL30 (8), KL51 (7); OL2α.1 (56), OL2α.2 (24), OL4 (11). Top KL–OL pairs: KL17-OL2α.1 (33), KL64-OL2α.1 (17), KL15-OL4 (11), KL30-OL2α.2 (7), KL51-OL2α.2 (5), KL104-OL2α.2 (4).
- **ESBLs and porins.** About 85 % of isolates carry an ESBL gene. *ompK35* is altered in 58/101 (57.4 %) and *ompK36* in 72/101 (71.3 %) isolates; among the 78 carbapenemase producers, 52 carry an *ompK35* alteration.
- **Defence systems.** Median 17 systems per genome (range 9–27). ST11 has more (median 21) than ST383 (median 15.5), and carbapenemase-positive genomes have more than negative ones (median 18 vs 15, *p* = 0.011). Both comparisons are exploratory and unadjusted for lineage.
- **Unassigned STs:** `GCF_987166215.1`, `GCF_987170635.1` and `GCF_987173975.1` have no exact ST call (novel alleles or poor typing; not yet checked against PubMLST) and are kept in the analysis set.

### Biological interpretation of the figures

**Figure 1A: a few clones dominate and most carry carbapenemases.** ST101, ST147 and ST11 are lineages widely reported as successful carbapenem-resistant hospital clones. Co-carriage of NDM (a metallo-β-lactamase) and OXA-48-like (a serine carbapenemase) in 33 genomes, 19 of them ST101, leaves few β-lactam options and is the highest-risk profile here.

**Figures 1B–C: capsule and O-antigen follow the clones.** KL17 marks ST101, KL64 ST147 (17/23), KL15 ST11 (10/10), KL30 ST383 (6/6) and KL104 ST1741 (4/4), as expected for clonal expansion. KL51 occurs in both ST147 (4) and ST16 (2), which suggests capsule-locus exchange between lineages. OL2-family loci account for 80/101 genomes and ST11 is uniform for OL4. Capsule and O-antigen are the main phage receptors, so a small number of K/O combinations is relevant to phage therapy design: KL17, KL64 and KL15 together cover 64/101 genomes and 54 of the 78 carbapenemase producers. This describes this collection only.

**Figure 1D: ESBLs and porin lesions.** The *ompK36* loop-3 insertion is present in nearly all ST101, ST11 and ST383 genomes and most ST147; the *ompK35* truncation is concentrated in ST101 and ST147. Porin loss on top of an ESBL can raise carbapenem MICs even with modest carbapenemase expression. This is genotype-based; no MICs were measured.

**Figure 2A: defence repertoires mix near-universal and variable systems.** Type IV restriction (98 % of genomes), AbiE (91 %), PD-T4-3 (84 %), Type I restriction–modification (81 %), retrons (73 %), MazEF (72 %), Lamassu (72 %) and Mok/Hok/Sok (71 %) are the most common. CRISPR–Cas is present in about half of the genomes and CBASS in about 40 %. The variable systems are the most likely to explain differences in phage susceptibility between strains. Many top entries are restriction systems and toxin–antitoxin modules that may serve other functions, so counts are not equal to phage resistance.

**Figure 2B–C: defence content differs between clones.** ST11 is richest and ST383 poorest (Kruskal–Wallis *p* ≈ 8 × 10⁻⁵). Carbapenemase-positive genomes carry more systems, but carbapenemase carriage is itself lineage-dependent, so panel C partly restates panel B. Without a phylogeny-aware test it cannot show that resistance and defence are linked. A hypothesis to test is that defence-rich genomes are also rich in mobile elements.

## Step 2: *Klebsiella* phage genomes

`phage_pipeline/` runs steps 00–08 (setup, metadata, CheckV/seqkit QC, Pharokka, RBP candidates, BACPHLIP and AMRFinderPlus safety screens, skani ANI, RBP similarity, synthesis):

```bash
bash phage_pipeline/run_pipeline.sh \
  --workdir ./phage_work --db-dir ./phage_dbs \
  --data-dir ./phages_raw/ncbi_dataset/data --threads 4 --skip-done
```

Results available in `phage_results/`:

| Phage | RBP candidates (annotated + unannotated) | tRNAs | BACPHLIP virulent | Lysogeny-like flag |
|---|---|---|---|---|
| KPP-5 | 2 (2 + 0) | 0 | 0.999 | none |
| vB_Kpn_ZC2 | 1 (1 + 0) | 1 | 0.900 | ParB-like partition protein |
| ZCKP8 | 1 (1 + 0) | 2 | 0.900 | ParB-like partition protein |
| vB_Kpn_ZCKp20p | 1 (1 + 0) | 1 | 0.912 | ParB-like partition protein |
| ZCKP1 | 10 (9 + 1) | 11 | 0.888 | none (plasmid-antitoxin-like note) |
| KZag1 | 7 (3 + 4) | 5 | 0.970 | translation repressor |

- **QC:** all six pass (single contig, High-quality, no provirus call).
- **Lifestyle:** all six are predicted virulent. ZCKP1 has the weakest call (virulent 0.888, temperate 0.112), and the score is a probability, not a verdict.
- **Safety screens:** no AMRFinderPlus, Pharokka–CARD or Pharokka–VFDB hits in any genome (the AMRFinderPlus run completed, with a header row and zero hits). The lysogeny-like flags are keyword matches with no integrase, excisionase or CI-like gene next to them (`flank_lysogeny_module=False`). A ParB-like protein can be a replication or segregation gene and a translation repressor is not a lysogeny repressor, so these flags are not evidence of temperate behaviour. "No hits" means none in these databases at default thresholds, not proof of safety.
- **RBPs:** the three ~48 kb Zewail City phages (vB_Kpn_ZC2, ZCKP8, vB_Kpn_ZCKp20p) each have a single tail fibre of exactly 827 aa. Whether they are similar in sequence needs the RBP-similarity table (`rbp_pairs.tsv`), which was not available. KPP-5 has a tail fibre (568 aa) and a tail-fibre assembly protein. The two large phages have richer repertoires: ZCKP1 has 9 annotated candidates and KZag1 has 3 annotated tail fibre/spike proteins plus 4 large hypothetical proteins near tail genes (including one of 1,612 aa). These are candidates, not confirmed RBPs: the ZCKP1 list includes assembly and attachment-catalyst proteins and short fragments (102–181 aa), so its true RBP number is probably lower.
- **Not yet reported here:** pairwise ANI (step 06), RBP similarity (step 07) and the synthesis table (step 08). Add `phage_pairs.tsv`, `rbp_pairs.tsv` and `ani_rbp_synthesis.tsv` to describe how related the phages are.

## Step 3: Host–phage correlation

```bash
conda run -n phage_env python3 phage_pipeline/09_host_correlation.py \
  --phage-workdir ./phage_work --kp-table ./master_isolates.tsv

conda run -n phage_env python3 phage_pipeline/10_generate_figures.py --phage-workdir ./phage_work
```

- **Top host surface groups:** KL17-OL2α.1 (33 isolates, 32.7 %, 87.9 % carbapenemase-positive, median 30 AMR genes; ST101), KL64-OL2α.1 (17, 16.8 %, 82.4 %, median 22; ST147 and ST2096), KL15-OL4 (11, 10.9 %, 81.8 %, median 27; ST11 and ST340), followed by KL30-OL2α.2 (7), KL51-OL2α.2 (5) and KL104-OL2α.2 (4).
- **Dominant lineages:** ST101-KL17 (33 isolates, 29 carbapenemase-positive, mean 27.5 / median 30 AMR genes), ST147-KL64 (16 in the summary, which splits by O-locus; 17 in the cohort; 14 carbapenemase-positive), ST11-KL15 (10, 9 positive), ST383-KL30 (6, all positive) and ST147-KL51 (4, all positive).
- **`phage_host_priority_matrix.tsv`** pairs every phage with the six most common host KL/OL groups. It is a context table: nothing in it links a phage to a capsule type.

**How to read this.** Host surface, clone and AMR context shows which clinically important backgrounds a phage panel would need to cover. It does not show lytic activity, adsorption or host range. Even when a phage matches a common capsule type, anti-phage defence systems and surface variation can change susceptibility. RBP, lifestyle and safety calls are computational screens; confirm them with plaque and host-range assays and structural or functional checks before any therapeutic conclusion.

## Notes and caveats

- Use `skani triangle -E` to get the edge list that `06_build_master_table.py` expects.
- ANI clusters (99.5, 99.9, 99.99 %) are single-linkage and can chain intermediate genomes.
- Carbapenemase prevalence differs between the two BioProjects (`PRJEB114677`: 59/67, 88.1 %; `PRJNA689413`: 19/34, 55.9 %), so pooled prevalences describe this collection, not Egyptian *K. pneumoniae* in general. Some isolates may be epidemiologically linked (47 of the 103 genomes fall in one 99.5 % ANI cluster).
- Draft short-read assemblies can split porin loci, operons and defence islands across contigs. Genomic calls do not replace MIC testing, and the statistical comparisons are not adjusted for lineage.
- Every `blaGES` allele is counted as a carbapenemase and an ESBL by `06_build_master_table.py`; none occur here, but the rule would over-call elsewhere.
- `05`, `06` and `07` exclude `SAMEA123108066|SAMEA123108081` by default. These match none of the `GCF_…` IDs used here.
- The stored DefenseFinder outputs are in `phage_annotation/defensefinder/<acc>/`, while `07_run_defensefinder.sh` writes to `runs/<acc>/` and calls `defensefinder`; check the command name against your installed version.
- Phage scripts: step 08 treats a missing RBP hit as "divergent" and applies a 70 % identity rule without a coverage filter; step 06b uses ANI cut-offs that are not taxonomic criteria (use VIRIDIC or vClust for genus/species); step 09 labels RBP architecture from the RBP count alone; `--rbp-blast` in step 09 expects `<sample>|<protein>` subject IDs that the host protein files lack; and steps 09–10 are not in `run_pipeline.sh`.

## Planned work

- Core-genome / core-SNP phylogeny, to adjust the defence and resistance comparisons for population structure.
- Archive the raw Kaptive tables and per-isolate AMRFinderPlus outputs (`typing/amr/` is empty).
- Prophage calling in the host genomes (geNomad, VirSorter2 or PHASTEST), plasmid typing and virulence typing (Kleborate).
- Add the phage ANI, RBP-similarity and synthesis results, and PubMLST checks of the three unassigned STs.
- Add a `LICENSE` file and a defence-summary script.

## Tools

CheckM2, skani, seqkit, mlst / PubMLST, Kaptive, AMRFinderPlus, DefenseFinder, Prodigal, Pharokka, CheckV, BACPHLIP, DIAMOND.
