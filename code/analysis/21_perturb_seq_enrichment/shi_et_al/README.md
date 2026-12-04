# Perturb-seq enrichment: Shi et al. (2026)

Tests whether the genes changed by knocking out SCZ risk genes in mouse brain
(in vivo Perturb-seq) fall among our SCZ-DEGs and PRS-associated genes in
postmortem DLPFC.

> Status: implemented (2026-12-03). See [Scripts](#scripts) and [Results](#results).

## Source study

Shi T, Korshunova M, ... Jin X. *Genome-scale functional mapping of the
mammalian whole brain with in vivo Perturb-seq.* bioRxiv 2026.
[doi:10.64898/2026.03.16.711480](https://doi.org/10.64898/2026.03.16.711480)

- **Design:** in vivo Perturb-seq of 1,947 disease-associated genes in mouse
  brain, 7.7M cells, 31 binned cell types.
- **DE test:** Wilcoxon rank-sum, perturbed cells vs non-targeting controls,
  within each binned cell type.

## Input data

Folder: `processed-data/perturb-seq-degs/1_shi/`

| File | Sheet | Content |
|---|---|---|
| `media-6.xlsx` | `wilcoxon_de_results_padj_0.1` (Data S6A) | DEGs per perturbation × cell type, `padj < 0.1`. Columns: `deg_names`, `scores`, `logfoldchanges`, `pvals`, `pvals_adj`, `group_name`, `gene_target`, `control_label`, `n_pert_matched`, `n_ctrl_matched`. Row 1 is a title; read with `skip = 1`. |
| `media-8.xlsx` | `Sheet1` (Table S8) | Gene-level annotations for the 1,980 perturbation targets, including `asc-denovo-scz244` (`TRUE` / `FALSE` / `.`). Read with `skip = 1`. |

### Known caveats

- **Only significant genes are reported.** There is no list of tested genes
  and there are no full rankings, so (1) the per-model universe matching
  used for Lee et al. is not possible and (2) the reverse direction (our DEG
  sets against their rankings) cannot be run.
- **The supplement threshold differs from the paper's.** The file lists
  `padj < 0.1`, while the paper's analyses use `padj < 0.05`. We use every row
  in the file (see Decisions).
- **The DEG sets are small.** After the filters below there are 216 DEG rows
  in 50 perturbation × cell-type sets. Most sets contain one gene, often the
  knocked-out gene itself.
- **19 of the 70 SCZ244 targets have no rows in media-6 at all**: Adcy5,
  Ank2, Axl, Brsk2, Dync2h1, Ephb2, Jarid2, Kcnn3, Kdm6b, Magi2, Nr3c2, Nr4a2,
  Pax4, Pclo, Satb1, Slc12a2, Slc52a2, Smad9, Smarcad1. Checked for case,
  whitespace and human-symbol synonyms; none match. This is not specific to
  SCZ genes: 851 of the 1,943 perturbations in media-8 (44%) have no rows,
  consistent with media-6 listing only DEGs. The files cannot tell "tested,
  no DEGs" apart from "too few cells to test".
- **media-8 has duplicate perturbations.** 1,980 rows but 1,943 unique
  perturbations (one row per human ortholog). The only SCZ case is Slc52a2
  (SLC52A1 row FALSE, SLC52A2 row TRUE). A perturbation counts as SCZ244 if
  any of its rows is TRUE.

## Decisions

| Item | Decision |
|---|---|
| Perturbations | `asc-denovo-scz244 == TRUE` in media-8: 70 genes, 51 with any rows in media-6 |
| Cell types (`group_name`) | `001 L5-6 IT Glut`, `005 L4-5 IT CTX Glut`, `007 L2-3 IT CTX Glut`, `022 L5 ET CTX Glut`, `046 CTX-CGE GABA`, `052 Pvalb Gaba`, `053 Sst Gaba` |
| Their DEG definition | Every row in media-6 (`padj < 0.1`, as published). No extra cutoff |
| Direction | Up and down DEGs are **pooled** into one set per perturbation × cell type. Up and down counts are kept for annotation only |
| Target gene | Kept in its own set, since it is one of the reported DEGs. Target genes appear only in sets below minSize, so keeping or removing them does not affect any test. `shi_gene_set_size.csv` flags sets that contain the target (`includes_target`, `target_only`) |
| Our rankings | Our own 13 t-statistic rankings (layer-adjusted SCZ, 7 layer-restricted SCZ, 4 SPG, PRS), the same set used for Lee and Deans. Built by this folder's own `01-prep_our_rankings.R`, a copy of the Lee/Deans script, so the analysis does not depend on another paper's folder |
| Orthologs | `babelgene`, `top = FALSE`, strict one-to-one, mouse symbol → human Ensembl, same code as Lee step 00. The mapping is built from **all** babelgene mouse genes, because there is no tested-gene list |
| Universe | For each of our rankings: our ranked genes that have a one-to-one mouse ortholog. This is the same for every perturbation and cell type |
| Test | fgsea, signed: rank by t, `scoreType = "std"`. Also run undirected (\|t\|, `scoreType = "pos"`) and keep it in the csv/rds, as in Lee step 08 |
| Set sizes | **`minSize = 5`**, `maxSize = 1000`. Every plot states this cutoff |
| Retry | Rerun with `nPermSimple = 10000` when a p-value is NA (`retried` column) |
| Multiple testing | `padj_ranking` is BH within one ranking. `padj_family` is BH across the family's rankings × sets, and is the one used in plots |

## Number of tests

171 of the 176 unique DEG genes have a one-to-one human ortholog (16,343 of
20,074 babelgene mouse genes do). 6 sets reach 5 genes, and none of them
contains its target gene:

| Cell type | Perturbation | DEGs (up / down) | 1-1 orthologs |
|---|---|---:|---:|
| 052 Pvalb Gaba | Setd1a | 59 (5 / 54) | 58 |
| 052 Pvalb Gaba | Camta1 | 52 (4 / 48) | 48 |
| 007 L2-3 IT CTX Glut | Grin2a | 27 (22 / 5) | 27 |
| 052 Pvalb Gaba | Qrich1 | 12 (2 / 10) | 12 |
| 005 L4-5 IT CTX Glut | Camta1 | 7 (1 / 6) | 6 |
| 005 L4-5 IT CTX Glut | Qrich1 | 6 (1 / 5) | 6 |

This gives 77 signed tests (6 sets × 13 rankings, minus 1 Vasc test with
fewer than 5 genes). `001 L5-6 IT Glut`, `022 L5 ET CTX Glut`,
`046 CTX-CGE GABA` and `053 Sst Gaba` have no testable set, so their
heatmaps are entirely grey. They are still drawn, so it is clear that they
were checked.

## Reading the results

Pooled signed NES < 0: the perturbation's DEGs fall among genes that are
lower in SCZ (or that go down with higher PRS). NES > 0: they fall among
genes that are higher in SCZ. Because up and down DEGs are pooled, a
significant NES says where the DEGs sit in our ranking. It does not say
whether the knockout pushes them in the same direction as SCZ. Step 04 shows
that per gene.

## Scripts

Run from the repository root, in order, or with `bash run_all.sh` from this
folder (about 20 s in total). Outputs go to `processed-data/21_perturb_seq_enrichment/shi_et_al/`
and `plots/21_perturb_seq_enrichment/shi_et_al/`. Logs go to `logs/`.

| Step | Script | Output |
|---|---|---|
| 00 | `00-prep_shi_gene_sets.R`: read media-6/media-8 (`skip = 1`), apply the perturbation and cell-type filters, map orthologs, build the pooled sets | `shi_degs_filtered.csv` (all filtered rows plus human Ensembl ID and ortholog status), `shi_ortholog_1to1.csv`, `shi_gene_sets.rds`, `shi_gene_set_size.csv` (`n_deg`, `n_up`, `n_down`, `n_1to1`, `includes_target`, `target_only`) |
| 01 | `01-prep_our_rankings.R`: collect our 13 t-statistic rankings (copy of `../deans_et_al/01-prep_our_rankings.R`) | `our_rankings.rds` |
| 02 | `02-fgsea_shi_sets_vs_our_rankings.R`: limit each ranking to the ortholog universe, then fgsea for all sets × 13 rankings, signed and undirected | `fgsea_shi_sets_vs_our_rankings.{csv,rds}` with `version`, `celltype`, `pert`, `n_set`, `n_in_ranking`, `size`, `min_size`, `tested`, `retried`, `NES`, `pval`, `padj_ranking`, `padj_family`, `leading_edge_symbol` (`leadingEdge` in the rds) |
| 03 | `03-plot_fgsea_shi_sets_vs_our_rankings.R`: **one heatmap per cell type** (signed version) | `heatmap_NES_<celltype>.pdf` (7 files), plus all 7 in one file, `heatmap_NES_by_celltype.pdf` |
| 04 | `04-plot_gene_level_t.R`: for each tested set, every DEG's t in our 13 rankings, with their logFC as a row annotation and the set's NES on top | `gene_level_t_tested_sets.pdf` (one page per set), `gene_level_t_tested_sets.csv` |

`utils_heatmap_bars.R` (labels, colours, bar annotations; adapted from
`../lee_et_al/utils_heatmap_bars.R`) is sourced by 03 and 04 and is not run
on its own.

### Heatmap layout (step 03)

- One page per cell type. Rows are the perturbations with at least one DEG in
  that cell type. Columns are our 13 rankings, split by family
  (Layer-adjusted, Layer-restricted, SPG, PRS), with the same labels and
  order as the Lee figures.
- Fill is NES on a diverging scale fixed across all 7 cell types, so pages
  can be compared. Untested cells are grey. Asterisks mark `padj_family`
  (\* < 0.05, \*\* < 0.01, \*\*\* < 0.001).
- Rows are sorted by number of DEGs. Left: stacked bar of DEGs with and
  without a one-to-one ortholog. Right: number of DEGs (up / down).
- Column bars: our ranked genes with and without a one-to-one mouse
  ortholog (the universe).
- The legend and the footer of every page state the cutoff: "fgsea, signed
  (our t), minSize = 5, maxSize = 1000; grey = not tested (< 5 genes after
  ortholog/ranking matching)". minSize is read from the results file, so it
  stays correct if it is changed in 02.

## Results

First pass, 2026-12-03. Signed test, `padj_family < 0.05`: 4 of 77 tests.
Undirected test: 0 of 77.

| Cell type | Perturbation | Our ranking | NES | padj_family | Leading edge (knockout direction) |
|---|---|---|---:|---:|---|
| 005 L4-5 IT CTX Glut | Qrich1 | SpD03-L6 | 2.04 | 0.002 | ZBTB16, SLC25A23, SCN2B, TLE2 (3 down, 1 up) |
| 005 L4-5 IT CTX Glut | Qrich1 | Layer-adjusted | 1.71 | 0.030 | ZBTB16, SLC25A23, SCN2B (2 down, 1 up) |
| 007 L2-3 IT CTX Glut | Grin2a | Layer-adjusted | −1.73 | 0.030 | NPTX2, CCKBR, SCG2, BDNF, CADM4, RGS2, PENK, RIMBP2, SLC6A17, PTPRD, OSBPL1A (9 up, 2 down) |
| 052 Pvalb Gaba | Setd1a | SpD04-WM | −1.65 | 0.048 | IKBKG, C4orf33, ZNF2, ALG12, VIPAS39, ATP1A3, COQ2, DPP8, ADAT1, RMND1, UFL1, ITFG1, NDUFS2 (13 down) |

- **Grin2a in L2-3 IT** is the clearest result: NES −1.6 to −1.7 with
  nominal p < 0.05 in 6 of 13 rankings (layer-adjusted, NeuN, L3/4, L6, L5,
  WM). Its leading edge is mostly activity-regulated genes (NPTX2, BDNF,
  SCG2, PENK, RGS2) that the knockout **increases** and that are lower in
  SCZ, so the knockout moves them **opposite** to SCZ. Only 2 of the 11
  leading-edge genes change in the same direction as in SCZ.
- **Qrich1 in L4-5 IT** has positive NES in all 13 rankings, but it
  rests on 6 genes and a 3–4 gene leading edge. Its leading-edge genes mostly
  go down with the knockout but are higher in SCZ (opposite direction).
- **Setd1a in Pvalb** is significant only for WM; all 13 leading-edge genes
  go down with the knockout and are lower in SCZ (same direction). WM is
  not a Pvalb-rich compartment, so treat this with caution.
- **Camta1** (Pvalb, L4-5 IT) and **Qrich1 in Pvalb** are not significant
  in any ranking.
- No test reaches `padj_family < 0.05` for PRS or the SPG rankings.
- With sets of 5–59 genes and pooled directions, power is low. The results
  are a weak check, not evidence of shared programs. Step 04 shows each gene.

## Open questions

- Whether to add more neuronal cell types (e.g., `054 CNU-MGE GABA`, `008
  L2-3 IT ENT PPP RSP Glut`) to get more testable sets.
