# Perturb-seq enrichment: Deans et al.

Tests whether the gene expression changes caused by pushing SCZ risk genes
(eGenes) in the risk direction in human iPSC-derived glutamatergic neurons
match our SCZ-DEG results from postmortem DLPFC.

> Status: implemented, steps 00–05 (2026-12-02). See [Scripts](#scripts) and
> [Results](#results).

## Source study

Deans et al. *Functional implications of polygenic risk for schizophrenia in
human neurons.* Nat Commun (PMID 41519853).
[doi:10.1038/s41467-025-67959-z](https://doi.org/10.1038/s41467-025-67959-z)
([PMC12877124](https://pmc.ncbi.nlm.nih.gov/articles/PMC12877124/))

- **Cells:** hiPSC-derived induced glutamatergic neurons (iGLUTs), >95%
  glutamatergic. Human, so no ortholog mapping is needed.
- **Perturbation direction:** each eGene is moved in the direction predicted to
  confer SCZ risk: CRISPRa (dCas9-VPR) for eGenes predicted up, shRNA (RNAi)
  for eGenes predicted down. Unlike Lee et al. (knockouts), a perturbation
  signature here is a *risk-direction* signature.
- **Pooled single-cell screens (ECCITE-seq), target gRNA vs scramble:**
  - **SCZ1**, day-7 iGLUTs: CALN1, FES, NAGA, PLCL1, UBE2Q2L, ZNF804A.
  - **SCZ2**, day-21 iGLUTs: CLCN3, SF3B1, TMEM219, ZNF823.
  - Wilcoxon rank-sum test (presto) on the SCTransform-corrected data.
- **Arrayed bulk RNA-seq**, day-21 iGLUTs, 2 donors, 72 h perturbation,
  limma-voom moderated t, target vs matched scramble:
  - CRISPRa: CALN1, CLCN3, CUL9, DOC2A, INO80E, PLCL1, SF3B1, SNAP91, TMEM219,
    ZNF823, and TSNARE1 (positive control from Schrode et al.)
  - RNAi: FURIN, GATAD2A, PCCB, SNCA, THOC7

  The combined perturbations (functional groups, random sets) and non-additive
  contrasts are out of scope here.
- **Use of our data in their paper:** none.

## Input data

`processed-data/perturb-seq-degs/3_deans/`. Only Supplementary Data 1 and 2 are
needed; 3–5 (enrichment/networks, drugs, gRNA sequences) are not downloaded.

### `Deans_SupData1.xlsx`: arrayed screen (141 sheets)

Sheet 1 is a key. Sheets 2–44 are DEG tables for every arrayed comparison;
45–141 are GSEA, non-additive categories and ORA (not used).

- **Used:** the 16 single-perturbation sheets, named `<n> <GENE> CRISPRa DEGs`
  or `<n> <GENE> RNAi DEGs`.
- **Not used:** `Additive`, `Joint` and `Synergy` sheets for the Synaptic,
  Regulatory, Multifunction, Schrode and Random sets.
- **Columns** (limma `topTable`): `ensembl`, `Gene_name`, `description`,
  `logFC`, `CI.L`, `CI.R`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `B`.
- **Full tables:** every sheet has all 25,960 tested genes, no duplicated
  Ensembl IDs, no missing t.
- **The 16 targeted eGenes are absent** from every table (searched by symbol
  and Ensembl ID), so the arrayed screen cannot be checked for on-target
  effects. It also means the target genes are already out of the arrayed sets.
- `Gene_name` has 25 Excel date-mangled symbols (e.g. `44986`); match on
  `ensembl` instead (Ensembl GRCh37.70 IDs).

DEGs at `adj.P.Val < 0.05` (up / down):

| Perturbation | Up | Down | | Perturbation | Up | Down |
|---|---:|---:|---|---|---:|---:|
| CALN1 | 35 | 0 | | SF3B1 | 35 | 9 |
| CLCN3 | 2,999 | 1,809 | | SNAP91 | 3,164 | 2,729 |
| CUL9 | 20 | 0 | | SNCA (RNAi) | 75 | 96 |
| DOC2A | 1,157 | 1,236 | | THOC7 (RNAi) | 3,622 | 1,980 |
| FURIN (RNAi) | 10 | 37 | | TMEM219 | 0 | 0 |
| GATAD2A (RNAi) | 4,432 | 3,586 | | TSNARE1 | 1,772 | 1,166 |
| INO80E | 12 | 0 | | ZNF823 | 7 | 4 |
| PCCB (RNAi) | 0 | 1 | | PLCL1 | 671 | 836 |

### `Deans_SupData2.xlsx`: pooled screens (13 sheets)

- `README`: sheet descriptions.
- `META_DEGs`: METAL meta-analysis across the 10 pooled perturbations
  (convergent genes). **Not used** (out of scope).
- `AllvsAll_PrestoPW`: each gRNA group vs all other cells. **Not used**; we use
  target vs scramble.
- **Used:** 10 sheets `<GENE>-gRNAvsScramble_PrestoPW`.
  - **Columns:** `feature` (gene symbol), `group`, `avgExpr`, `logFC`,
    `statistic`, `auc`, `pval`, `padj`, `pct_in`, `pct_out`.
  - **Two rows per gene**, one with `group = <GENE>-gRNA` and one with
    `group = Scramble-gRNA`. Keep the target-group rows; their `logFC` is
    target vs scramble. The ZNF823 sheet labels its target group
    `ZNF8043-gRNA` (typo in the source).
  - **Full tables:** 16,851 rows per group (16,849 unique symbols). 24 symbols
    are Excel date-mangled (e.g. `44986`, `45170`), two of them duplicated.
    Symbols only, no Ensembl IDs.

On-target check and DEGs at `padj < 0.05` (target-group rows):

| Screen | Perturbation | Target logFC (padj) | Up | Down |
|---|---|---|---:|---:|
| SCZ1 | CALN1 | 0.85 (0.39) | 0 | 0 |
| SCZ1 | FES | 1.77 (7e-7) | 1 | 0 |
| SCZ1 | NAGA | 1.40 (0.003) | 1 | 0 |
| SCZ1 | PLCL1 | 0.72 (0.14) | 24 | 2 |
| SCZ1 | UBE2Q2L | 0.43 (0.93) | 0 | 0 |
| SCZ1 | ZNF804A | 1.50 (0.002) | 1 | 0 |
| SCZ2 | CLCN3 | 1.32 (0.046) | 72 | 20 |
| SCZ2 | SF3B1 | 0.91 (6e-16) | 2,148 | 3,701 |
| SCZ2 | TMEM219 | 3.44 (5e-14) | 3,244 | 1,050 |
| SCZ2 | ZNF823 | 0.20 (0.25) | 4,358 | 1,425 |

Every target is up (logFC > 0), as expected for CRISPRa.

**Undetected-gene filter.** For each pooled perturbation, genes with
`avgExpr == 0` in both the target and scramble groups are removed from that
perturbation's universe and ranking. These genes are detected in 0% of cells
in both groups, have `logFC = 0` and `pval = 1`, and are never DEGs, so the
gene sets do not change. Removed: CALN1 751, FES 865, NAGA 603, PLCL1 1,080,
UBE2Q2L 1,142, ZNF804A 834, CLCN3 817, SF3B1 608, TMEM219 804, ZNF823 404
(of 16,849). Without the filter they would tie at a score of 0 in the step 04
rankings.

Genes with zero expression in only one group are kept, DEGs included (228 down
DEGs zero in the target group, 158 up DEGs zero in the scramble group; almost
all in SF3B1, TMEM219 and ZNF823). presto's `logFC` is the difference of the
two groups' mean log-normalised expression (checked: `logFC = avgExpr_target −
avgExpr_scramble` in every sheet), so it is defined even when one group is 0,
and the Wilcoxon p-value is still valid.

## Decisions

| Item | Decision |
|---|---|
| Sources | Three, kept separate: `SCZ1` (pooled, day 7), `SCZ2` (pooled, day 21), `arrayed` (bulk, day 21) |
| Perturbations | All provided: 6 + 4 pooled, 16 arrayed (including TSNARE1). Sets that are too small drop out at `minSize` |
| Their DEG definition | As published: `padj` / `adj.P.Val` < 0.05, split by the sign of `logFC` |
| Their rankings (step 04) | Arrayed: limma `t`. Pooled: `sign(logFC) × −log10(pval)` |
| Gene IDs | Arrayed: `ensembl` column directly. Pooled: symbol → Ensembl through the `gene`/`ensembl` columns of our DEG tables; drop date-mangled and unmatched symbols and report the counts |
| Universe | Arrayed: one universe, the 25,960 tested genes ∩ genes in our ranking. Pooled: one universe per perturbation, the 16,849 genes minus those undetected in both groups, ∩ genes in our ranking |
| Our gene sets | Same as Lee et al.: SCZ-DEG and PRS results only |
| Main test | fgsea |
| Our DEG cutoff (reverse analysis) | FDR < 0.10, and nominal p < 0.05 as a second run (as in Lee 10/11) |

## Step 00: prepare their gene sets and rankings

`00-prep_deans_gene_sets.R`

- Read the 16 arrayed sheets and 10 pooled target-vs-scramble sheets into one
  long table: `source`, `perturbation`, `method` (CRISPRa / RNAi), `gene_symbol`,
  `ensembl`, `logfc`, `stat` (t or signed −log10 p), `p`, `fdr`.
- Map IDs as above; one row per gene and perturbation.
- Pooled: join the target and scramble rows by gene, and drop genes with
  `avgExpr == 0` in both groups from that perturbation; record the number
  dropped in `deans_gene_set_size.csv`.
- **On-target check:** pooled targets up in their own perturbation (table
  above). Not possible in the arrayed screen.
- Gene sets: source × perturbation × {up, down, pooled}, 26 × 3 = 78 before the
  size filter.
- Rankings for step 04: one named vector per source × perturbation.
- Universes: one for the arrayed screen, one per pooled perturbation.
- Outputs (`processed-data/21_perturb_seq_enrichment/deans_et_al/`):
  `deans_deg_long.rds`, `deans_gene_sets.rds`, `deans_rankings.rds`,
  `deans_gene_set_size.csv`, `deans_id_mapping.csv`.

## Step 01: our rankings

`01-prep_our_rankings.R`

Same 13 t-statistic rankings as Lee et al. step 01 (domain-adjusted 1,
per-domain 7, SPG 4, PRS 1), named by human Ensembl ID. Rerun the Lee script
logic with this folder's output path so the folder is self-contained.
Output: `our_rankings.rds`.

## Steps 02/03: main analysis, their sets against our rankings

`02-fgsea_deans_sets_vs_our_rankings.R`, `03-plot_fgsea_deans_sets_vs_our_rankings.R`

- For each perturbation, restrict our 13 rankings to its universe (shared
  across the arrayed screen, specific to each pooled perturbation) and run
  fgsea with its up, down and pooled sets.
- Up and down sets: signed test (`scoreType = "std"`). Pooled sets: signed and
  undirected (|t|, `scoreType = "pos"`) versions, as in Lee 08.
- `minSize = 15`, `maxSize = 1000`. Rerun with `nPermSimple = 10000` when a
  p-value is NA (`retried` column). Several arrayed sets exceed 1,000 genes
  (e.g. GATAD2A, THOC7, SNAP91, CLCN3), as do SF3B1, TMEM219 and ZNF823 in
  SCZ2: raise `maxSize` to 5000 so they are tested, and flag them.
- BH within each ranking (`padj_ranking`) and across each family of rankings
  (`padj_family`, used in plots).
- **Reading the results:** perturbations push eGenes in the risk direction, so
  a **positive NES for an up set** (or negative NES for a down set) means the
  perturbation reproduces the SCZ or higher-PRS direction. This is the
  opposite reading to the Lee et al. down sets.
- Plots: one NES heatmap per family of our rankings. Rows are their gene sets
  grouped by source (SCZ1, SCZ2, arrayed), up and down side by side; columns
  are our rankings; asterisks for `padj_family`. Row and column bars show set
  sizes before and after universe matching (adapt Lee's
  `utils_heatmap_bars.R`: "matched to our genes / not" instead of
  "one-to-one ortholog / not").
- Outputs: `fgsea_deans_sets_vs_our_rankings.{csv,rds}`;
  `heatmap_NES_{domain_adjusted_PRS,per_domain,spg}.pdf`.

## Steps 04/05: reverse analysis, our DEG sets against their rankings

`04-fgsea_our_sets_vs_deans_rankings.R`, `05-plot_fgsea_our_sets_vs_deans_rankings.R`

Possible because both files hold all tested genes.

- Rankings: 26 (source × perturbation), restricted to genes matched to ours.
- Our up, down and pooled DEG sets at FDR < 0.10; second run at nominal
  p < 0.05 with `maxSize = 3000` (`Rscript <script> p05`), as in Lee 10/11.
- Same multiple-testing and retry rules as step 02.
- Plot: rows are our DEG sets, columns are source × perturbation.
- Outputs: `fgsea_our_sets_vs_deans_rankings{,_nomp05}.{csv,rds}`,
  `our_deg_sets{,_nomp05}.csv`;
  `heatmap_NES_our_sets_vs_deans_rankings{,_nomp05}.pdf`.

## Caveats to keep in mind

- **Uneven pooled DEG counts.** In SCZ2, SF3B1, TMEM219 and ZNF823 have
  thousands of DEGs while CLCN3 has 92, and ZNF823 itself is not
  significantly up. Wilcoxon tests on single cells, against few scramble
  cells, can give inflated DEG counts. Read SCZ2 results with this in mind and
  compare against the arrayed screen for the shared eGenes (CLCN3, SF3B1,
  TMEM219, ZNF823, CALN1, PLCL1).
- **Arrayed down sets are only partly matched.** Only 40% of arrayed down
  DEGs are in our rankings; the rest are lowly expressed pseudogenes, small
  RNAs and lncRNAs from the total RNA-seq libraries and GRCh37.70 annotation
  (see [Results](#results), Gene matching). Arrayed down-set results describe
  the expressed part of each set only. Up sets are 91% matched.
- **Few pooled DEGs in SCZ1.** Most SCZ1 sets fall below `minSize`; the reverse
  analysis (step 04) is the main way to use SCZ1.
- **Maturity.** Day-7 and day-21 iGLUTs look most like fetal or early cortical
  neurons; our tissue is adult DLPFC.
- **Expected match.** Signal is most plausible in NeuN, Neuropil and the
  excitatory-rich layers (L2/3–L6); less so in WM, WMtz and Vasc.
- **Possible circularity.** eGenes were chosen with postmortem DLPFC
  eQTL/imputation models. The targets are already absent from the arrayed
  tables; also drop them from the pooled sets and from our rankings, as a
  sensitivity check.

## Layout

Code: `code/analysis/21_perturb_seq_enrichment/deans_et_al/`.
Outputs: `processed-data/21_perturb_seq_enrichment/deans_et_al/` and
`plots/21_perturb_seq_enrichment/deans_et_al/`.
Input: `processed-data/perturb-seq-degs/3_deans/`.
Each script logs to `logs/`; `run_all.sh` will run 00–05 in order.

## Scripts

Run from this folder with `bash run_all.sh`, or each script in order with
`Rscript`. Logs go to `logs/`. Step 02 takes about 40 minutes (large gene sets
with very small p-values); the others take under 10 minutes.

| Step | Script | Output (`processed-data/...` or `plots/...`) |
|---|---|---|
| 00 | `00-prep_deans_gene_sets.R`: parse both files, filter undetected pooled genes, map IDs, build sets, universes and rankings | `deans_deg_long.rds`, `deans_gene_sets.rds`, `deans_gene_set_size.csv`, `deans_id_mapping.csv`, `deans_pooled_on_target.csv` |
| 01 | `01-prep_our_rankings.R`: our 13 rankings (copy of Lee 01) | `our_rankings.rds` |
| 02 | `02-fgsea_deans_sets_vs_our_rankings.R`: main analysis | `fgsea_deans_sets_vs_our_rankings.{csv,rds}` |
| 03 | `03-plot_fgsea_deans_sets_vs_our_rankings.R` | `heatmap_NES_{domain_adjusted_PRS,per_domain,spg}.pdf` |
| 04 | `04-fgsea_our_sets_vs_deans_rankings.R [fdr10\|p05]`: reverse analysis | `fgsea_our_sets_vs_deans_rankings{,_nomp05}.{csv,rds}`, `our_deg_sets{,_nomp05}.csv`, `our_deg_set_size{,_nomp05}.csv` |
| 05 | `05-plot_fgsea_our_sets_vs_deans_rankings.R [fdr10\|p05]` | `heatmap_NES_our_sets_vs_deans_rankings{,_nomp05}.pdf` |

`utils_heatmap_bars.R` is sourced by 03 and 05. Bars split genes into those
shared between their data and ours and those not shared.

Result columns follow Lee et al.: `version` (`signed` or `undirected`; the
undirected test is run on pooled up + down sets only), `dir` (`up`, `down`,
`all` = up + down), `padj_ranking` (BH within one ranking, step 02 only),
`padj_family` (BH within a family × version; used in plots), `tested`
(passed the size filter), `retried` (rerun with `nPermSimple = 10000`).
Heatmaps show the signed test only. White cells passed the size filter but
still have no p-value after the retry.

## Results

First pass, 2026-12-02. Significance is `padj_family < 0.05`.

**Testable sets.** In step 02, 16 of 26 perturbations have at least one set
inside the size range (15–5,000 genes after universe matching). SCZ1 has
almost no DEGs; only its PLCL1 up set (21 genes) is tested. Arrayed CUL9,
INO80E, PCCB, TMEM219 and ZNF823 have too few DEGs. Three pooled up + down
sets exceed 5,000 genes and are not tested: SCZ2 SF3B1, SCZ2 ZNF823 and
arrayed GATAD2A. 9 signed tests still have no p-value after the retry.

**Gene matching.** The pooled screens match our data well: about 80% of
their 16,849 tested genes (13,400–13,700 per perturbation) are in our
rankings, because they used the same 10x GRCh38
reference and were already limited to expressed genes. The arrayed screen
matches much less: 15,256 of its 25,960 tested genes (59%). Our reference is
the 10x GRCh38 reference in the raw SPE
(`processed-data/rds/01_build_spe/raw_spe_wo_SPG_N63.rds`, 36,601 genes:
protein-coding, lncRNA and immune-receptor genes only).

| Arrayed genes | Genes | Median AveExpr (log2 CPM, theirs) |
|---|---:|---:|
| In our rankings | 15,256 | 4.6 |
| In our raw data, removed by our expression filter | 6,029 | −2.0 |
| Ensembl ID not in our reference | 4,675 | −2.6 |

- **Removed by our expression filter (6,029):** 3,706 lncRNAs, 2,310
  protein-coding and 13 immune-receptor genes. They are lowly expressed in
  their data too (78% have AveExpr ≤ 0).
- **Not in our reference (4,675):** the arrayed screen used the full Ensembl
  GRCh37.70 annotation on total RNA-seq. By `description` and symbol: 1,938
  pseudogenes, 576 small RNAs (snoRNA, miRNA, snRNA), 1,781 clone-based or
  lncRNA-style names (e.g. `RP11-…`), 70 without a description and 310 other
  named genes. Only 82 have a symbol that exists in our reference, i.e. the
  ID changed between GRCh37 and GRCh38. These are not recovered by symbol.

The loss falls mostly on the down DEGs (summed over the 16 arrayed
perturbations):

| Arrayed DEGs | In our rankings | Removed by our expression filter | Not in our reference |
|---|---:|---:|---:|
| Up (18,011) | 91% | 7% | 2% |
| Down (13,489) | 40% | 25% | 36% |

So the arrayed down sets are mostly lowly expressed pseudogenes, small RNAs
and lncRNAs that Visium does not measure. The tests stay valid, because every
test is restricted to genes present in both datasets, but each arrayed down
set is represented only by its expressed 40%.

**Main analysis (their sets against our rankings), signed test:**

| Sets | Family | Tests | Significant | NES > 0 | NES < 0 |
|---|---|---:|---:|---:|---:|
| Down | Layer-adjusted | 12 | 6 | 2 | 4 |
| Down | Layer-restricted | 84 | 30 | 11 | 19 |
| Down | SPG | 47 | 14 | 2 | 12 |
| Down | PRS | 12 | 4 | 0 | 4 |
| Up | Layer-adjusted | 14 | 10 | 3 | 7 |
| Up | Layer-restricted | 98 | 38 | 9 | 29 |
| Up | SPG | 55 | 17 | 0 | 17 |
| Up | PRS | 14 | 12 | 8 | 4 |

Concordance means NES > 0 for up sets and NES < 0 for down sets.

- **Pooled SCZ2: down sets concordant, up sets not.** CLCN3, SF3B1,
  TMEM219 and ZNF823 down sets have negative NES (−1.1 to −2.5) for
  layer-adjusted SCZ, L2/3–L6, NeuN and Neuropil, and (except SF3B1) PRS and
  PNN. Their up sets are *also* negative (SF3B1, TMEM219, ZNF823). Both
  directions sit at the SCZ-down end of our ranking, so the overlap is mostly
  not direction-specific. WMtz and WM reverse sign, as in Lee et al.
- **Arrayed: mostly discordant with SCZ.** Up sets of GATAD2A and THOC7
  (both RNAi), DOC2A and PLCL1 have negative NES across layer-adjusted SCZ,
  L2/3–L6, NeuN and Neuropil. Down sets of GATAD2A and THOC7 have positive
  NES. So the risk-direction perturbation raises genes that are lower in SCZ,
  and lowers genes that are higher. The exceptions are SNAP91, CLCN3 and
  TSNARE1 up sets, which are positive (concordant) for layer-adjusted SCZ,
  L6 and WM.
- **Arrayed vs PRS: mostly concordant.** Up sets of CALN1, CLCN3, DOC2A,
  PLCL1, SNAP91, SNCA and TSNARE1 have positive NES for PRS (1.2–1.7).
  GATAD2A and THOC7 are the exceptions (negative).
- **Undirected test.** Every significant result is positive: 6/11
  layer-adjusted, 11/77 layer-restricted, 14/53 SPG, 3/11 PRS. Their DEGs are
  enriched among our most changed genes in either direction.

**Reverse analysis (our sets against their rankings), signed test.** At
FDR < 0.10, 10 of our up/down sets are testable (layer-adjusted, WMtz, WM,
NeuN, Neuropil, Vasc, PRS); significant tests are mostly in the arrayed screen
(down 18/80, up 9/96, up + down 21/112, nearly all positive). At nominal
p < 0.05 every ranking has testable sets:

| Their source | Our sets | Tests | Significant | NES > 0 | NES < 0 |
|---|---|---:|---:|---:|---:|
| SCZ1 | Down | 78 | 23 | 23 | 0 |
| SCZ1 | Up | 78 | 4 | 0 | 4 |
| SCZ2 | Down | 52 | 5 | 0 | 5 |
| SCZ2 | Up | 52 | 13 | 9 | 4 |
| Arrayed | Down | 208 | 78 | 76 | 2 |
| Arrayed | Up | 208 | 57 | 54 | 3 |

Here concordance means NES > 0 for our up sets (the perturbation raises our
SCZ-up genes) and NES < 0 for our down sets.

- **Arrayed.** Our SCZ-down sets have positive NES (discordant) for
  layer-adjusted SCZ, L1–L5, NeuN, Neuropil and PRS, most strongly with
  GATAD2A, THOC7, PCCB, PLCL1, CALN1 and ZNF823 (NES up to 2.1). Our SCZ-up
  and PRS-up sets are also positive (concordant), especially for NeuN, PRS
  and WMtz/WM. So the arrayed perturbations tend to raise genes changed in
  SCZ in both directions, matching the main analysis.
- **SCZ1.** Our SCZ-down sets have positive NES with CALN1, FES, NAGA and
  UBE2Q2L (discordant): genes lower in SCZ go up after these CRISPRa
  perturbations.
- **SCZ2.** Mixed: SF3B1 is negative for our up sets (discordant), while
  TMEM219 and ZNF823 are positive (concordant).
- 11 tests at nominal p < 0.05 have no p-value after the retry; none at
  FDR < 0.10.

**Reading these results.** Their DEGs clearly overlap genes changed in SCZ
and with PRS (undirected test, and both directions of the signed test). But
the sign does not consistently follow the "risk-direction perturbation
reproduces SCZ" prediction. In the arrayed screen it is mostly the opposite
for SCZ and mostly concordant for PRS. Possible reasons are in the caveats
above (immature neurons, pooled screen DEG inflation), and the shared signal
may reflect general neuronal-activity or stress genes rather than eGene-
specific effects.
