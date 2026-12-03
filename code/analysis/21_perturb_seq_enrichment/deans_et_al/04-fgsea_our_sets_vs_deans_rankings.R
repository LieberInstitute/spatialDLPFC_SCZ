# fgsea (reverse): our DEG sets against Deans et al. perturbation rankings ----
# Their genes are ranked per perturbation (source|pert):
# - arrayed: limma t
# - pooled: sign(logFC) * -log10(pval)
# Our up, down and pooled (up + down, "all") DEG sets are tested against them:
# - up / down / all: signed test (scoreType = "std")
# - all: also undirected, ranked by |score| (scoreType = "pos")
# Universe: genes in both their perturbation's ranking and our ranking.
# padj_family: BH within one family x version.
#
# Usage: Rscript 04-fgsea_our_sets_vs_deans_rankings.R [fdr10|p05]
# - fdr10 (default): our DEGs at FDR < 0.10, maxSize 1000
# - p05: our DEGs at nominal p < 0.05, maxSize 3000, outputs suffixed "_nomp05"

# Load library ----
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(fgsea)
  library(BiocParallel)
  library(sessioninfo)
})


# Config ----
cutoff <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(cutoff)) cutoff <- "fdr10"
cutoff_cfg <- list(
  fdr10 = list(col = "fdr", cut = 0.10, max_size = 1000, suffix = ""),
  p05 = list(col = "p", cut = 0.05, max_size = 3000, suffix = "_nomp05")
)[[cutoff]]
stopifnot(!is.null(cutoff_cfg))
message("Our DEG cutoff: ", cutoff_cfg$col, " < ", cutoff_cfg$cut)

min_size <- 15
max_size <- cutoff_cfg$max_size
n_perm_retry <- 10000
seed <- 20261202

fld_out <- here("processed-data/21_perturb_seq_enrichment/deans_et_al")

tests <- tribble(
  ~version, ~score_type, ~dirs,
  "signed", "std", c("up", "down", "all"),
  "undirected", "pos", "all"
)


# Load data ----
deans <- readRDS(file.path(fld_out, "deans_gene_sets.rds"))
deans_rankings <- deans$rankings
pert_meta <- deans$pert_meta

ours <- readRDS(file.path(fld_out, "our_rankings.rds"))
our_rankings <- ours$rankings
ranking_meta <- ours$meta


# Our DEG sets ----
# Need p and FDR for each ranking, so reload the sources (as lee_et_al/10-)
domain_adjusted_df <- read_csv(
  here("processed-data/rds/10_dx_deg_adjust_spd", "dx-deg_PRECAST07.csv"),
  show_col_types = FALSE
) |>
  transmute(ranking = "Domain-adjusted", ensembl, t = t_stat_scz, p = p_value_scz, fdr = fdr_scz)

per_domain_df <- read_csv(
  here("processed-data/rds/11_dx_deg_interaction", "layer_restricted_degs_all_spds.csv"),
  show_col_types = FALSE
) |>
  transmute(ranking = PRECAST_spd, ensembl = gene_id, t, p = P.Value, fdr = adj.P.Val)

spg_files <- c(
  NeuN = "dx_deg_spg_neun/neun-dx_DEG-GM.csv",
  Neuropil = "dx_deg_spg_neuropil/neuropil-dx_DEG-GM.csv",
  PNN = "dx_deg_spg_pnn/pnn-dx_DEG-GM.csv",
  Vasc = "dx_deg_spg_vasc/vasc-dx_DEG-allSpD.csv"
)
spg_df <- imap(spg_files, ~ read_csv(
  here("processed-data/20_dx_deg_spg", .x),
  show_col_types = FALSE
) |>
  transmute(ranking = .y, ensembl, t = t_stat_scz, p = p_value_scz, fdr = fdr_scz)) |>
  list_rbind()

prs_df <- read_csv(
  here("processed-data/rds/14_prs_deg", "norm_PRS_DEG_test_res_PRECAST07_donor_spd.csv"),
  show_col_types = FALSE
) |>
  transmute(ranking = "PRS", ensembl = gene_id, t, p = P.Value, fdr = adj.P.Val)

our_df <- bind_rows(domain_adjusted_df, per_domain_df, spg_df, prs_df) |>
  filter(!is.na(fdr), !is.na(t))
stopifnot(setequal(unique(our_df$ranking), ranking_meta$ranking))

our_deg_df <- our_df |>
  filter(.data[[cutoff_cfg$col]] < cutoff_cfg$cut) |>
  mutate(dir = if_else(t > 0, "up", "down"))

our_sets <- c(
  split(our_deg_df$ensembl, paste(our_deg_df$ranking, our_deg_df$dir, sep = "|")),
  split(our_deg_df$ensembl, paste(our_deg_df$ranking, "all", sep = "|"))
)
our_set_ranking <- sub("\\|(up|down|all)$", "", names(our_sets))
our_set_dir <- str_extract(names(our_sets), "[^|]+$")

our_set_size <- our_deg_df |>
  count(ranking, dir) |>
  pivot_wider(names_from = dir, values_from = n, values_fill = 0) |>
  right_join(tibble(ranking = ranking_meta$ranking), by = "ranking") |>
  mutate(across(any_of(c("up", "down")), \(x) replace_na(x, 0L)))
print(our_set_size, n = Inf)


# Run fgsea ----
run_one <- function(our_ranking, pert_id, version) {
  tst <- tests[tests$version == version, ]
  stats <- deans_rankings[[pert_id]]
  stats <- stats[names(stats) %in% names(our_rankings[[our_ranking]])]
  if (version == "undirected") stats <- abs(stats)

  pathways <- our_sets[our_set_ranking == our_ranking & our_set_dir %in% tst$dirs[[1]]]
  if (length(pathways) == 0) {
    return(NULL)
  }

  size_df <- tibble(
    set_id = names(pathways),
    n_set = lengths(pathways),
    n_in_ranking = map_int(pathways, ~ sum(.x %in% names(stats))),
    n_universe = length(stats)
  )

  res <- fgsea(
    pathways = pathways, stats = stats,
    minSize = min_size, maxSize = max_size, eps = 0,
    scoreType = tst$score_type, BPPARAM = SerialParam()
  )
  res <- as_tibble(res) |> mutate(retried = FALSE)

  failed <- res$pathway[is.na(res$pval)]
  if (length(failed) > 0) {
    res_retry <- fgsea(
      pathways = pathways[failed], stats = stats,
      minSize = min_size, maxSize = max_size, eps = 0,
      scoreType = tst$score_type, nPermSimple = n_perm_retry,
      BPPARAM = SerialParam()
    )
    res <- bind_rows(
      res |> filter(!pathway %in% failed),
      as_tibble(res_retry) |> mutate(retried = TRUE)
    )
  }

  size_df |>
    left_join(res |> rename(set_id = pathway), by = "set_id") |>
    mutate(version = version, pert_id = pert_id, .before = 1)
}

grid <- expand_grid(
  version = tests$version,
  our_ranking = ranking_meta$ranking,
  pert_id = pert_meta$pert_id
)

set.seed(seed)
t0 <- Sys.time()
res_raw <- pmap(
  list(grid$our_ranking, grid$pert_id, grid$version),
  run_one,
  .progress = TRUE
) |>
  list_rbind()
message("fgsea elapsed: ", format(Sys.time() - t0))


# Tidy and adjust ----
bh_tested <- function(p, tested) {
  if_else(tested, p.adjust(if_else(tested, p, NA_real_), method = "BH"), NA_real_)
}

res_df <- res_raw |>
  separate_wider_delim(set_id, delim = "|", names = c("ranking", "dir"), cols_remove = FALSE) |>
  separate_wider_delim(pert_id, delim = "|", names = c("source", "pert"), cols_remove = FALSE) |>
  left_join(ranking_meta |> select(ranking, family), by = "ranking") |>
  mutate(tested = !is.na(size)) |>
  group_by(version, family) |>
  mutate(padj_family = bh_tested(pval, tested)) |>
  ungroup() |>
  mutate(
    leading_edge_ensembl = map_chr(
      leadingEdge,
      ~ if (is.null(.x)) NA_character_ else paste(.x, collapse = ";")
    )
  ) |>
  select(
    version, family, ranking, dir, set_id, pert_id, source, pert,
    n_set, n_universe, n_in_ranking, size,
    ES, NES, pval, log2err, padj_family,
    tested, retried, leadingEdge, leading_edge_ensembl
  )


# Save ----
sfx <- cutoff_cfg$suffix
write_csv(our_set_size, file.path(fld_out, paste0("our_deg_set_size", sfx, ".csv")))
write_csv(
  our_deg_df |> select(ranking, dir, ensembl, t, p, fdr),
  file.path(fld_out, paste0("our_deg_sets", sfx, ".csv"))
)
saveRDS(res_df, file.path(fld_out, paste0("fgsea_our_sets_vs_deans_rankings", sfx, ".rds")))
write_csv(
  res_df |> select(-leadingEdge),
  file.path(fld_out, paste0("fgsea_our_sets_vs_deans_rankings", sfx, ".csv"))
)


# Summary ----
res_df |>
  group_by(version, dir, family, ranking) |>
  summarise(
    n_set = first(n_set),
    n_tests = sum(tested),
    n_pval_na = sum(tested & is.na(pval)),
    n_fdr05 = sum(padj_family < 0.05, na.rm = TRUE),
    n_fdr05_neg = sum(padj_family < 0.05 & NES < 0, na.rm = TRUE),
    n_fdr05_pos = sum(padj_family < 0.05 & NES > 0, na.rm = TRUE),
    .groups = "drop"
  ) |>
  print(n = Inf)


# Session info ----
sessioninfo::session_info()
