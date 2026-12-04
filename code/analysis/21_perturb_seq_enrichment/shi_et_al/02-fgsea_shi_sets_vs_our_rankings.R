# fgsea: Shi et al. pooled (up + down) DEG sets against our rankings ----
# One set per cell type x perturbation ("<celltype>|<pert>|all"). Two tests,
# as in lee_et_al/08-fgsea_lee_pooled_sets_vs_our_rankings.R:
# - signed: ranked by our t (scoreType = "std").
# - undirected: ranked by |t| (scoreType = "pos").
# Universe: Shi et al. report only DEGs, so there is no tested-gene list.
# Each of our rankings is limited to genes with a one-to-one mouse ortholog
# (the same universe for every set).
# minSize = 5 (smaller than Lee's 15) because the Shi DEG sets are small.
#
# Multiple testing: padj_ranking (BH within one ranking x version) and
# padj_family (BH within one family x version).

# Load library ----
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(fgsea)
  library(BiocParallel)
  library(sessioninfo)
})


# Config ----
min_size <- 5
max_size <- 1000
n_perm_retry <- 10000
seed <- 20261203
versions <- c(signed = "std", undirected = "pos")

fld_out <- here("processed-data/21_perturb_seq_enrichment/shi_et_al")


# Load data ----
shi <- readRDS(file.path(fld_out, "shi_gene_sets.rds"))
gene_sets <- shi$gene_sets
universe <- shi$universe_mouse_1to1

ours <- readRDS(file.path(fld_out, "our_rankings.rds"))
our_rankings <- ours$rankings
ranking_meta <- ours$meta

ortho_121 <- read_csv(
  file.path(fld_out, "shi_ortholog_1to1.csv"),
  show_col_types = FALSE
)
ens2sym <- set_names(ortho_121$human_symbol, ortho_121$human_ensembl)

message("Gene sets: ", length(gene_sets),
        "; with >= ", min_size, " genes before ranking matching: ",
        sum(lengths(gene_sets) >= min_size))


# Run fgsea ----
run_one <- function(ranking_name, version) {
  score_type <- versions[[version]]
  stats <- our_rankings[[ranking_name]]
  stats <- stats[names(stats) %in% universe]
  if (version == "undirected") stats <- abs(stats)

  size_df <- tibble(
    set_id = names(gene_sets),
    n_set = lengths(gene_sets),
    n_in_ranking = map_int(gene_sets, ~ sum(.x %in% names(stats))),
    n_universe = length(stats)
  )

  res <- fgsea(
    pathways = gene_sets, stats = stats,
    minSize = min_size, maxSize = max_size, eps = 0,
    scoreType = score_type, BPPARAM = SerialParam()
  )
  res <- as_tibble(res) |> mutate(retried = FALSE)

  # Retry NA p-values with more permutations
  failed <- res$pathway[is.na(res$pval)]
  if (length(failed) > 0) {
    res_retry <- fgsea(
      pathways = gene_sets[failed], stats = stats,
      minSize = min_size, maxSize = max_size, eps = 0,
      scoreType = score_type, nPermSimple = n_perm_retry,
      BPPARAM = SerialParam()
    )
    res <- bind_rows(
      res |> filter(!pathway %in% failed),
      as_tibble(res_retry) |> mutate(retried = TRUE)
    )
  }

  size_df |>
    left_join(res |> rename(set_id = pathway), by = "set_id") |>
    mutate(version = version, ranking = ranking_name, .before = 1)
}

grid <- expand_grid(
  version = names(versions),
  ranking = names(our_rankings)
)

set.seed(seed)
res_raw <- map2(grid$ranking, grid$version, run_one) |>
  list_rbind()


# Tidy and adjust ----
bh_tested <- function(p, tested) {
  if_else(tested, p.adjust(if_else(tested, p, NA_real_), method = "BH"), NA_real_)
}

res_df <- res_raw |>
  separate_wider_delim(
    set_id,
    delim = "|",
    names = c("celltype", "pert", "dir"),
    cols_remove = FALSE
  ) |>
  left_join(ranking_meta |> select(ranking, family), by = "ranking") |>
  mutate(tested = !is.na(size), min_size = min_size, max_size = max_size) |>
  group_by(version, ranking) |>
  mutate(padj_ranking = bh_tested(pval, tested)) |>
  group_by(version, family) |>
  mutate(padj_family = bh_tested(pval, tested)) |>
  ungroup() |>
  mutate(
    leading_edge_symbol = map_chr(
      leadingEdge,
      ~ if (is.null(.x)) NA_character_ else paste(ens2sym[.x], collapse = ";")
    )
  ) |>
  select(
    version, family, ranking, set_id, celltype, pert, dir,
    n_set, n_universe, n_in_ranking, size, min_size, max_size,
    ES, NES, pval, log2err, padj_ranking, padj_family,
    tested, retried, leadingEdge, leading_edge_symbol
  )


# Save ----
saveRDS(res_df, file.path(fld_out, "fgsea_shi_sets_vs_our_rankings.rds"))
write_csv(
  res_df |> select(-leadingEdge),
  file.path(fld_out, "fgsea_shi_sets_vs_our_rankings.csv")
)


# Summary ----
res_df |>
  group_by(version, family) |>
  summarise(
    n_tests = sum(tested),
    n_skipped_small = sum(!tested & n_in_ranking < min_size),
    n_pval_na = sum(tested & is.na(pval)),
    n_fdr05 = sum(padj_family < 0.05, na.rm = TRUE),
    n_fdr05_neg = sum(padj_family < 0.05 & NES < 0, na.rm = TRUE),
    n_fdr05_pos = sum(padj_family < 0.05 & NES > 0, na.rm = TRUE),
    .groups = "drop"
  ) |>
  print()

res_df |>
  filter(tested) |>
  transmute(
    version, celltype, pert, ranking, size,
    NES = round(NES, 2), pval = signif(pval, 2),
    padj_family = signif(padj_family, 2)
  ) |>
  arrange(version, celltype, pert, ranking) |>
  print(n = Inf)


# Session info ----
sessioninfo::session_info()
