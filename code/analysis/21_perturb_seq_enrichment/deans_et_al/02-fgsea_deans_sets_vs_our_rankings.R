# fgsea: Deans et al. perturbation gene sets against our rankings ----
# For each of our rankings and each perturbation (source|pert), the ranking is
# restricted to that perturbation's universe (genes they tested; shared across
# the arrayed screen, specific to each pooled perturbation), then tested with
# - up and down DEG sets: signed test (our t, scoreType = "std")
# - pooled up + down sets ("all"): signed, and undirected (|t|,
#   scoreType = "pos")
#
# Perturbations push eGenes in the SCZ-risk direction, so a positive NES for
# an up set (negative for a down set) means concordance with SCZ / higher PRS.
#
# Multiple testing (within each version):
# - padj_ranking: BH across all gene sets within one ranking
# - padj_family: BH across all rankings x gene sets within one family

# Load library ----
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(fgsea)
  library(BiocParallel)
  library(sessioninfo)
})


# Config ----
min_size <- 15
max_size <- 5000
n_perm_retry <- 10000
seed <- 20261202

fld_out <- here("processed-data/21_perturb_seq_enrichment/deans_et_al")


# Load data ----
deans <- readRDS(file.path(fld_out, "deans_gene_sets.rds"))
universes <- deans$universes
pert_meta <- deans$pert_meta

ours <- readRDS(file.path(fld_out, "our_rankings.rds"))
our_rankings <- ours$rankings
ranking_meta <- ours$meta

ens2sym <- readRDS(file.path(fld_out, "deans_deg_long.rds")) |>
  distinct(ensembl, gene_symbol) |>
  distinct(ensembl, .keep_all = TRUE) |>
  (\(d) set_names(d$gene_symbol, d$ensembl))()


# Gene sets ----
# Up and down are disjoint, so the pooled set is their union
split_sets <- deans$gene_sets
pooled_sets <- split(split_sets, sub("\\|(up|down)$", "", names(split_sets))) |>
  map(\(x) unique(unlist(x, use.names = FALSE)))
names(pooled_sets) <- paste0(names(pooled_sets), "|all")
all_sets <- c(split_sets, pooled_sets)
set_pert <- sub("\\|(up|down|all)$", "", names(all_sets))
set_dir <- str_extract(names(all_sets), "[^|]+$")

# version x direction combinations to run
tests <- tribble(
  ~version, ~score_type, ~dirs,
  "signed", "std", c("up", "down", "all"),
  "undirected", "pos", "all"
)


# Run fgsea ----
run_fgsea <- function(pathways, stats, score_type) {
  res <- fgsea(
    pathways = pathways, stats = stats,
    minSize = min_size, maxSize = max_size, eps = 0,
    scoreType = score_type, BPPARAM = SerialParam()
  )
  res <- as_tibble(res) |> mutate(retried = FALSE)

  # Retry NA p-values (lopsided rankings) with more permutations
  failed <- res$pathway[is.na(res$pval)]
  if (length(failed) > 0) {
    res_retry <- fgsea(
      pathways = pathways[failed], stats = stats,
      minSize = min_size, maxSize = max_size, eps = 0,
      scoreType = score_type, nPermSimple = n_perm_retry,
      BPPARAM = SerialParam()
    )
    res <- bind_rows(
      res |> filter(!pathway %in% failed),
      as_tibble(res_retry) |> mutate(retried = TRUE)
    )
  }
  res
}

run_one <- function(ranking_name, pert_id, version) {
  tst <- tests[tests$version == version, ]
  stats <- our_rankings[[ranking_name]]
  stats <- stats[names(stats) %in% universes[[pert_id]]]
  if (version == "undirected") stats <- abs(stats)

  pathways <- all_sets[set_pert == pert_id & set_dir %in% tst$dirs[[1]]]
  if (length(pathways) == 0) {
    return(NULL)
  }

  size_df <- tibble(
    set_id = names(pathways),
    n_set = lengths(pathways),
    n_in_ranking = map_int(pathways, ~ sum(.x %in% names(stats))),
    n_universe = length(stats)
  )

  size_df |>
    left_join(
      run_fgsea(pathways, stats, tst$score_type) |> rename(set_id = pathway),
      by = "set_id"
    ) |>
    mutate(version = version, ranking = ranking_name, .before = 1)
}

grid <- expand_grid(
  version = tests$version,
  ranking = names(our_rankings),
  pert_id = pert_meta$pert_id
)

set.seed(seed)
t0 <- Sys.time()
res_raw <- pmap(
  list(grid$ranking, grid$pert_id, grid$version),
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
  separate_wider_delim(
    set_id,
    delim = "|",
    names = c("source", "pert", "dir"),
    cols_remove = FALSE
  ) |>
  mutate(pert_id = paste(source, pert, sep = "|")) |>
  left_join(ranking_meta |> select(ranking, family), by = "ranking") |>
  # tested: the set passed the size filter (its p-value may still be NA)
  mutate(tested = !is.na(size)) |>
  group_by(version, ranking) |>
  mutate(padj_ranking = bh_tested(pval, tested)) |>
  group_by(version, family) |>
  mutate(padj_family = bh_tested(pval, tested)) |>
  ungroup() |>
  mutate(
    leading_edge_symbol = map_chr(
      leadingEdge,
      ~ if (is.null(.x)) NA_character_ else paste(ens2sym[.x], collapse = ";")
    ),
    leading_edge_ensembl = map_chr(
      leadingEdge,
      ~ if (is.null(.x)) NA_character_ else paste(.x, collapse = ";")
    )
  ) |>
  select(
    version, family, ranking, set_id, pert_id, source, pert, dir,
    n_set, n_universe, n_in_ranking, size,
    ES, NES, pval, log2err, padj_ranking, padj_family,
    tested, retried, leadingEdge, leading_edge_symbol, leading_edge_ensembl
  )


# Save ----
saveRDS(res_df, file.path(fld_out, "fgsea_deans_sets_vs_our_rankings.rds"))
write_csv(
  res_df |> select(-leadingEdge),
  file.path(fld_out, "fgsea_deans_sets_vs_our_rankings.csv")
)


# Summary ----
res_df |>
  group_by(version, dir, family) |>
  summarise(
    n_tests = sum(tested),
    n_skipped_small = sum(!tested & n_in_ranking < min_size),
    n_skipped_large = sum(!tested & n_in_ranking > max_size),
    n_pval_na = sum(tested & is.na(pval)),
    n_fdr05 = sum(padj_family < 0.05, na.rm = TRUE),
    n_fdr05_neg = sum(padj_family < 0.05 & NES < 0, na.rm = TRUE),
    n_fdr05_pos = sum(padj_family < 0.05 & NES > 0, na.rm = TRUE),
    .groups = "drop"
  ) |>
  print(n = Inf)

# Tested sets per perturbation (signed)
res_df |>
  filter(version == "signed", tested) |>
  distinct(pert_id, dir) |>
  count(pert_id, name = "n_dirs_tested") |>
  print(n = Inf)


# Session info ----
sessioninfo::session_info()
