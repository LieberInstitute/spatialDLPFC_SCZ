# Plot fgsea results (reverse): our DEG sets against Deans et al. rankings ----
# Signed test only (the undirected results stay in the csv/rds from 04-).
# Rows are our DEG sets (up, down, up + down) that passed the size filter in
# at least one test, grouped by family; columns are their perturbations
# grouped by source. Asterisks mark padj_family < 0.05; crossed-out cells were
# not tested.
# A positive NES for our up set means our SCZ-up genes sit among the genes the
# risk-direction perturbation increases (concordance).
# Row bars: our DEG set sizes; column bars: their tested genes; both split by
# whether the gene is shared (see utils_heatmap_bars.R).
#
# Usage: Rscript 05-plot_fgsea_our_sets_vs_deans_rankings.R [fdr10|p05]

# Load library ----
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(ComplexHeatmap)
  library(circlize)
  library(sessioninfo)
})
source(here("code/analysis/21_perturb_seq_enrichment/deans_et_al/utils_heatmap_bars.R"))


# Config ----
fdr_cut <- 0.05
min_size <- 15 # fgsea size filter used in 04-

cutoff <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(cutoff)) cutoff <- "fdr10"
cutoff_cfg <- list(
  fdr10 = list(label = "FDR < 0.10", suffix = "", max_size = 1000),
  p05 = list(label = "nominal p < 0.05", suffix = "_nomp05", max_size = 3000)
)[[cutoff]]
stopifnot(!is.null(cutoff_cfg))
sfx <- cutoff_cfg$suffix

fld_in <- here("processed-data/21_perturb_seq_enrichment/deans_et_al")
fld_plot <- here("plots/21_perturb_seq_enrichment/deans_et_al")
dir.create(fld_plot, showWarnings = FALSE, recursive = TRUE)

family_label <- c(
  domain_adjusted = "Layer-adjusted",
  per_domain = "Layer-restricted",
  spg = "SPG",
  prs = "PRS"
)
dir_order <- c("up", "down", "all")
dir_label <- c(up = "up", down = "down", all = "up + down")

nes_col <- colorRamp2(c(-3, 0, 3), c("#2a78d6", "#f0efec", "#e34948"))


# Load data ----
res_df <- readRDS(file.path(fld_in, paste0("fgsea_our_sets_vs_deans_rankings", sfx, ".rds"))) |>
  filter(version == "signed") |>
  mutate(sig = !is.na(padj_family) & padj_family < fdr_cut)
ranking_meta <- readRDS(file.path(fld_in, "our_rankings.rds"))$meta
pert_meta <- readRDS(file.path(fld_in, "deans_gene_sets.rds"))$pert_meta
bd <- load_bar_data(fld_in)
our_degs <- read_csv(
  file.path(fld_in, paste0("our_deg_sets", sfx, ".csv")),
  show_col_types = FALSE
)

row_df <- res_df |>
  filter(tested) |>
  distinct(family, ranking, dir, set_id, n_set) |>
  mutate(
    ranking = factor(ranking, levels = ranking_meta$ranking),
    dir = factor(dir, levels = dir_order)
  ) |>
  arrange(ranking, dir) |>
  mutate(
    row_label = sprintf(
      "%s %s (n = %d)",
      display_label(as.character(ranking)), dir_label[as.character(dir)], n_set
    )
  )

col_df <- pert_meta |>
  mutate(col_label = pert_label(source, pert, method))


# Matrices ----
to_mat <- function(value_col, fill) {
  res_df |>
    filter(set_id %in% row_df$set_id) |>
    select(set_id, pert_id, value = all_of(value_col)) |>
    complete(set_id = row_df$set_id, pert_id = col_df$pert_id, fill = list(value = fill)) |>
    pivot_wider(names_from = pert_id, values_from = value) |>
    column_to_rownames("set_id") |>
    as.matrix() |>
    (\(m) m[row_df$set_id, col_df$pert_id, drop = FALSE])()
}

nes <- to_mat("NES", NA_real_)
tested <- to_mat("tested", FALSE)
sig <- to_mat("sig", FALSE)


# Heatmap ----
ht <- Heatmap(
  nes,
  name = "NES",
  col = nes_col,
  na_col = "white",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = factor(family_label[row_df$family], levels = family_label),
  row_labels = row_df$row_label,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 7),
  row_title_gp = gpar(fontsize = 9),
  row_title_rot = 0,
  row_gap = unit(2, "mm"),
  column_split = factor(source_label[col_df$source], levels = source_label),
  column_labels = col_df$col_label,
  column_names_gp = gpar(fontsize = 7, fontface = "italic"),
  column_title_gp = gpar(fontsize = 9),
  column_gap = unit(2, "mm"),
  rect_gp = gpar(col = "#fcfcfb", lwd = 1),
  left_annotation = bar_anno(
    our_set_counts(bd, our_degs, as.character(row_df$ranking), as.character(row_df$dir)),
    "row", "Our DEGs", size = unit(2.6, "cm")
  ),
  top_annotation = bar_anno(
    deans_tested_counts(bd, col_df$pert_id),
    "column", "Tested genes", size = unit(1.2, "cm")
  ),
  heatmap_legend_param = list(title = "NES", at = c(-3, -1.5, 0, 1.5, 3)),
  cell_fun = sig_cell_fun(tested, sig)
)

pdf(
  file.path(fld_plot, paste0("heatmap_NES_our_sets_vs_deans_rankings", sfx, ".pdf")),
  width = 13, height = 3 + 0.17 * nrow(row_df)
)
draw(
  ht,
  column_title = paste0(
    "Our SCZ-DEG sets (", cutoff_cfg$label, ") against Deans et al. perturbation rankings"
  ),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  padding = unit(c(14, 2, 2, 2), "mm"),
  annotation_legend_list = list(sig_legend(fdr_cut, min_size, cutoff_cfg$max_size), bar_legend())
)
add_caption(c(
  paste0(
    "Our DEGs: ", cutoff_cfg$label,
    ", direction by sign of t (rows; up + down = pooled)"
  ),
  deans_rank_label,
  paste0(
    "Signed fgsea; minSize ", min_size, ", maxSize ", cutoff_cfg$max_size,
    "; * BH-adjusted p (within family) < ", fdr_cut
  )
))
dev.off()


# Session info ----
sessioninfo::session_info()
