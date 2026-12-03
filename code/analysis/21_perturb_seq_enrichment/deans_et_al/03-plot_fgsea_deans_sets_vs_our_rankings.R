# Plot fgsea results: Deans et al. perturbation gene sets against our rankings ----
# NES heatmaps per family of our rankings (signed test). Rows are their
# perturbations grouped by source (pooled SCZ1, pooled SCZ2, arrayed);
# columns are our rankings; three panels: down, up and pooled (up + down)
# DEG sets. Asterisks mark padj_family < 0.05; crossed-out cells were not
# tested (set outside minSize/maxSize after universe matching).
# Perturbations push eGenes in the SCZ-risk direction: red (positive NES) in
# the up panel and blue in the down panel mean concordance with SCZ / PRS.
# Bars: row bars are their DEG set sizes, column bars are our ranked genes,
# each split by whether the gene is shared (see utils_heatmap_bars.R).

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
min_size <- 15 # fgsea size filter used in 02-
max_size <- 5000

fld_in <- here("processed-data/21_perturb_seq_enrichment/deans_et_al")
fld_plot <- here("plots/21_perturb_seq_enrichment/deans_et_al")
dir.create(fld_plot, showWarnings = FALSE, recursive = TRUE)

nes_col <- colorRamp2(c(-3, 0, 3), c("#2a78d6", "#f0efec", "#e34948"))
dir_title <- c(down = "Down DEGs", up = "Up DEGs", all = "Up + down DEGs")


# Load data ----
res_df <- readRDS(file.path(fld_in, "fgsea_deans_sets_vs_our_rankings.rds")) |>
  filter(version == "signed") |>
  mutate(sig = !is.na(padj_family) & padj_family < fdr_cut)
ranking_meta <- readRDS(file.path(fld_in, "our_rankings.rds"))$meta
pert_meta <- readRDS(file.path(fld_in, "deans_gene_sets.rds"))$pert_meta
bd <- load_bar_data(fld_in)

row_df <- pert_meta |>
  mutate(row_label = pert_label(source, pert, method))


# Helper ----
build_mat <- function(direction, rankings, value_col, fill) {
  res_df |>
    filter(dir == direction, ranking %in% rankings) |>
    select(pert_id, ranking, value = all_of(value_col)) |>
    complete(pert_id = row_df$pert_id, ranking = rankings, fill = list(value = fill)) |>
    pivot_wider(names_from = ranking, values_from = value) |>
    column_to_rownames("pert_id") |>
    as.matrix() |>
    (\(m) m[row_df$pert_id, rankings, drop = FALSE])()
}

make_ht <- function(direction, rankings, show_legend) {
  nes <- build_mat(direction, rankings, "NES", NA_real_)
  tested <- build_mat(direction, rankings, "tested", FALSE)
  sig <- build_mat(direction, rankings, "sig", FALSE)

  Heatmap(
    nes,
    name = paste0("NES_", direction),
    col = nes_col,
    na_col = "white",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = factor(source_label[row_df$source], levels = source_label),
    row_labels = row_df$row_label,
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 7, fontface = "italic"),
    row_title_rot = 0,
    row_title_gp = gpar(fontsize = 8),
    row_gap = unit(1.5, "mm"),
    column_title = dir_title[[direction]],
    column_title_gp = gpar(fontsize = 9),
    column_labels = display_label(rankings),
    column_names_gp = gpar(fontsize = 7),
    column_names_rot = 90,
    rect_gp = gpar(col = "#fcfcfb", lwd = 1),
    left_annotation = bar_anno(
      deans_set_counts(bd, row_df$pert_id, direction),
      "row", dir_title[[direction]]
    ),
    top_annotation = bar_anno(
      our_ranking_counts(bd, rankings),
      "column", "Ranked genes", size = unit(1.2, "cm")
    ),
    show_heatmap_legend = show_legend,
    heatmap_legend_param = list(title = "NES", at = c(-3, -1.5, 0, 1.5, 3)),
    cell_fun = sig_cell_fun(tested, sig)
  )
}

plot_family <- function(rankings, title, file, width) {
  ht <- make_ht("down", rankings, TRUE) +
    make_ht("up", rankings, FALSE) +
    make_ht("all", rankings, FALSE)

  pdf(file.path(fld_plot, file), width = width, height = 7.8)
  draw(
    ht,
    column_title = title,
    column_title_gp = gpar(fontsize = 11, fontface = "bold"),
    ht_gap = unit(14, "mm"),
    padding = unit(c(12, 2, 2, 2), "mm"),
    annotation_legend_list = list(sig_legend(fdr_cut, min_size, max_size), bar_legend())
  )
  add_caption(c(
    deans_deg_label,
    paste0(
      "Signed fgsea against our moderated t; minSize ", min_size, ", maxSize ", max_size, "; ",
      "* BH-adjusted p (within family) < ", fdr_cut
    )
  ))
  dev.off()
}


# Family heatmaps ----
plot_family(
  rankings = c("Domain-adjusted", "PRS"),
  title = "Deans et al. DEG sets: layer-adjusted SCZ and PRS rankings",
  file = "heatmap_NES_domain_adjusted_PRS.pdf",
  width = 10
)

plot_family(
  rankings = ranking_meta$ranking[ranking_meta$family == "per_domain"],
  title = "Deans et al. DEG sets: layer-restricted SCZ rankings",
  file = "heatmap_NES_per_domain.pdf",
  width = 15
)

plot_family(
  rankings = ranking_meta$ranking[ranking_meta$family == "spg"],
  title = "Deans et al. DEG sets: SPG-specific SCZ rankings",
  file = "heatmap_NES_spg.pdf",
  width = 12
)


# Session info ----
sessioninfo::session_info()
