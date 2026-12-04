# Gene-level view of the tested Shi et al. DEG sets ----
# For every set tested in 02- (at least minSize genes in some ranking), show
# each DEG's t-statistic in our 13 rankings, next to its log fold change in
# Shi et al. Because 02- pools up and down DEGs, this shows whether the
# knockout moves each gene in the same direction as SCZ (or PRS).
# One page per set. Genes without a one-to-one human ortholog, or not in a
# ranking, are blank.

# Load library ----
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(ComplexHeatmap)
  library(circlize)
  library(sessioninfo)
})
source(here("code/analysis/21_perturb_seq_enrichment/shi_et_al/utils_heatmap_bars.R"))


# Config ----
fld_in <- here("processed-data/21_perturb_seq_enrichment/shi_et_al")
fld_plot <- here("plots/21_perturb_seq_enrichment/shi_et_al")

t_col <- colorRamp2(c(-5, 0, 5), c("#2a78d6", "#f0efec", "#e34948"))
lfc_col <- colorRamp2(c(-3, 0, 3), c("#2a78d6", "#f0efec", "#e34948"))


# Load data ----
res_df <- readRDS(file.path(fld_in, "fgsea_shi_sets_vs_our_rankings.rds")) |>
  filter(version == "signed")
min_size <- unique(res_df$min_size)

ours <- readRDS(file.path(fld_in, "our_rankings.rds"))
ranking_meta <- ours$meta |>
  mutate(family = factor(family, levels = names(family_label))) |>
  arrange(family)
rankings <- ranking_meta$ranking

deg <- read_csv(file.path(fld_in, "shi_degs_filtered.csv"), show_col_types = FALSE)

tested_sets <- res_df |>
  filter(tested) |>
  distinct(celltype, pert) |>
  arrange(celltype, pert)
message("Tested sets: ", nrow(tested_sets))


# Gene-level table ----
gene_t <- deg |>
  semi_join(tested_sets, by = c("celltype", "pert")) |>
  select(celltype, pert, mouse_gene, human_ensembl, human_symbol, dir, logfc, padj) |>
  expand_grid(ranking = rankings) |>
  mutate(t = pmap_dbl(
    list(ranking, human_ensembl),
    \(r, g) if (is.na(g)) NA_real_ else unname(ours$rankings[[r]][g])
  ))

write_csv(gene_t, file.path(fld_in, "gene_level_t_tested_sets.csv"))

# Share of genes whose Shi logFC sign agrees with our t sign, per set x ranking
gene_t |>
  filter(!is.na(t)) |>
  group_by(celltype, pert, ranking) |>
  summarise(n = n(), same_sign = mean(sign(logfc) == sign(t)), .groups = "drop") |>
  pivot_wider(id_cols = c(celltype, pert), names_from = ranking, values_from = same_sign) |>
  print(width = Inf)


# Plot ----
plot_set <- function(ct, p) {
  g <- deg |>
    filter(celltype == ct, pert == p) |>
    arrange(desc(logfc)) |>
    mutate(label = coalesce(human_symbol, paste0(mouse_gene, " (mouse)")))

  mat <- map(rankings, \(r) {
    if_else(is.na(g$human_ensembl), NA_real_, unname(ours$rankings[[r]][g$human_ensembl]))
  }) |>
    set_names(rankings) |>
    as_tibble() |>
    as.matrix()
  rownames(mat) <- g$label

  nes <- res_df |>
    filter(celltype == ct, pert == p) |>
    select(ranking, NES, padj_family, tested)
  nes <- nes[match(rankings, nes$ranking), ]
  nes_lab <- if_else(
    nes$tested,
    paste0(sprintf("%.2f", nes$NES), sig_stars(nes$padj_family)),
    ""
  )

  ht <- Heatmap(
    mat,
    name = "Our t",
    col = t_col,
    na_col = "white",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_split = ranking_meta$family,
    column_title = family_label[levels(ranking_meta$family)],
    column_title_gp = gpar(fontsize = 8),
    column_gap = unit(1.5, "mm"),
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 6.5),
    column_labels = display_label(rankings),
    column_names_gp = gpar(fontsize = 7),
    column_names_rot = 90,
    rect_gp = gpar(col = "#fcfcfb", lwd = 0.5),
    width = unit(0.42 * length(rankings), "cm"),
    height = unit(0.3 * nrow(g), "cm"),
    top_annotation = HeatmapAnnotation(
      NES = anno_text(nes_lab, rot = 90, gp = gpar(fontsize = 6.5), just = "left",
                      location = unit(0, "npc")),
      annotation_name_gp = gpar(fontsize = 7),
      annotation_name_side = "left"
    ),
    right_annotation = rowAnnotation(
      `Shi logFC` = g$logfc,
      col = list(`Shi logFC` = lfc_col),
      annotation_name_gp = gpar(fontsize = 7),
      simple_anno_size = unit(3, "mm"),
      annotation_legend_param = list(`Shi logFC` = list(at = c(-3, 0, 3)))
    ),
    heatmap_legend_param = list(at = c(-5, -2.5, 0, 2.5, 5))
  )

  draw(
    ht,
    column_title = paste0(ct, ": ", p, " knockout (", nrow(g), " DEGs)"),
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    padding = unit(c(14, 4, 4, 4), "mm")
  )
  grid.text(
    paste0(
      "Rows: Shi et al. DEGs (media-6, padj < 0.1), sorted by their logFC. ",
      "Fill: our moderated t (blank = no 1-1 ortholog or not ranked).\n",
      "Top: pooled fgsea NES for this set (signed; minSize = ", min_size,
      "; blank = not tested); stars = padj_family (* < 0.05, ** < 0.01, *** < 0.001)."
    ),
    x = unit(4, "mm"), y = unit(3, "mm"),
    just = c("left", "bottom"),
    gp = gpar(fontsize = 6.5, col = "#55544e")
  )
}

n_max <- deg |> semi_join(tested_sets, by = c("celltype", "pert")) |>
  count(celltype, pert) |> pull(n) |> max()

pdf(
  file.path(fld_plot, "gene_level_t_tested_sets.pdf"),
  width = 8, height = 3.8 + 0.12 * n_max
)
pwalk(tested_sets, \(celltype, pert) plot_set(celltype, pert))
dev.off()


# Session info ----
sessioninfo::session_info()
