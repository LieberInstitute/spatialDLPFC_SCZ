# Plot fgsea results: Shi et al. pooled DEG sets vs our rankings ----
# Signed test only (the undirected results stay in the csv/rds from 02-).
# One heatmap per cell type. Rows are the SCZ244 perturbations with at least
# one DEG in that cell type, columns are our 13 rankings split by family.
# Fill is NES on a scale shared by all cell types. Grey cells were not tested
# (fewer than minSize genes after ortholog and ranking matching). Stars mark
# padj_family. Row bars: pooled DEG set sizes split by one-to-one ortholog
# status; column bars: our ranked genes split the same way.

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
dir.create(fld_plot, showWarnings = FALSE, recursive = TRUE)

celltype_order <- c(
  "001 L5-6 IT Glut",
  "005 L4-5 IT CTX Glut",
  "007 L2-3 IT CTX Glut",
  "022 L5 ET CTX Glut",
  "046 CTX-CGE GABA",
  "052 Pvalb Gaba",
  "053 Sst Gaba"
)

nes_col <- colorRamp2(c(-3, 0, 3), c("#2a78d6", "#f0efec", "#e34948"))
untested_col <- "#d9d8d2"


# Load data ----
res_df <- readRDS(file.path(fld_in, "fgsea_shi_sets_vs_our_rankings.rds")) |>
  filter(version == "signed") |>
  mutate(sig = sig_stars(padj_family))
min_size <- unique(res_df$min_size)
max_size <- unique(res_df$max_size)
stopifnot(length(min_size) == 1, length(max_size) == 1)

ours <- readRDS(file.path(fld_in, "our_rankings.rds"))
ranking_meta <- ours$meta |>
  mutate(family = factor(family, levels = names(family_label))) |>
  arrange(family)
rankings <- ranking_meta$ranking

deg <- read_csv(file.path(fld_in, "shi_degs_filtered.csv"), show_col_types = FALSE)
set_size <- read_csv(file.path(fld_in, "shi_gene_set_size.csv"), show_col_types = FALSE)
ortho_ens <- read_csv(
  file.path(fld_in, "shi_ortholog_1to1.csv"),
  show_col_types = FALSE
)$human_ensembl

stopifnot(setequal(set_size$celltype, celltype_order))

caption <- paste0(
  "Shi et al. (2026) asc-denovo-scz244 perturbations; pooled up + down DEGs ",
  "(media-6, padj < 0.1).\nfgsea, signed (our t), minSize = ", min_size,
  ", maxSize = ", max_size,
  "; grey = not tested (< ", min_size,
  " genes after ortholog/ranking matching).\nStars: BH padj within each ",
  "family of our rankings (* < 0.05, ** < 0.01, *** < 0.001). ",
  "Right of heatmap: number of DEGs (up / down)."
)


# Helper ----
make_heatmap <- function(ct) {
  rows <- set_size |>
    filter(celltype == ct) |>
    arrange(desc(n_deg), pert)
  row_ids <- paste(ct, rows$pert, "all", sep = "|")

  to_mat <- function(value_col, fill) {
    res_df |>
      filter(celltype == ct) |>
      select(set_id, ranking, value = all_of(value_col)) |>
      complete(set_id = row_ids, ranking = rankings, fill = list(value = fill)) |>
      filter(set_id %in% row_ids) |>
      pivot_wider(names_from = ranking, values_from = value) |>
      column_to_rownames("set_id") |>
      as.matrix() |>
      (\(m) m[row_ids, rankings, drop = FALSE])()
  }
  nes <- to_mat("NES", NA_real_)
  tested <- to_mat("tested", FALSE)
  sig <- to_mat("sig", "")
  # Sets that lost all genes in ortholog mapping are absent from res_df
  tested[is.na(tested)] <- FALSE
  sig[is.na(sig)] <- ""

  n_tested <- sum(tested)
  message(ct, ": ", nrow(rows), " perturbations, ", n_tested, " tests")

  Heatmap(
    nes,
    name = "NES",
    col = nes_col,
    na_col = untested_col,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    column_split = ranking_meta$family,
    column_title = family_label[levels(ranking_meta$family)],
    column_title_gp = gpar(fontsize = 8),
    column_gap = unit(1.5, "mm"),
    row_labels = rows$pert,
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 8, fontface = "italic"),
    column_labels = display_label(rankings),
    column_names_gp = gpar(fontsize = 7),
    column_names_rot = 90,
    rect_gp = gpar(col = "#fcfcfb", lwd = 1),
    width = unit(0.42 * length(rankings), "cm"),
    height = unit(0.42 * nrow(rows), "cm"),
    left_annotation = rowAnnotation(
      `DEGs` = bar_anno(
        shi_set_counts(deg, rows$celltype, rows$pert),
        "row", size = unit(1.6, "cm")
      ),
      annotation_name_gp = gpar(fontsize = 7),
      annotation_name_side = "bottom",
      annotation_name_rot = 0
    ),
    right_annotation = rowAnnotation(
      `DEGs (up / down)` = anno_text(
        paste0(rows$n_deg, " (", rows$n_up, " / ", rows$n_down, ")"),
        gp = gpar(fontsize = 7)
      ),
      annotation_name_gp = gpar(fontsize = 7),
      annotation_name_side = "top",
      annotation_name_rot = 0
    ),
    top_annotation = bar_anno(
      our_ranking_counts(ours$rankings, rankings, ortho_ens),
      "column", "Ranked genes", size = unit(1.1, "cm")
    ),
    heatmap_legend_param = list(title = "NES", at = c(-3, -1.5, 0, 1.5, 3)),
    cell_fun = function(j, i, x, y, w, h, fill) {
      if (tested[i, j] && sig[i, j] != "") {
        grid.text(sig[i, j], x, y, vjust = 0.75, gp = gpar(fontsize = 8))
      }
    }
  )
}

draw_one <- function(ct) {
  ht <- make_heatmap(ct)
  draw(
    ht,
    column_title = ct,
    column_title_gp = gpar(fontsize = 11, fontface = "bold"),
    annotation_legend_list = list(
      Legend(
        labels = paste0("Not tested (< ", min_size, " genes; minSize = ", min_size, ")"),
        title = "",
        legend_gp = gpar(fill = untested_col)
      ),
      bar_legend()
    ),
    padding = unit(c(18, 4, 4, 4), "mm")
  )
  grid.text(
    caption,
    x = unit(4, "mm"), y = unit(3, "mm"),
    just = c("left", "bottom"),
    gp = gpar(fontsize = 6.5, col = "#55544e")
  )
}

file_stub <- function(ct) str_replace_all(ct, "[^A-Za-z0-9]+", "_")

n_rows <- set_size |> count(celltype) |> deframe()
page_height <- function(n) 4.2 + 0.17 * n
page_width <- 8.5


# Per-cell-type files ----
for (ct in celltype_order) {
  pdf(
    file.path(fld_plot, paste0("heatmap_NES_", file_stub(ct), ".pdf")),
    width = page_width, height = page_height(n_rows[[ct]])
  )
  draw_one(ct)
  dev.off()
}


# All cell types, one page each ----
pdf(
  file.path(fld_plot, "heatmap_NES_by_celltype.pdf"),
  width = page_width, height = page_height(max(n_rows))
)
walk(celltype_order, draw_one)
dev.off()


# Session info ----
sessioninfo::session_info()
