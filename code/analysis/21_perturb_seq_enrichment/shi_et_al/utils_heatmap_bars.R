# Helpers: shared labels, colours and bar annotations for the Shi heatmaps ----
# Adapted from lee_et_al/utils_heatmap_bars.R. Bars are split into genes
# with a one-to-one ortholog (shi_ortholog_1to1.csv) and genes without one.
# - Their DEG sets (mouse): one-to-one human ortholog or not.
# - Our rankings (human): one-to-one mouse ortholog or not (the universe).
# Sourced by 03- and 04-. Expects tidyverse and ComplexHeatmap to be loaded.

# Display names for our rankings in the figures. Data files keep the
# original names ("Domain-adjusted", family ids domain_adjusted/per_domain).
display_label <- function(x) {
  str_replace_all(x, c(
    "Domain-adjusted" = "Layer-adjusted",
    "domain-adjusted" = "layer-adjusted",
    "Per-domain" = "Layer-restricted",
    "per-domain" = "layer-restricted"
  ))
}

family_label <- c(
  domain_adjusted = "Layer-\nadjusted",
  per_domain = "Layer-restricted",
  spg = "SPG",
  prs = "PRS"
)

bar_cols <- c(matched = "#5f5e57", unmatched = "#d6d5cc")
bar_labels <- c(matched = "1-1 ortholog", unmatched = "No 1-1 ortholog")


# Count matrices (rows = sets, columns = matched, unmatched) ----
to_count_mat <- function(matched, unmatched, ids) {
  matrix(
    c(matched, unmatched),
    ncol = 2,
    dimnames = list(ids, names(bar_cols))
  )
}

# Their pooled DEG sets, from shi_degs_filtered.csv
shi_set_counts <- function(deg, celltype, pert) {
  ids <- paste(celltype, pert, sep = "|")
  counts <- deg |>
    group_by(id = paste(celltype, pert, sep = "|")) |>
    summarise(
      n_unmatched = sum(is.na(human_ensembl)),
      n_matched = sum(!is.na(human_ensembl)),
      .groups = "drop"
    )
  counts <- counts[match(ids, counts$id), ]
  to_count_mat(
    replace_na(counts$n_matched, 0L),
    replace_na(counts$n_unmatched, 0L),
    ids
  )
}

# Our rankings: ranked genes with a one-to-one mouse ortholog or not
our_ranking_counts <- function(our_rankings, rankings, ortho_ens) {
  matched <- map_int(rankings, ~ sum(names(our_rankings[[.x]]) %in% ortho_ens))
  total <- map_int(rankings, ~ length(our_rankings[[.x]]))
  to_count_mat(matched, total - matched, rankings)
}


# Annotations ----
bar_anno <- function(mat, which = c("row", "column"), title, size = unit(1.8, "cm")) {
  which <- match.arg(which)
  if (which == "row") {
    anno_barplot(
      mat,
      which = "row",
      gp = gpar(fill = bar_cols, col = NA),
      bar_width = 0.8,
      border = FALSE,
      axis_param = list(gp = gpar(fontsize = 6), direction = "reverse"),
      width = size
    )
  } else {
    HeatmapAnnotation(
      n = anno_barplot(
        mat,
        which = "column",
        gp = gpar(fill = bar_cols, col = NA),
        bar_width = 0.8,
        border = FALSE,
        axis_param = list(gp = gpar(fontsize = 6), side = "right"),
        height = size
      ),
      annotation_label = title,
      annotation_name_gp = gpar(fontsize = 7),
      annotation_name_side = "left"
    )
  }
}

bar_legend <- function() {
  Legend(
    labels = bar_labels,
    title = "Genes",
    legend_gp = gpar(fill = bar_cols)
  )
}

# Significance stars from padj_family
sig_stars <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ ""
  )
}
