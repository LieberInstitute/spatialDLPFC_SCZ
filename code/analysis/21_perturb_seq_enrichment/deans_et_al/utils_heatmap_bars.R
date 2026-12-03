# Helpers: stacked bar annotations of gene-set sizes for the NES heatmaps ----
# Adapted from lee_et_al/utils_heatmap_bars.R. No ortholog mapping here, so
# each bar is split by whether a gene is shared between their data and ours:
# - Their genes (DEG sets, tested genes): in at least one of our rankings or
#   not (pooled symbols without an Ensembl match count as not shared).
# - Our genes (rankings, DEG sets): tested in at least one of their
#   perturbations or not.
# Sourced by the plotting scripts (03, 05). Expects tidyverse and
# ComplexHeatmap to be loaded.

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

bar_cols <- c(matched = "#5f5e57", unmatched = "#d6d5cc")
bar_labels <- c(matched = "Shared with other data", unmatched = "Not shared")

# Their DEG definition and ranking statistic (must match 00-prep_deans_gene_sets.R)
deans_deg_label <- paste(
  "Deans et al. DEGs: FDR < 0.05, direction by sign of logFC",
  "(arrayed: limma-voom adj.P.Val; pooled: presto Wilcoxon padj, target gRNA vs scramble)"
)
deans_rank_label <- paste(
  "Deans et al. rankings: arrayed limma t; pooled sign(logFC) x -log10(p)",
  "(pooled: genes undetected in both groups removed)"
)

# Caption lines at the bottom of the page (call after draw(); leave bottom
# padding in draw() for it)
add_caption <- function(lines, fontsize = 8) {
  n <- length(lines)
  for (i in seq_len(n)) {
    grid.text(
      lines[i],
      x = unit(4, "mm"), y = unit(2 + 3.5 * (n - i), "mm"),
      just = c("left", "bottom"),
      gp = gpar(fontsize = fontsize, col = "#3d3c36")
    )
  }
}

# Perturbation labels: arrayed perturbations carry their method, e.g.
# "CALN1 (CRISPRa)", "SNCA (RNAi)"; pooled ones (all CRISPRa) the gene only
pert_label <- function(source, pert, method) {
  if_else(source == "arrayed", paste0(pert, " (", method, ")"), pert)
}

source_order <- c("SCZ1", "SCZ2", "arrayed")
source_label <- c(SCZ1 = "Pooled SCZ1 (D7)", SCZ2 = "Pooled SCZ2 (D21)", arrayed = "Arrayed (D21)")


# Data ----
load_bar_data <- function(fld_in) {
  our_rankings <- readRDS(file.path(fld_in, "our_rankings.rds"))$rankings
  our_ens <- unique(unlist(map(our_rankings, names)))
  deg_long <- readRDS(file.path(fld_in, "deans_deg_long.rds"))
  size <- read_csv(file.path(fld_in, "deans_gene_set_size.csv"), show_col_types = FALSE)

  list(
    deg_long = deg_long |> mutate(matched = ensembl %in% our_ens),
    size = size,
    our_rankings = our_rankings,
    their_ens = unique(deg_long$ensembl)
  )
}


# Count matrices (rows = sets, columns = matched, unmatched) ----
to_count_mat <- function(matched, unmatched, ids) {
  matrix(
    c(matched, unmatched),
    ncol = 2,
    dimnames = list(ids, names(bar_cols))
  )
}

# Their DEG sets. dir = "all" pools up and down. Pooled DEGs dropped for a
# missing Ensembl match are not in deg_long, so only matched IDs count here.
deans_set_counts <- function(bd, pert_id, dir) {
  counts <- map2(pert_id, dir, \(p, d) {
    # .env: deg_long has its own `p` (p-value) column
    g <- bd$deg_long |>
      filter(pert_id == .env$p, is_deg, .env$d == "all" | dir == .env$d)
    c(sum(g$matched), sum(!g$matched))
  })
  to_count_mat(map_dbl(counts, 1), map_dbl(counts, 2), paste(pert_id, dir, sep = "|"))
}

# Their tested genes per perturbation (the rankings used in the reverse
# analysis): shared with ours vs not (incl. unmatched pooled symbols)
deans_tested_counts <- function(bd, pert_id) {
  s <- bd$size[match(pert_id, bd$size$pert_id), ]
  stopifnot(!anyNA(s$n_universe))
  n_tested_kept <- s$n_tested - replace_na(s$n_undetected, 0L)
  to_count_mat(s$n_universe_in_ours, n_tested_kept - s$n_universe_in_ours, pert_id)
}

# Our rankings: all ranked genes
our_ranking_counts <- function(bd, rankings) {
  matched <- map_int(rankings, ~ sum(names(bd$our_rankings[[.x]]) %in% bd$their_ens))
  total <- map_int(rankings, ~ length(bd$our_rankings[[.x]]))
  to_count_mat(matched, total - matched, rankings)
}

# Our DEG sets (data frame with ranking, dir, ensembl). dir = "all" pools.
our_set_counts <- function(bd, our_degs, ranking, dir) {
  counts <- map2(ranking, dir, \(r, d) {
    g <- our_degs |> filter(ranking == .env$r, .env$d == "all" | dir == .env$d)
    m <- g$ensembl %in% bd$their_ens
    c(sum(m), sum(!m))
  })
  to_count_mat(map_dbl(counts, 1), map_dbl(counts, 2), paste(ranking, dir, sep = "|"))
}


# Annotations ----
bar_anno <- function(mat, which = c("row", "column"), title, size = unit(1.8, "cm")) {
  which <- match.arg(which)
  if (which == "row") {
    rowAnnotation(
      n = anno_barplot(
        mat,
        which = "row",
        gp = gpar(fill = bar_cols, col = NA),
        bar_width = 0.8,
        border = FALSE,
        axis_param = list(gp = gpar(fontsize = 6), direction = "reverse"),
        width = size
      ),
      annotation_label = title,
      annotation_name_gp = gpar(fontsize = 7),
      annotation_name_rot = 0,
      annotation_name_side = "bottom",
      annotation_name_offset = unit(6, "mm")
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
  Legend(labels = bar_labels, title = "Genes", legend_gp = gpar(fill = bar_cols))
}

sig_legend <- function(fdr_cut, min_size, max_size) {
  Legend(
    labels = c(
      paste0("padj_family < ", fdr_cut, " (*)"),
      sprintf(
        "Not tested: set has < %d or > %s genes\nafter universe matching",
        min_size, format(max_size, big.mark = ",")
      )
    ),
    title = "",
    type = "points",
    pch = c("*", "/"),
    legend_gp = gpar(col = c("black", "#c3c2b7"))
  )
}

# Cell function: cross out untested cells, star significant ones
sig_cell_fun <- function(tested, sig) {
  function(j, i, x, y, w, h, fill) {
    if (!tested[i, j]) {
      grid.lines(
        x = unit.c(x - w / 2, x + w / 2),
        y = unit.c(y - h / 2, y + h / 2),
        gp = gpar(col = "#c3c2b7", lwd = 0.5)
      )
    } else if (sig[i, j]) {
      grid.text("*", x, y, vjust = 0.75, gp = gpar(fontsize = 8))
    }
  }
}
