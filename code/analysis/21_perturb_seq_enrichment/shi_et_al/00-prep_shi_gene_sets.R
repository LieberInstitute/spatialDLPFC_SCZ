# Build the Shi et al. (2026) perturbation gene-set library ----
# - Perturbations: targets flagged TRUE in `asc-denovo-scz244` (media-8,
#   Table S8). media-8 has some perturbations on more than one row (one per
#   human ortholog); a perturbation is kept if any of its rows is TRUE.
# - Cell types: 7 cortical binned cell types (see `celltypes`).
# - DEGs: every row in media-6 (Data S6A, Wilcoxon, padj < 0.1 as published).
#   Up and down DEGs are pooled into one set per cell type x perturbation.
# - Orthologs: babelgene, strict one-to-one, mouse symbol -> human Ensembl.
#   Shi et al. only report DEGs (no tested-gene list), so the mapping is built
#   from all mouse genes in babelgene, not from a tested-gene universe.

# Load library ----
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(readxl)
  library(babelgene)
  library(sessioninfo)
})


# Config ----
fld_in <- here("processed-data/perturb-seq-degs/1_shi")
fld_out <- here("processed-data/21_perturb_seq_enrichment/shi_et_al")
dir.create(fld_out, showWarnings = FALSE, recursive = TRUE)

celltypes <- c(
  "001 L5-6 IT Glut",
  "005 L4-5 IT CTX Glut",
  "007 L2-3 IT CTX Glut",
  "022 L5 ET CTX Glut",
  "046 CTX-CGE GABA",
  "052 Pvalb Gaba",
  "053 Sst Gaba"
)


# Load data ----
## Perturbation annotations (Table S8) ----
# Row 1 is the table title
annot <- read_excel(file.path(fld_in, "media-8.xlsx"), skip = 1) |>
  mutate(Perturbations = str_trim(Perturbations))
stopifnot("asc-denovo-scz244" %in% colnames(annot))
print(table(annot$`asc-denovo-scz244`, useNA = "ifany"))

pert_scz <- annot |>
  group_by(pert = Perturbations) |>
  summarise(scz244 = any(`asc-denovo-scz244` == "TRUE"), .groups = "drop") |>
  filter(scz244) |>
  pull(pert)
message("Perturbations in media-8: ", n_distinct(annot$Perturbations),
        "; asc-denovo-scz244: ", length(pert_scz))

## DEGs (Data S6A) ----
deg_raw <- read_excel(
  file.path(fld_in, "media-6.xlsx"),
  sheet = "wilcoxon_de_results_padj_0.1",
  skip = 1
) |>
  mutate(across(c(deg_names, gene_target, group_name), str_trim))
stopifnot(
  all(deg_raw$control_label == "Non_target"),
  all(deg_raw$pvals_adj < 0.1),
  all(celltypes %in% deg_raw$group_name),
  all(sign(deg_raw$scores) == sign(deg_raw$logfoldchanges)),
  !anyDuplicated(deg_raw[, c("group_name", "gene_target", "deg_names")])
)

pert_absent <- setdiff(pert_scz, deg_raw$gene_target)
message(
  "SCZ244 perturbations with no rows in media-6 (no DEGs in any cell type): ",
  length(pert_absent), "\n  ", paste(sort(pert_absent), collapse = ", ")
)

deg <- deg_raw |>
  filter(group_name %in% celltypes, gene_target %in% pert_scz) |>
  transmute(
    celltype = group_name,
    pert = gene_target,
    mouse_gene = deg_names,
    dir = if_else(logfoldchanges > 0, "up", "down"),
    score = scores,
    logfc = logfoldchanges,
    pval = pvals,
    padj = pvals_adj,
    n_pert_cells = n_pert_matched,
    n_ctrl_cells = n_ctrl_matched,
    is_target = mouse_gene == pert
  )
message("DEG rows after filtering: ", nrow(deg),
        "; sets: ", n_distinct(deg$celltype, deg$pert))


# Mouse to human orthologs ----
# Same rule as lee_et_al/00-prep_lee_gene_sets.R, applied to every mouse gene
# in babelgene. `top = FALSE` keeps every ortholog call so that one-to-many
# and many-to-one mappings can be detected and dropped.
all_mouse_genes <- babelgene:::orthologs_df |>
  filter(taxon_id == 10090, !is.na(symbol)) |>
  pull(symbol) |>
  unique()

ortho_raw <- orthologs(
  genes = all_mouse_genes,
  species = "mouse",
  human = FALSE,
  top = FALSE
) |>
  filter(human_ensembl != "")

ortho_121 <- ortho_raw |>
  group_by(symbol) |>
  filter(n_distinct(human_ensembl) == 1) |>
  ungroup() |>
  group_by(human_ensembl) |>
  filter(n_distinct(symbol) == 1) |>
  ungroup() |>
  group_by(symbol, human_ensembl) |>
  arrange(desc(human_symbol == toupper(symbol)), human_symbol, .by_group = TRUE) |>
  slice(1) |>
  ungroup() |>
  distinct(mouse_gene = symbol, human_ensembl, human_symbol)

stopifnot(
  !anyDuplicated(ortho_121$mouse_gene),
  !anyDuplicated(ortho_121$human_ensembl)
)
message("babelgene mouse genes: ", length(all_mouse_genes),
        "; with a one-to-one human ortholog: ", nrow(ortho_121))

write_csv(ortho_121, file.path(fld_out, "shi_ortholog_1to1.csv"))

## Ortholog status of each DEG ----
n_human <- ortho_raw |>
  group_by(symbol) |>
  summarise(n_human = n_distinct(human_ensembl), .groups = "drop")

deg <- deg |>
  left_join(ortho_121, by = "mouse_gene") |>
  left_join(n_human, by = c("mouse_gene" = "symbol")) |>
  mutate(ortholog_status = case_when(
    !is.na(human_ensembl) ~ "one_to_one",
    is.na(n_human) ~ "no_ortholog",
    n_human > 1 ~ "one_to_many",
    TRUE ~ "many_to_one"
  )) |>
  select(-n_human)

deg |>
  distinct(mouse_gene, ortholog_status) |>
  count(ortholog_status) |>
  print()

write_csv(deg, file.path(fld_out, "shi_degs_filtered.csv"))


# Gene sets (pooled up + down, human Ensembl) ----
deg_mapped <- deg |> filter(!is.na(human_ensembl))
gene_sets <- split(
  deg_mapped$human_ensembl,
  paste(deg_mapped$celltype, deg_mapped$pert, "all", sep = "|")
) |>
  map(unique)

saveRDS(
  list(gene_sets = gene_sets, universe_mouse_1to1 = ortho_121$human_ensembl),
  file.path(fld_out, "shi_gene_sets.rds")
)


# Set sizes ----
set_size <- deg |>
  group_by(celltype, pert) |>
  summarise(
    n_deg = n(),
    n_up = sum(dir == "up"),
    n_down = sum(dir == "down"),
    n_1to1 = sum(!is.na(human_ensembl)),
    includes_target = any(is_target),
    target_only = all(is_target),
    n_pert_cells = first(n_pert_cells),
    .groups = "drop"
  ) |>
  arrange(celltype, desc(n_deg))
write_csv(set_size, file.path(fld_out, "shi_gene_set_size.csv"))

print(set_size |> filter(n_deg >= 5), n = Inf)
set_size |>
  group_by(celltype) |>
  summarise(
    n_sets = n(),
    n_target_only = sum(target_only),
    n_1to1_ge5 = sum(n_1to1 >= 5),
    .groups = "drop"
  ) |>
  print()
message("Sets with >= 5 one-to-one DEGs that contain the target gene: ",
        sum(set_size$n_1to1 >= 5 & set_size$includes_target))


# Session info ----
sessioninfo::session_info()
