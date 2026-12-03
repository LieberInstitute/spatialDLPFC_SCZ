# Prepare Deans et al. perturbation gene sets, rankings and universes ----
# Sources (see README):
# - arrayed: Supplementary Data 1, 16 single-perturbation limma tables
#   (all 25,960 tested genes, Ensembl IDs)
# - SCZ1 / SCZ2: Supplementary Data 2, 10 pooled target-vs-scramble presto
#   (Wilcoxon) tables (all 16,849 tested genes, symbols only)
#
# Rules:
# - DEGs: adj.P.Val / padj < 0.05, direction from the sign of logFC
# - Pooled: genes with avgExpr == 0 in both the target and scramble groups are
#   removed from that perturbation (not detected, logFC = 0, pval = 1)
# - Pooled symbols -> Ensembl through the symbol/Ensembl columns of our DEG
#   tables; date-mangled, ambiguous and unmatched symbols are dropped
# - Rankings: arrayed limma t; pooled sign(logFC) * -log10(pval)
# - Universe: all genes kept for that perturbation (arrayed: shared)

# Load library ----
suppressPackageStartupMessages({
  library(here)
  library(tidyverse)
  library(readxl)
  library(sessioninfo)
})


# Config ----
fdr_cut <- 0.05
p_floor <- 1e-300

fld_in <- here("processed-data/perturb-seq-degs/3_deans")
fld_out <- here("processed-data/21_perturb_seq_enrichment/deans_et_al")
dir.create(fld_out, showWarnings = FALSE, recursive = TRUE)

f_arrayed <- file.path(fld_in, "Deans_SupData1.xlsx")
f_pooled <- file.path(fld_in, "Deans_SupData2.xlsx")

pooled_screen <- c(
  CALN1 = "SCZ1", FES = "SCZ1", NAGA = "SCZ1",
  PLCL1 = "SCZ1", UBE2Q2L = "SCZ1", ZNF804A = "SCZ1",
  CLCN3 = "SCZ2", SF3B1 = "SCZ2", TMEM219 = "SCZ2", ZNF823 = "SCZ2"
)


# Our symbol <-> Ensembl map ----
our_ids <- bind_rows(
  read_csv(
    here("processed-data/rds/10_dx_deg_adjust_spd", "dx-deg_PRECAST07.csv"),
    col_select = c(ensembl, gene), show_col_types = FALSE
  ),
  read_csv(
    here("processed-data/rds/11_dx_deg_interaction", "layer_restricted_degs_all_spds.csv"),
    col_select = c(ensembl = gene_id, gene), show_col_types = FALSE
  ),
  map(
    c(
      "dx_deg_spg_neun/neun-dx_DEG-GM.csv",
      "dx_deg_spg_neuropil/neuropil-dx_DEG-GM.csv",
      "dx_deg_spg_pnn/pnn-dx_DEG-GM.csv",
      "dx_deg_spg_vasc/vasc-dx_DEG-allSpD.csv"
    ),
    ~ read_csv(
      here("processed-data/20_dx_deg_spg", .x),
      col_select = c(ensembl, gene), show_col_types = FALSE
    )
  ) |> list_rbind(),
  read_csv(
    here("processed-data/rds/14_prs_deg", "norm_PRS_DEG_test_res_PRECAST07_donor_spd.csv"),
    col_select = c(ensembl = gene_id, gene = gene_name), show_col_types = FALSE
  )
) |>
  filter(!is.na(ensembl), !is.na(gene)) |>
  distinct()

# Keep symbols that map to exactly one Ensembl ID (and vice versa)
sym2ens <- our_ids |>
  add_count(gene, name = "n_ens") |>
  add_count(ensembl, name = "n_sym") |>
  filter(n_ens == 1, n_sym == 1) |>
  select(gene, ensembl)
message(
  "Our ID map: ", n_distinct(our_ids$ensembl), " Ensembl IDs; ",
  nrow(sym2ens), " unambiguous symbol pairs"
)


# Arrayed screen ----
arrayed_sheets <- excel_sheets(f_arrayed) |>
  str_subset("(CRISPRa|RNAi) DEGs$")
stopifnot(length(arrayed_sheets) == 16)

arrayed <- map(arrayed_sheets, \(s) {
  parts <- str_split_1(str_remove(s, "^[0-9]+ "), " ")
  read_excel(f_arrayed, sheet = s, .name_repair = "minimal") |>
    select(ensembl, gene_symbol = Gene_name, logFC, t, P.Value, adj.P.Val) |>
    transmute(
      source = "arrayed",
      pert = parts[1],
      method = parts[2],
      gene_symbol, ensembl,
      logfc = logFC, stat = t, p = P.Value, fdr = adj.P.Val
    )
}) |>
  list_rbind()

stopifnot(
  !anyNA(arrayed$ensembl), !anyNA(arrayed$stat),
  all(count(arrayed, pert)$n == 25960),
  !any(duplicated(arrayed[c("pert", "ensembl")]))
)


# Pooled screens ----
pooled_raw <- map(names(pooled_screen), \(g) {
  d <- read_excel(f_pooled, sheet = paste0(g, "-gRNAvsScramble_PrestoPW"))
  # Target group label: "<GENE>-gRNA" ("ZNF8043-gRNA" for ZNF823, a typo)
  groups <- setdiff(unique(d$group), "Scramble-gRNA")
  stopifnot(length(groups) == 1)
  tg <- d |> filter(group == groups)
  sc <- d |>
    filter(group == "Scramble-gRNA") |>
    select(feature, avg_scramble = avgExpr)
  tg |>
    # Two date-mangled symbols are duplicated; key on the row order instead
    mutate(row = row_number()) |>
    left_join(sc |> mutate(row = row_number()), by = c("row", "feature")) |>
    transmute(
      source = pooled_screen[[g]],
      pert = g,
      method = "CRISPRa",
      gene_symbol = feature,
      avg_target = avgExpr, avg_scramble,
      logfc = logFC, p = pval, fdr = padj
    )
}) |>
  list_rbind()
stopifnot(!anyNA(pooled_raw$avg_scramble))

# On-target check: each target up in its own perturbation
on_target <- pooled_raw |>
  filter(gene_symbol == pert) |>
  select(source, pert, logfc, p, fdr)
print(on_target)
stopifnot(all(on_target$logfc > 0))

pooled_flag <- pooled_raw |>
  mutate(
    undetected = avg_target == 0 & avg_scramble == 0,
    date_mangled = str_detect(gene_symbol, "^[0-9]+$")
  ) |>
  left_join(sym2ens, by = c("gene_symbol" = "gene"))

pooled_filter_summary <- pooled_flag |>
  group_by(source, pert) |>
  summarise(
    n_tested = n(),
    n_undetected = sum(undetected),
    n_date_mangled = sum(!undetected & date_mangled),
    n_unmatched = sum(!undetected & !date_mangled & is.na(ensembl)),
    n_deg_undetected = sum(undetected & fdr < fdr_cut),
    .groups = "drop"
  )
print(pooled_filter_summary)
stopifnot(all(pooled_filter_summary$n_deg_undetected == 0))

pooled <- pooled_flag |>
  filter(!undetected, !date_mangled, !is.na(ensembl)) |>
  mutate(stat = sign(logfc) * -log10(pmax(p, p_floor))) |>
  select(source, pert, method, gene_symbol, ensembl, logfc, stat, p, fdr)
stopifnot(!any(duplicated(pooled[c("pert", "ensembl")])))


# Combine ----
deg_long <- bind_rows(arrayed, pooled) |>
  mutate(
    pert_id = paste(source, pert, sep = "|"),
    in_ours = ensembl %in% our_ids$ensembl,
    is_deg = fdr < fdr_cut,
    dir = case_when(!is_deg ~ NA_character_, logfc > 0 ~ "up", TRUE ~ "down")
  )

## Gene sets: source|pert|dir ----
deg_df <- deg_long |> filter(is_deg)
gene_sets <- split(deg_df$ensembl, paste(deg_df$pert_id, deg_df$dir, sep = "|"))

## Universes and rankings: one per source|pert ----
universes <- split(deg_long$ensembl, deg_long$pert_id)
rankings <- split(set_names(deg_long$stat, deg_long$ensembl), deg_long$pert_id)
stopifnot(!anyNA(unlist(rankings)))

pert_meta <- deg_long |>
  distinct(pert_id, source, pert, method) |>
  mutate(source = factor(source, levels = c("SCZ1", "SCZ2", "arrayed"))) |>
  arrange(source, pert) |>
  mutate(source = as.character(source))


# Set sizes ----
set_size <- deg_long |>
  group_by(pert_id, source, pert, method) |>
  summarise(
    n_universe = n(),
    n_universe_in_ours = sum(in_ours),
    n_up = sum(dir == "up", na.rm = TRUE),
    n_down = sum(dir == "down", na.rm = TRUE),
    n_up_in_ours = sum(dir == "up" & in_ours, na.rm = TRUE),
    n_down_in_ours = sum(dir == "down" & in_ours, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(
    pooled_filter_summary |> select(-n_deg_undetected),
    by = c("source", "pert")
  ) |>
  mutate(n_tested = if_else(source == "arrayed", 25960L, n_tested)) |>
  arrange(match(pert_id, pert_meta$pert_id))
print(set_size, n = Inf, width = Inf)


# Save ----
saveRDS(deg_long, file.path(fld_out, "deans_deg_long.rds"))
saveRDS(
  list(
    gene_sets = gene_sets,
    universes = universes,
    rankings = rankings,
    pert_meta = pert_meta
  ),
  file.path(fld_out, "deans_gene_sets.rds")
)
write_csv(set_size, file.path(fld_out, "deans_gene_set_size.csv"))
write_csv(
  pooled_flag |>
    select(source, pert, gene_symbol, ensembl, undetected, date_mangled),
  file.path(fld_out, "deans_id_mapping.csv")
)
write_csv(on_target, file.path(fld_out, "deans_pooled_on_target.csv"))


# Session info ----
sessioninfo::session_info()
