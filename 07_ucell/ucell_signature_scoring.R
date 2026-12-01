# Endothelial UCell signatures - Fig1D.
# Inputs: annotated Seurat object and the original complete pathway collection.
# Outputs: subtype means, pathway Z scores and selected-pathway heatmap.
library(Seurat)
library(UCell)
library(ComplexHeatmap)
library(RColorBrewer)
library(dplyr)

input_file <- "data/endothelial_annotated.rds"
gene_set_file <- "data/examplePathways.rda"
output_dir <- "results/ucell"
ec_order <- c(
  "EC_01_IGFBP3", "EC_02_PLVAP", "EC_03_IGFBP5", "EC_04_CD74",
  "EC_05_ACKR1", "EC_06_KCTD12", "EC_07_SERPINE1", "EC_08_Stress",
  "EC_Undefined"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20260704)
obj <- readRDS(input_file)
md <- obj[[]]
if ("OverallCNSgroup" %in% colnames(md)) {
  response_raw <- as.character(md$OverallCNSgroup)
} else if ("response_group" %in% colnames(md)) {
  response_raw <- as.character(md$response_group)
} else {
  response_raw <- rep(NA_character_, nrow(md))
}
response_raw <- gsub("[^A-Za-z]", "", response_raw)
response_map <- c("PreNR" = "preNR", "PreR" = "preR", "PostNR" = "postNR", "PostR" = "postR")
md$response_group <- unname(response_map[response_raw])

group_raw <- if ("group" %in% colnames(md)) as.character(md$group) else rep(NA_character_, nrow(md))
tt_raw <- if ("TTCluster" %in% colnames(md)) as.character(md$TTCluster) else rep(NA_character_, nrow(md))
tag_raw <- if ("Sample_Tag" %in% colnames(md)) as.character(md$Sample_Tag) else rep(NA_character_, nrow(md))
md$tissue_type <- case_when(
  group_raw %in% c("Normal", "ANT") ~ "Adjacent",
  group_raw %in% c("Cancer", "PT") ~ "Cancer",
  tt_raw == "ANT" ~ "Adjacent",
  grepl("-PT$", tt_raw) ~ "Cancer",
  tag_raw == "ccRcc_AT" ~ "Adjacent",
  tag_raw == "ccRcc_CT" ~ "Cancer",
  TRUE ~ NA_character_
)

keep <- as.character(obj$scluster) %in% ec_order &
  md$tissue_type == "Cancer" & is.na(md$response_group)
endo <- subset(obj, cells = rownames(md)[which(keep)])
endo$scluster <- factor(as.character(endo$scluster), levels = ec_order)
stopifnot(all(ec_order %in% endo$scluster))
genes <- new.env()
load(gene_set_file, envir = genes)
pathways <- genes$examplePathways
pathways <- pathways[grepl("^(HALLMARK|REACTOME|KEGG|GOBP|GOMF|GOCC)_", names(pathways))]
gene_sets <- lapply(pathways, function(g) intersect(unique(as.character(g)), rownames(endo)))
gene_sets <- gene_sets[lengths(gene_sets) > 0]
ucell_max_rank <- min(nrow(endo), max(1500L, max(lengths(gene_sets))))
DefaultAssay(endo) <- "SCT"
endo <- AddModuleScore_UCell(endo, features = gene_sets, maxRank = ucell_max_rank)
score_columns <- paste0(names(gene_sets), "_UCell")
scores <- endo[[]][, score_columns, drop = FALSE]
subtype_means <- vapply(ec_order, function(group) {
  colMeans(scores[endo$scluster == group, , drop = FALSE], na.rm = TRUE)
}, numeric(length(score_columns)))
rownames(subtype_means) <- names(gene_sets)
zscore_rows <- function(mat) {
  z <- t(apply(mat, 1, function(x) {
    sx <- sd(x, na.rm = TRUE)
    if (!is.finite(sx) || sx == 0) rep(0, length(x)) else (x - mean(x, na.rm = TRUE)) / sx
  }))
  dimnames(z) <- dimnames(mat)
  z
}

z_scores <- zscore_rows(subtype_means)
manual_ucell_pathways <- data.frame(
  theme = c(
    rep("Vascular Remodeling", 5),
    rep("Immunoregulation", 5)
  ),
  pathway = c(
    "GOBP_BLOOD_VESSEL_REMODELING",
    "KEGG_TGF_BETA_SIGNALING_PATHWAY",
    "HALLMARK_ANGIOGENESIS",
    "GOBP_VASCULAR_ENDOTHELIAL_GROWTH_FACTOR_RECEPTOR_SIGNALING_PATHWAY",
    "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
    "GOBP_NEGATIVE_REGULATION_OF_ANTIGEN_PROCESSING_AND_PRESENTATION",
    "GOBP_NEGATIVE_REGULATION_OF_HUMORAL_IMMUNE_RESPONSE",
    "GOBP_NEGATIVE_REGULATION_OF_MACROPHAGE_ACTIVATION",
    "REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE"
  ),
  stringsAsFactors = FALSE
)

stopifnot(all(manual_ucell_pathways$pathway %in% rownames(z_scores)))
selected <- z_scores[manual_ucell_pathways$pathway, ec_order, drop = FALSE]
row_groups <- factor(manual_ucell_pathways$theme,
  levels = c("Vascular Remodeling", "Immunoregulation")
)
ht <- Heatmap(
  selected,
  name = "Pathway Activity", cluster_rows = FALSE,
  cluster_columns = FALSE, column_order = ec_order, row_split = row_groups,
  row_title = NULL, border = TRUE, rect_gp = grid::gpar(col = "gray"),
  col = rev(brewer.pal(11, "Spectral")), width = grid::unit(14, "cm"),
  height = grid::unit(9, "cm"), column_names_side = "bottom",
  heatmap_legend_param = list(at = c(-2.5, 0, 2.5), direction = "horizontal")
)
pdf(file.path(output_dir, "selected_signatures.pdf"), width = 18, height = 9)
draw(ht, heatmap_legend_side = "top")
dev.off()
write.csv(subtype_means, file.path(output_dir, "subtype_mean_scores.csv"))
write.csv(z_scores, file.path(output_dir, "signature_z_scores.csv"))
write.csv(data.frame(maxRank = ucell_max_rank), file.path(output_dir, "parameters.csv"), row.names = FALSE)
