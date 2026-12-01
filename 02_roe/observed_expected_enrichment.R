# Endothelial observed/expected enrichment - Fig1C.
# Input: annotated endothelial/stromal Seurat object. Outputs: Ro/e table and PDF.
library(Seurat)
library(dplyr)
library(Startrac)
library(ComplexHeatmap)
library(circlize)

input_file <- "data/endothelial_annotated.rds"
output_dir <- "results/roe"
ec_order <- c(
  "EC_01_IGFBP3", "EC_02_PLVAP", "EC_03_IGFBP5", "EC_04_CD74",
  "EC_05_ACKR1", "EC_06_KCTD12", "EC_07_SERPINE1", "EC_08_Stress",
  "EC_Undefined"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(input_file)
md <- obj[[]]
stopifnot(all(c("orig.ident", "scluster") %in% names(md)))

# Keep the source tissue/response definitions unchanged.
if ("OverallCNSgroup" %in% colnames(md)) {
  response_raw <- as.character(md$OverallCNSgroup)
} else if ("response_group" %in% colnames(md)) {
  response_raw <- as.character(md$response_group)
} else {
  stop("Neither OverallCNSgroup nor response_group is available")
}
response_raw <- gsub("[^A-Za-z]", "", response_raw)
response_map <- c("PreNR" = "preNR", "PreR" = "preR", "PostNR" = "postNR", "PostR" = "postR")
md$response_group <- unname(response_map[response_raw])

# Cancer/adjacent mapping matches the previous proportion analysis.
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

md$ec_subcluster <- as.character(md$scluster)
keep <- !is.na(md$tissue_type) & md$ec_subcluster %in% ec_order &
  (md$tissue_type == "Adjacent" |
    (md$tissue_type == "Cancer" & is.na(md$response_group)))
selected <- md[keep, ]
counts <- data.frame(
  patient = as.character(selected$orig.ident),
  majorCluster = factor(selected$ec_subcluster, levels = ec_order),
  loc = factor(selected$tissue_type, levels = c("Adjacent", "Cancer")),
  Cell_Name = "Endothelial"
)
counts <- counts[complete.cases(counts), ]
roe <- as.matrix(calTissueDist(
  counts,
  byPatient = FALSE, colname.cluster = "majorCluster",
  colname.patient = "patient", colname.tissue = "loc",
  method = "chisq", min.rowSum = 0
))[ec_order, c("Adjacent", "Cancer"), drop = FALSE]
low <- min(c(roe[is.finite(roe)], 1))
high <- max(c(roe[is.finite(roe)], 1))
if (low >= 1) low <- 1 - 1e-6
if (high <= 1) high <- 1 + 1e-6
ht <- Heatmap(
  roe,
  name = "Ro/e Index",
  col = colorRamp2(c(low, 1, high), c("#7192ab", "white", "#cd4a36")),
  cluster_rows = FALSE, cluster_columns = FALSE, border = TRUE,
  row_order = ec_order, row_names_side = "right", column_names_rot = 0,
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid::grid.text(sprintf("%.2f", roe[i, j]), x, y)
  }
)
pdf(file.path(output_dir, "endothelial_roe.pdf"), width = 7, height = 7)
draw(ht)
dev.off()
write.csv(roe, file.path(output_dir, "endothelial_roe.csv"))
