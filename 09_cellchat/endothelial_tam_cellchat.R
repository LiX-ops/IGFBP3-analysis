# Human EC_01_IGFBP3 -> TAM communication - Fig3N/O.
# Inputs: annotated endothelial and macrophage objects, normalized RNA data.
# Run once with PostNR and once with PostR; the second run renders both networks.
library(Seurat)
library(CellChat)
library(Matrix)
future::plan("sequential")

args <- commandArgs(trailingOnly = TRUE)
condition <- if (length(args)) args[[1]] else "PostNR"
stopifnot(condition %in% c("PostNR", "PostR"))
endothelial_file <- "data/endothelial_annotated.rds"
macrophage_file <- "data/human_macrophages.rds"
output_dir <- "results/cellchat"
condition_field <- "OverallCNSgroup"
mac_label_field <- "Mac_subcluster"
endo_label_field <- "scluster"
endo_label <- "EC_01_IGFBP3"
mac_groups <- c(
  "Mac_01_LRMDA", "Mac_02_APOE", "Mac_03_EGR1", "Mac_04_IL1B",
  "Mac_05_CCL3", "Mac_06_Stress", "Mac_07_S100A9"
)

display_groups <- c(mac_groups, endo_label)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Join the original normalized RNA layers; no normalization is repeated here.
get_rna_data <- function(object, object_label) {
  if (!("RNA" %in% Assays(object))) stop(object_label, " has no RNA assay.")
  assay <- object[["RNA"]]
  layers <- tryCatch(Layers(assay), error = function(e) character())
  data_layers <- unique(c(if ("data" %in% layers) "data", grep("^data($|\\.)", layers, value = TRUE)))
  if (length(data_layers) == 0L) stop(object_label, " RNA assay has no normalized data layer.")
  if (length(data_layers) == 1L) return(LayerData(assay, layer = data_layers[[1]]))
  object <- JoinLayers(object, assay = "RNA", layers = data_layers, new = "data")
  LayerData(object[["RNA"]], layer = "data")
}

mac_obj <- readRDS(macrophage_file)
endo_obj <- readRDS(endothelial_file)
mac_meta <- mac_obj[[]]
endo_meta <- endo_obj[[]]
stopifnot(
  all(c(condition_field, mac_label_field) %in% names(mac_meta)),
  all(c(condition_field, endo_label_field) %in% names(endo_meta))
)
mac_keep <- trimws(as.character(mac_meta[[condition_field]])) %in% condition & trimws(as.character(mac_meta[[mac_label_field]])) %in% mac_groups
endo_keep <- trimws(as.character(endo_meta[[condition_field]])) %in% condition & trimws(as.character(endo_meta[[endo_label_field]])) %in% endo_label

mac_data <- get_rna_data(mac_obj, "Macrophage object")
endo_data <- get_rna_data(endo_obj, "Endothelial object")
common_genes <- intersect(rownames(mac_data), rownames(endo_data))
if (length(common_genes) < 500L) stop("Fewer than 500 shared RNA features.")
mac_subset <- mac_data[common_genes, mac_keep, drop = FALSE]
endo_subset <- endo_data[common_genes, endo_keep, drop = FALSE]
labels <- factor(c(trimws(as.character(mac_meta[[mac_label_field]][mac_keep])), rep(endo_label, ncol(endo_subset))), levels = display_groups)
group_size <- as.integer(table(labels)[display_groups])
names(group_size) <- display_groups
if (any(group_size < 10L)) stop("A displayed group has fewer than 10 cells.")
colnames(mac_subset) <- paste0("MAC_", make.unique(colnames(mac_subset)))
colnames(endo_subset) <- paste0("ENDO_", make.unique(colnames(endo_subset)))
expression_data <- cbind(mac_subset, endo_subset)
metadata <- data.frame(group = labels, row.names = colnames(expression_data))

cellchat <- createCellChat(object = expression_data, meta = metadata, group.by = "group")
cellchat@DB <- CellChatDB.human
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, raw.use = TRUE, population.size = FALSE)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
summary <- list(weight = cellchat@net$weight[display_groups, display_groups], group_size = group_size)
saveRDS(summary, file.path(output_dir, paste0(condition, "_network.rds")))
saveRDS(cellchat, file.path(output_dir, paste0(condition, "_cellchat.rds")))

conditions <- c("PostNR", "PostR")
network_files <- file.path(output_dir, paste0(conditions, "_network.rds"))
if (all(file.exists(network_files))) {
  networks <- setNames(lapply(network_files, readRDS), conditions)
  group_colors <- c(
    Mac_01_LRMDA = "#e09179", Mac_02_APOE = "#cd4a36", Mac_03_EGR1 = "#e2d888",
    Mac_04_IL1B = "#ccc855", Mac_05_CCL3 = "#e27b33", Mac_06_Stress = "#488a46",
    Mac_07_S100A9 = "#95b264"
  )
  endo_color <- "#4C78A8"

  colors <- c(group_colors, setNames(endo_color, endo_label))
  edge_max <- max(vapply(networks, function(x) max(x$weight[endo_label, mac_groups]), numeric(1)))
  stopifnot(is.finite(edge_max), edge_max > 0)
  for (label in conditions) {
    outgoing <- networks[[label]]$weight * 0
    outgoing[endo_label, mac_groups] <- networks[[label]]$weight[endo_label, mac_groups]
    pdf(file.path(output_dir, paste0(label, "_EC_TAM.pdf")), width = 8, height = 8)
    netVisual_circle(
      outgoing,
      color.use = colors[display_groups],
      vertex.weight = networks[[label]]$group_size, weight.scale = TRUE,
      edge.weight.max = edge_max, edge.width.max = 12, label.edge = FALSE
    )
    dev.off()
    write.csv(outgoing, file.path(output_dir, paste0(label, "_outgoing_weights.csv")))
  }
}
