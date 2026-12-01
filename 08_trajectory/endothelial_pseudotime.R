# EC_03-rooted endothelial pseudotime - Fig1F/G.
# Input: annotated endothelial/stromal object with RNA counts and Harmony.
# Outputs: Monocle3 object, pseudotime table and two representative views.
library(Seurat)
library(monocle3)
library(Matrix)
library(igraph)
library(ggplot2)
library(ggrastr)

input_file <- "data/endothelial_annotated.rds"
output_dir <- "results/pseudotime"
annotation_column <- "scluster"
root_label <- "EC_03_IGFBP5"
random_seed <- 20260830L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(input_file)
meta <- obj[[]]
labels <- trimws(as.character(meta[[annotation_column]]))
keep <- grepl("^EC_", labels) & !grepl("undef", labels, ignore.case = TRUE)
ec_cells <- rownames(meta)[which(keep)]
root_cells <- rownames(meta)[which(keep & labels == root_label)]
stopifnot(length(root_cells) > 0)
ec_obj <- subset(obj, cells = ec_cells)
stopifnot(identical(rownames(Embeddings(ec_obj, "harmony")), colnames(ec_obj)))
set.seed(random_seed)
ec_obj <- RunUMAP(
  ec_obj,
  reduction = "harmony", dims = 1:5, reduction.name = "ec_runumap",
  reduction.key = "ECUMAP_", seed.use = random_seed
)
source_umap <- Embeddings(ec_obj, "ec_runumap")[ec_cells, 1:2, drop = FALSE]
colnames(source_umap) <- c("UMAP_1", "UMAP_2")
assay <- ec_obj[["RNA"]]
counts <- tryCatch(SeuratObject::LayerData(assay, layer = "counts"), error = function(e) NULL)
if (is.null(counts)) {
  counts <- SeuratObject::GetAssayData(obj, assay = "RNA", slot = "counts")
}
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")
if (!all(ec_cells %in% colnames(counts))) stop("Selected EC cells and RNA counts are not aligned")
counts <- counts[, ec_cells, drop = FALSE]

cell_metadata <- meta[ec_cells, , drop = FALSE]
cell_metadata[[annotation_column]] <- factor(trimws(as.character(cell_metadata[[annotation_column]])))
cell_metadata$root_group <- factor(
  ifelse(rownames(cell_metadata) %in% root_cells,
    root_label, "Other retained EC"
  ),
  levels = c(root_label, "Other retained EC")
)
gene_metadata <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))

cds <- monocle3::new_cell_data_set(
  expression_data = counts,
  cell_metadata = cell_metadata,
  gene_metadata = gene_metadata
)

cds <- preprocess_cds(cds, num_dim = 50)
SingleCellExperiment::reducedDim(cds, "UMAP") <- source_umap[colnames(cds), , drop = FALSE]
cds <- cluster_cells(cds, reduction_method = "UMAP", partition_qval = 0.5)
cds <- learn_graph(cds)
closest_raw <- as.matrix(
  cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex[colnames(cds), , drop = FALSE]
)
if (ncol(closest_raw) < 1L) stop("No closest principal-node assignments were found")
graph_nodes <- igraph::V(monocle3::principal_graph(cds)[["UMAP"]])$name
map_node <- function(value) {
  value <- as.character(value)
  if (value %in% graph_nodes) return(value)
  idx <- suppressWarnings(as.integer(value))
  if (!is.na(idx) && idx >= 1L && idx <= length(graph_nodes)) return(graph_nodes[[idx]])
  stop("Cannot map closest-node value to a principal graph node: ", value)
}
closest_nodes <- vapply(closest_raw[, 1], map_node, character(1))
names(closest_nodes) <- colnames(cds)
root_frequency <- sort(table(closest_nodes[root_cells]), decreasing = TRUE)
if (!length(root_frequency)) stop("EC_03_IGFBP5 cells have no principal-node assignments")
root_candidates <- sort(names(root_frequency)[root_frequency == max(root_frequency)])

if (length(root_candidates) != 1L) stop("Root principal node is tied")
root_node <- root_candidates[[1]]
cds <- monocle3::order_cells(cds, reduction_method = "UMAP", root_pr_nodes = root_node)

ptime <- pseudotime(cds)
plot_data <- data.frame(
  cell_id = colnames(cds), UMAP_1 = source_umap[colnames(cds), 1],
  UMAP_2 = source_umap[colnames(cds), 2], scluster = as.character(SummarizedExperiment::colData(cds)$scluster),
  pseudotime = as.numeric(ptime[colnames(cds)])
)
write.csv(plot_data, file.path(output_dir, "cell_pseudotime.csv"), row.names = FALSE)
plot_data <- plot_data[is.finite(plot_data$pseudotime), ]
graph <- principal_graph(cds)[["UMAP"]]
component <- V(graph)$name[as.integer(subcomponent(graph, root_node, mode = "all"))]
coordinates <- t(as.matrix(cds@principal_graph_aux$UMAP$dp_mst))
rownames(coordinates) <- graph_nodes
ends <- igraph::ends(graph, E(graph))
edges <- data.frame(from = ends[, 1], to = ends[, 2])
edges <- edges[edges$from %in% component & edges$to %in% component, ]
edges$x <- coordinates[edges$from, 1]
edges$y <- coordinates[edges$from, 2]
edges$xend <- coordinates[edges$to, 1]
edges$yend <- coordinates[edges$to, 2]
ec_colors <- c(
  EC_01_IGFBP3 = "#E09179",
  EC_02_PLVAP = "#D15843",
  EC_03_IGFBP5 = "#DA9F67",
  EC_04_CD74 = "#D9D274",
  EC_05_ACKR1 = "#D0B94E",
  EC_06_KCTD12 = "#E27B33",
  EC_07_SERPINE1 = "#678742",
  EC_08_Stress = "#76A258",
  EC_Undefined = "#63A56D"
)

for (view in c("scluster", "pseudotime")) {
  p <- ggplot(plot_data, aes(UMAP_1, UMAP_2, colour = .data[[view]])) +
    rasterise(geom_point(size = 0.16, alpha = 1), dpi = 600) +
    geom_segment(
      data = edges, aes(x, y, xend = xend, yend = yend),
      inherit.aes = FALSE, colour = "black", linewidth = 0.72
    ) +
    annotate("point",
      x = coordinates[root_node, 1], y = coordinates[root_node, 2],
      shape = 21, size = 4, colour = "black", fill = "white"
    ) +
    coord_fixed() +
    theme_classic(base_family = "Arial") +
    theme(panel.border = element_rect(fill = NA, colour = "black"), aspect.ratio = 1)
  if (view == "scluster") p <- p + scale_colour_manual(values = ec_colors)
  if (view == "pseudotime") p <- p + scale_colour_viridis_c(option = "plasma")
  ggsave(file.path(output_dir, paste0(view, ".pdf")), p, width = 8, height = 8)
}
saveRDS(cds, file.path(output_dir, "trajectory.rds"))
