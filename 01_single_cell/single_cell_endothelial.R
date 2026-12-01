# Human endothelial/stromal integration and marker identification - Fig1B/S1C.
# Inputs: three source Seurat objects; optional final cell-to-subtype annotation.
# Outputs: integrated object, marker table, and one UMAP PDF.
library(Seurat)
library(ggplot2)
library(ggrastr)

input_files <- c(
  "data/treatment_cohorts.rda", "data/second_cohort.rda",
  "data/treatment_naive.rds"
)
annotation_file <- "data/endothelial_cell_annotations.csv"
output_dir <- "results/single_cell"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
options(future.globals.maxSize = 160 * 1024^3)

# Select the original source populations, then integrate by patient.
load(input_files[[1]])
PLAGH_NC1 <- subset(RCC_SCT, subset = bcluster %in% c("Endo", "Myo", "Stroma_Cycling"))
rm(RCC_SCT);gc()
DefaultAssay(PLAGH_NC1) <- "RNA"
PLAGH_NC1 <- DietSeurat(PLAGH_NC1)
PLAGH_NC1@assays$SCT <- NULL
PLAGH_NC1@assays$integrated <- NULL
PLAGH_NC1 <- UpdateSeuratObject(PLAGH_NC1)
load(input_files[[2]])
PLAGH_DC <- subset(TTPT.Kidney, subset = bcluster %in% c("EC", "Fib"))
rm(TTPT.Kidney);gc()
DefaultAssay(PLAGH_DC) <- "RNA"
PLAGH_DC <- DietSeurat(PLAGH_DC)
PLAGH_DC@assays$SCT <- NULL
PLAGH_DC@assays$integrated <- NULL
PLAGH_DC@assays$RNA$scale.data <- NULL
PLAGH_DC <- UpdateSeuratObject(PLAGH_DC)
PLAGH_DC$PatientID[which(PLAGH_DC$orig.ident == "t1219")] <- "1219"
PLAGH_DC$Patient <- paste0("P", PLAGH_DC$PatientID)

RCC_SCT <- readRDS(input_files[[3]])
PLAGH_NC2 <- subset(RCC_SCT, subset = All_first_cluster %in% c("Endothelial cell", "Mesenchymal cell"))
rm(RCC_SCT);gc()
DefaultAssay(PLAGH_NC2) <- "RNA"
PLAGH_NC2 <- DietSeurat(PLAGH_NC2)
PLAGH_NC2@assays$SCT <- NULL
PLAGH_NC2@assays$integrated <- NULL
PLAGH_NC2 <- UpdateSeuratObject(PLAGH_NC2)
PLAGH_NC2$orig.ident <- paste0(PLAGH_NC2$Patient, "_", PLAGH_NC2$Sample_Tag)
Total.list <- list(PLAGH_NC1 = PLAGH_NC1, PLAGH_DC = PLAGH_DC, PLAGH_NC2 = PLAGH_NC2)
EC_FIB_merge <- merge(Total.list[[1]], Total.list[-1])
rm(Total.list);gc()

num <- as.data.frame.array(table(EC_FIB_merge$Patient))
sub_pa <- rownames(num)[which(num[, 1] >= 50)]

EC_FIB_merge <- subset(EC_FIB_merge, subset = Patient %in% sub_pa)
EC_FIB_merge[["RNA"]] <- split(EC_FIB_merge[["RNA"]], f = EC_FIB_merge$Patient)
EC_FIB_merge <- SCTransform(EC_FIB_merge, variable.features.n = 1500)
EC_FIB_merge <- RunPCA(EC_FIB_merge, npcs = 15)

EC_FIB_merge <- IntegrateLayers(
  object = EC_FIB_merge, method = HarmonyIntegration,
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = TRUE, normalization.method = "SCT"
)

EC_FIB_merge[["RNA"]] <- JoinLayers(EC_FIB_merge[["RNA"]])

EC_FIB_merge <- FindNeighbors(EC_FIB_merge, reduction = "harmony", dims = 1:15)
EC_FIB_merge <- FindClusters(EC_FIB_merge, resolution = 0.5)
EC_FIB_merge <- RunUMAP(EC_FIB_merge, dims = 1:15, reduction = "harmony")

# Preserve the documented resolution; final subtype names require curated labels.
EC_FIB_merge <- PrepSCTFindMarkers(EC_FIB_merge)
Idents(EC_FIB_merge) <- EC_FIB_merge$SCT_snn_res.0.5
markers <- FindAllMarkers(
  EC_FIB_merge,
  only.pos = TRUE, min.pct = 0.1,
  logfc.threshold = 0.25, return.thresh = 0.05
)
markers <- markers[order(markers$cluster, -markers$avg_log2FC), ]

if (file.exists(annotation_file)) {
  annotation <- read.csv(annotation_file, stringsAsFactors = FALSE)
  stopifnot(
    !anyDuplicated(annotation$cell_id),
    all(colnames(EC_FIB_merge) %in% annotation$cell_id)
  )
  EC_FIB_merge$scluster <- annotation$scluster[
    match(colnames(EC_FIB_merge), annotation$cell_id)
  ]
}
embedding <- Embeddings(EC_FIB_merge, "umap")
plot_data <- data.frame(
  UMAP_1 = embedding[, 1], UMAP_2 = embedding[, 2],
  cluster = factor(EC_FIB_merge$SCT_snn_res.0.5)
)
p <- ggplot(plot_data, aes(UMAP_1, UMAP_2, colour = cluster)) +
  rasterise(geom_point(size = 0.3, alpha = 1), dpi = 600) +
  coord_fixed() +
  theme_classic(base_family = "Arial") +
  theme(
    panel.border = element_rect(fill = NA, colour = "black"),
    aspect.ratio = 1
  )
ggsave(file.path(output_dir, "endothelial_clusters.pdf"), p, width = 8, height = 8)
write.csv(markers, file.path(output_dir, "cluster_markers.csv"), row.names = FALSE)
saveRDS(EC_FIB_merge, file.path(output_dir, "endothelial_integrated.rds"))
