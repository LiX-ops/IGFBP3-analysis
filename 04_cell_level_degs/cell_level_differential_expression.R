# Cell-level Wilcoxon condition DEGs - endothelial component of Fig3B/C.
# Input: annotated mouse major-cell Seurat object. Outputs: complete/selected DEGs.
library(Seurat)

input_file <- "data/mouse_major_cells.rda"
output_dir <- "results/cell_level_degs"
target_celltype <- "Endo"
control_group <- "Control_untreat"
oe_group <- "BP3OE_untreat"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

objects <- new.env()
load(input_file, envir = objects)
obj <- objects$RCC_SCT
stopifnot(inherits(obj, "Seurat"), "SCT" %in% Assays(obj))
keep <- obj$bcode == target_celltype & obj$group %in% c(control_group, oe_group)
obj <- subset(obj, cells = colnames(obj)[keep])
stopifnot(all(c(control_group, oe_group) %in% obj$group))
Idents(obj) <- obj$group
obj <- PrepSCTFindMarkers(obj)
degs <- FindMarkers(
  obj,
  ident.1 = oe_group, ident.2 = control_group,
  assay = "SCT", slot = "data", logfc.threshold = 0,
  min.pct = 0.1, recorrect_umi = FALSE
)
degs <- degs[order(-degs$avg_log2FC), ]
selected <- degs[is.finite(degs$avg_log2FC) & abs(degs$avg_log2FC) > 0.25 &
  !is.na(degs$p_val) & degs$p_val < 0.05, ]
write.csv(degs, file.path(output_dir, "all_genes.csv"))
write.csv(selected, file.path(output_dir, "selected_degs.csv"))
