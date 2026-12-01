# fgsea on the complete endothelial limma ranking - Fig1E.
# Inputs: script 05 ranking and the original examplePathways gene-set list.
# Outputs: full enrichment results and one selected-pathway NES plot.
library(fgsea)
library(ggplot2)

ranking_file <- "results/limma/gene_ranking.csv"
gene_set_file <- "data/examplePathways.rda"
output_dir <- "results/gsea"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ranking <- read.csv(ranking_file, stringsAsFactors = FALSE)
ranks <- setNames(ranking$t, ranking$gene)
ranks <- sort(ranks[is.finite(ranks) & !is.na(names(ranks)) & nzchar(names(ranks))], decreasing = TRUE)
stopifnot(length(ranks) >= 100, !anyDuplicated(names(ranks)))
genes <- new.env()
load(gene_set_file, envir = genes)
pathways <- genes$examplePathways
pathways <- pathways[grepl("^(HALLMARK|REACTOME|KEGG|GOBP|GOMF|GOCC)_", names(pathways))]
pathways <- lapply(pathways, function(x) intersect(unique(as.character(x)), names(ranks)))
pathways <- pathways[lengths(pathways) > 0]
set.seed(123)
enrichment <- as.data.frame(fgsea(
  pathways = pathways, stats = ranks, minSize = 1, maxSize = 10000,
  eps = 0, nPermSimple = 10000
))
enrichment$family <- sub("_.*", "", enrichment$pathway)
enrichment$padj_within_family <- ave(
  enrichment$pval, enrichment$family,
  FUN = function(p) p.adjust(p, method = "BH")
)
enrichment$leadingEdge <- vapply(enrichment$leadingEdge, paste, character(1), collapse = ";")
write.csv(enrichment, file.path(output_dir, "fgsea_all.csv"), row.names = FALSE)
selected_pathways <- c(
  "GOBP_BLOOD_VESSEL_ENDOTHELIAL_CELL_MIGRATION",
  "GOBP_SPROUTING_ANGIOGENESIS",
  "GOBP_VASCULOGENESIS",
  "GOBP_ADAPTIVE_IMMUNE_RESPONSE",
  "REACTOME_IMMUNOREGULATORY_INTERACTIONS_BETWEEN_A_LYMPHOID_AND_A_NON_LYMPHOID_CELL",
  "REACTOME_FCGR_ACTIVATION"
)

plot_data <- enrichment[match(selected_pathways, enrichment$pathway), ]
stopifnot(!anyNA(plot_data$pathway), all(plot_data$pval < 0.05))
plot_data$pathway <- factor(plot_data$pathway, levels = rev(selected_pathways))
plot_data$direction <- ifelse(plot_data$NES > 0, "PostNR", "PostR")
p <- ggplot(plot_data, aes(NES, pathway, fill = direction)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.5) +
  geom_col(width = 0.6, colour = "black", linewidth = 0.1) +
  scale_fill_manual(values = c(PostR = "#7192AB", PostNR = "#CD4A36")) +
  scale_y_discrete(labels = function(x) gsub("_", " ", x)) +
  labs(x = "NES", y = NULL, fill = NULL) +
  theme_classic(base_family = "Arial")
ggsave(file.path(output_dir, "endothelial_gsea.pdf"), p, width = 10, height = 5.8)
