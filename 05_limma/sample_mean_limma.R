# Tissue-level mean SCT expression and limma - upstream of Fig1E.
# Input: annotated human endothelial object. Output: full moderated-t ranking.
library(Seurat)
library(Matrix)
library(limma)

input_file <- "data/endothelial_annotated.rds"
output_dir <- "results/limma"
target_cluster <- "EC_01_IGFBP3"
min_cells <- 20L
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
obj <- readRDS(input_file)
meta <- obj[[]]
response_column <- if ("OverallCNSgroup" %in% names(meta)) "OverallCNSgroup" else "response_group"
stopifnot(all(c("orig.ident", "scluster", response_column) %in% names(meta)))
response <- tolower(gsub("[^A-Za-z]", "", as.character(meta[[response_column]])))
keep <- meta$scluster == target_cluster & response %in% c("postr", "postnr")
cells <- rownames(meta)[keep]
sample_info <- unique(data.frame(
  sample = as.character(meta$orig.ident[keep]),
  response_group = ifelse(response[keep] == "postnr", "postNR", "postR")
))
sample_info$sample_key <- paste(sample_info$sample, sample_info$response_group, sep = "||")
cell_keys <- paste(meta$orig.ident[keep], ifelse(response[keep] == "postnr", "postNR", "postR"), sep = "||")
sample_info$n_cells <- as.integer(table(factor(cell_keys, levels = sample_info$sample_key)))
sample_info <- sample_info[sample_info$n_cells >= min_cells, ]
sample_info$response_group <- factor(sample_info$response_group, levels = c("postR", "postNR"))
sample_info <- sample_info[order(sample_info$response_group, sample_info$sample), ]
stopifnot(all(table(sample_info$response_group) > 0))
expression <- LayerData(obj, assay = "SCT", layer = "data")
sample_means <- do.call(cbind, lapply(sample_info$sample_key, function(key) {
  Matrix::rowMeans(expression[, cells[cell_keys == key], drop = FALSE])
}))
rownames(sample_means) <- rownames(expression)
colnames(sample_means) <- sample_info$sample_key
design <- model.matrix(~ 0 + response_group, data = sample_info)
colnames(design) <- sub("^response_group", "", colnames(design))
contrast <- makeContrasts(postNR_minus_postR = postNR - postR, levels = design)
fit <- eBayes(contrasts.fit(lmFit(sample_means, design), contrast))
ranking <- topTable(fit, coef = "postNR_minus_postR", number = Inf, sort.by = "none")
ranking$gene <- rownames(ranking)
ranking <- ranking[order(-ranking$t), ]
write.csv(ranking, file.path(output_dir, "gene_ranking.csv"), row.names = FALSE)
write.csv(sample_info, file.path(output_dir, "included_samples.csv"), row.names = FALSE)
saveRDS(sample_means, file.path(output_dir, "sample_mean_sct.rds"))
