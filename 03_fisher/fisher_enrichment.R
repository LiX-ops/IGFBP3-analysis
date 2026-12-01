# Pooled-cell Fisher enrichment - representative method from Fig3M.
# Input: one annotated human Seurat object. Outputs: Fisher table and effect plot.
library(Seurat)
library(ggplot2)

input_file <- "data/human_annotated.rds"
annotation_column <- "Mac_subcluster"
output_dir <- "results/fisher"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
meta <- readRDS(input_file)[[]]
stopifnot(all(c("OverallCNSgroup", annotation_column) %in% names(meta)))
group <- as.character(meta$OverallCNSgroup)
annotation <- as.character(meta[[annotation_column]])
keep <- group %in% c("PostNR", "PostR") & !is.na(annotation) & nzchar(annotation)
group <- group[keep]
annotation <- annotation[keep]
stopifnot(all(c("PostNR", "PostR") %in% group))
subclusters <- sort(unique(annotation))

fisher_one_subcluster <- function(target_label) {
  target <- annotation == target_label
  post_r_target <- sum(group == "PostR" & target)
  post_r_other <- sum(group == "PostR" & !target)
  post_nr_target <- sum(group == "PostNR" & target)
  post_nr_other <- sum(group == "PostNR" & !target)
  contingency <- matrix(
    c(post_r_target, post_r_other, post_nr_target, post_nr_other),
    nrow = 2,
    dimnames = list(cell_class = c(target_label, "Other cells"), response = c("PostR", "PostNR"))
  )
  if (any(colSums(contingency) == 0L) || any(rowSums(contingency) == 0L)) {
    stop("Invalid 2x2 table for ", target_label, ": an entire response group or cell-class row is empty")
  }
  fisher_result <- fisher.test(contingency, alternative = "two.sided")
  # 0.5 correction is only for a finite plotted log2 OR, never for Fisher P or raw OR.
  plotting_or <- ((post_r_target + 0.5) * (post_nr_other + 0.5)) /
    ((post_r_other + 0.5) * (post_nr_target + 0.5))
  p_value <- fisher_result$p.value
  data.frame(
    target_label = target_label,
    postR_target = post_r_target,
    postR_other = post_r_other,
    postNR_target = post_nr_target,
    postNR_other = post_nr_other,
    fisher_odds_ratio_R_vs_NR = unname(fisher_result$estimate),
    fisher_p_value_two_sided = p_value,
    plotting_odds_ratio_Haldane_Anscombe = plotting_or,
    signed_log2_plotting_OR_R_vs_NR = log2(plotting_or),
    direction = ifelse(plotting_or >= 1, "Up in R", "Up in NR"),
    significance = if (p_value <= 0.0001) "****" else if (p_value <= 0.001) "***" else if (p_value <= 0.01) "**" else if (p_value <= 0.05) "*" else "ns",
    stringsAsFactors = FALSE
  )
}

result_table <- do.call(rbind, lapply(subclusters, fisher_one_subcluster))


# Source estimates are R/NR; reverse their sign for the manuscript NR/R axis.
result_table$log2_OR_PostNR_PostR <- -result_table$signed_log2_plotting_OR_R_vs_NR
result_table$enriched <- ifelse(result_table$log2_OR_PostNR_PostR < 0, "PostR", "PostNR")
result_table$target_label <- factor(result_table$target_label, levels = rev(subclusters))
p <- ggplot(result_table, aes(log2_OR_PostNR_PostR, target_label, colour = enriched)) +
  geom_vline(xintercept = 0, linewidth = 0.45, colour = "grey35") +
  geom_segment(aes(x = 0, xend = log2_OR_PostNR_PostR, yend = target_label),
    linewidth = 0.8, alpha = 0.65
  ) +
  geom_point(aes(size = -log10(pmax(fisher_p_value_two_sided, .Machine$double.xmin))),
    alpha = 0.95
  ) +
  scale_colour_manual(values = c(PostR = "#7192AB", PostNR = "#CD4A36")) +
  labs(x = "log2 OR (PostNR / PostR)", y = NULL, size = "-log10(Fisher P)") +
  theme_classic(base_family = "Arial") +
  theme(panel.border = element_rect(fill = NA, colour = "black"))
ggsave(file.path(output_dir, "fisher_enrichment.pdf"), p, width = 8.5, height = 5)
write.csv(result_table, file.path(output_dir, "fisher_enrichment.csv"), row.names = FALSE)
