
set.seed(42)

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(ggsci)
})

BASE            <- here::here()
OUT_TAB         <- file.path(BASE, "DGE_GSEA")
OUT_PLT         <- file.path(BASE, "plots")
SE_PATH <- file.path(BASE, "data_new/TCGA_LIHC/DGE_GSEA/lihc_se.rds")
dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PLT, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(SE_PATH)) {
  stop("Cached SE not found at ", SE_PATH,
       " -- per task scope, no new GDC download is performed. Stopping.")
}

message("Loading cached TCGA-LIHC SE...")
se <- readRDS(SE_PATH)
message(sprintf("SE: %d genes x %d samples", nrow(se), ncol(se)))

se <- se[, se$sample_type %in% c("Primary Tumor", "Solid Tissue Normal")]
message(sprintf("Primary Tumor + Solid Tissue Normal samples: %d", ncol(se)))
message(sprintf("  Primary Tumor: %d | Solid Tissue Normal: %d",
                sum(se$sample_type == "Primary Tumor"),
                sum(se$sample_type == "Solid Tissue Normal")))

# ── Gene expression extraction ────────────────────────────────────────────────
genes_of_interest <- c("ITIH4", "ITIH1", "ITIH2", "ITIH5")
gene_map <- as.data.frame(rowData(se)[, c("gene_id", "gene_name")],
                          stringsAsFactors = FALSE)

missing_genes <- setdiff(genes_of_interest, gene_map$gene_name)
if (length(missing_genes) > 0) {
  message("WARNING - genes not found in SE, skipped: ", paste(missing_genes, collapse = ", "))
}
genes_present <- intersect(genes_of_interest, gene_map$gene_name)
if (!"ITIH4" %in% genes_present) stop("ITIH4 not found in SE -- cannot proceed.")

tpm_mat <- assay(se, "tpm_unstrand")

expr_list <- lapply(genes_present, function(g) {
  ensg <- gene_map$gene_id[gene_map$gene_name == g][1]
  as.numeric(log2(tpm_mat[ensg, ] + 1))
})
names(expr_list) <- genes_present

cd <- as.data.frame(colData(se)) %>%
  tibble::rownames_to_column("colname") %>%
  dplyr::mutate(patient12 = substr(patient, 1, 12))

expr_df <- as.data.frame(expr_list)
expr_df$colname <- colnames(se)
expr_df <- expr_df %>%
  dplyr::left_join(cd %>% dplyr::select(colname, patient12, sample_type), by = "colname")

# One sample per patient per sample_type (avoid pseudoreplication from multiple vials)
expr_dedup <- expr_df %>%
  dplyr::group_by(patient12, sample_type) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

message(sprintf("Deduplicated (1 sample/patient/type): Tumor=%d, Normal=%d",
                sum(expr_dedup$sample_type == "Primary Tumor"),
                sum(expr_dedup$sample_type == "Solid Tissue Normal")))

# ── Unpaired Wilcoxon rank-sum, all genes ─────────────────────────────────────
unpaired_res <- lapply(genes_present, function(g) {
  vals_t <- expr_dedup %>% dplyr::filter(sample_type == "Primary Tumor") %>% dplyr::pull(!!sym(g))
  vals_n <- expr_dedup %>% dplyr::filter(sample_type == "Solid Tissue Normal") %>% dplyr::pull(!!sym(g))
  wt <- wilcox.test(vals_t, vals_n, exact = FALSE)
  tibble(
    gene            = g,
    n_tumor         = length(vals_t),
    n_normal        = length(vals_n),
    median_tumor    = median(vals_t),
    median_normal   = median(vals_n),
    log2fc_median   = median(vals_t) - median(vals_n),
    p_unpaired      = wt$p.value
  )
}) %>% bind_rows() %>%
  dplyr::mutate(fdr_unpaired = p.adjust(p_unpaired, method = "BH"))

# ── Paired subset (same patient, Tumor + Normal both present) ────────────────
patients_tumor  <- expr_dedup %>% dplyr::filter(sample_type == "Primary Tumor") %>% dplyr::pull(patient12)
patients_normal <- expr_dedup %>% dplyr::filter(sample_type == "Solid Tissue Normal") %>% dplyr::pull(patient12)
paired_patients <- intersect(patients_tumor, patients_normal)
message(sprintf("Paired patients (Tumor + Normal both present): %d", length(paired_patients)))

has_pairs <- length(paired_patients) >= 5
if (has_pairs) {
  paired_df <- expr_dedup %>% dplyr::filter(patient12 %in% paired_patients)

  paired_res <- lapply(genes_present, function(g) {
    wide <- paired_df %>%
      dplyr::select(patient12, sample_type, value = !!sym(g)) %>%
      tidyr::pivot_wider(names_from = sample_type, values_from = value)
    wt <- wilcox.test(wide[["Primary Tumor"]], wide[["Solid Tissue Normal"]],
                       paired = TRUE, exact = FALSE)
    tibble(
      gene              = g,
      n_pairs           = nrow(wide),
      median_diff_paired = median(wide[["Primary Tumor"]] - wide[["Solid Tissue Normal"]]),
      p_paired          = wt$p.value
    )
  }) %>% bind_rows() %>%
    dplyr::mutate(fdr_paired = p.adjust(p_paired, method = "BH"))
} else {
  message("Fewer than 5 paired patients -- skipping paired test/plot.")
  paired_res <- tibble(gene = genes_present, n_pairs = NA_integer_,
                       median_diff_paired = NA_real_, p_paired = NA_real_,
                       fdr_paired = NA_real_)
}

# ── Combine + save ─────────────────────────────────────────────────────────────
res_final <- unpaired_res %>%
  dplyr::left_join(paired_res, by = "gene") %>%
  dplyr::arrange(gene != "ITIH4")  # ITIH4 first, then ITIH1/ITIH2/ITIH5

write_csv(res_final, file.path(OUT_TAB, "LIHC_ITIH4_quickcheck_tumor_vs_normal.csv"))
message("Saved: LIHC_ITIH4_quickcheck_tumor_vs_normal.csv")
print(res_final)

# ── Plot 1 — ITIH4 boxplot, all samples (unpaired) ────────────────────────────
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) sprintf("p = %.2e", p) else sprintf("p = %.3f", p)
}

itih4_p_unpaired <- res_final$p_unpaired[res_final$gene == "ITIH4"]

plot_df <- expr_dedup %>%
  dplyr::select(patient12, sample_type, ITIH4) %>%
  dplyr::mutate(sample_type = factor(sample_type,
                                     levels = c("Solid Tissue Normal", "Primary Tumor"),
                                     labels = c("Normal", "Tumor")))

p_box <- ggplot(plot_df, aes(x = sample_type, y = ITIH4, fill = sample_type)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.08, size = 0.9, alpha = 0.4, colour = "grey30") +
  ggsci::scale_fill_nejm() +
  annotate("text", x = 1.5, y = max(plot_df$ITIH4, na.rm = TRUE) * 1.03,
           label = fmt_p(itih4_p_unpaired), size = 3.8, hjust = 0.5) +
  labs(
    title    = "ITIH4 Expression — TCGA-LIHC Tumor vs. Normal",
    subtitle = sprintf("N=%d Tumor, N=%d Normal | Wilcoxon rank-sum (unpaired)",
                       sum(plot_df$sample_type == "Tumor"),
                       sum(plot_df$sample_type == "Normal")),
    x = NULL, y = "ITIH4 mRNA [log2(TPM+1)]"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

ggsave(file.path(OUT_PLT, "LIHC_ITIH4_quickcheck_boxplot.pdf"), p_box, width = 6, height = 6, dpi = 300)
ggsave(file.path(OUT_PLT, "LIHC_ITIH4_quickcheck_boxplot.png"), p_box, width = 6, height = 6, dpi = 300)
message("Saved: LIHC_ITIH4_quickcheck_boxplot.pdf/.png")

# ── Plot 2 — ITIH4 paired boxplot with patient lines (if pairs available) ────
if (has_pairs) {
  itih4_p_paired <- res_final$p_paired[res_final$gene == "ITIH4"]

  wide_itih4 <- paired_df %>%
    dplyr::select(patient12, sample_type, ITIH4) %>%
    tidyr::pivot_wider(names_from = sample_type, values_from = ITIH4) %>%
    dplyr::rename(Normal = `Solid Tissue Normal`, Tumor = `Primary Tumor`)

  long_itih4 <- wide_itih4 %>%
    tidyr::pivot_longer(cols = c(Normal, Tumor), names_to = "tissue", values_to = "value")
  long_itih4$tissue <- factor(long_itih4$tissue, levels = c("Normal", "Tumor"))

  p_paired <- ggplot(long_itih4, aes(x = tissue, y = value, fill = tissue)) +
    geom_segment(data = wide_itih4,
                 aes(x = "Normal", xend = "Tumor", y = Normal, yend = Tumor),
                 inherit.aes = FALSE, colour = "grey70", alpha = 0.4, linewidth = 0.3) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.4) +
    geom_jitter(aes(colour = tissue), width = 0.08, size = 0.9, alpha = 0.5) +
    ggsci::scale_fill_nejm(guide = "none") +
    ggsci::scale_color_nejm(guide = "none") +
    annotate("text", x = 1.5, y = max(long_itih4$value, na.rm = TRUE) * 1.03,
             label = fmt_p(itih4_p_paired), size = 3.8, hjust = 0.5) +
    labs(
      title    = "ITIH4 Expression — TCGA-LIHC Paired Tumor vs. Normal",
      subtitle = sprintf("N=%d paired patients | Wilcoxon signed-rank", nrow(wide_itih4)),
      x = NULL, y = "ITIH4 mRNA [log2(TPM+1)]"
    ) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

  ggsave(file.path(OUT_PLT, "LIHC_ITIH4_quickcheck_paired_boxplot.pdf"), p_paired, width = 6, height = 6, dpi = 300)
  ggsave(file.path(OUT_PLT, "LIHC_ITIH4_quickcheck_paired_boxplot.png"), p_paired, width = 6, height = 6, dpi = 300)
  message("Saved: LIHC_ITIH4_quickcheck_paired_boxplot.pdf/.png")
}

message("\nLIHC_11 complete.")
