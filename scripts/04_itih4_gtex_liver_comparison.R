
set.seed(42)

suppressPackageStartupMessages({
  library(recount3)
  library(SummarizedExperiment)
  library(GenomicRanges)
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
LIHC_JXN_CSV <- file.path(BASE, "DGE_GSEA/LIHC_ITIH4_junction_per_sample.csv")
dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PLT, recursive = TRUE, showWarnings = FALSE)

LOCUS_CHR   <- "3"
LOCUS_START <- 52812000
LOCUS_END   <- 52831000
MATCH_TOL   <- 3L

JUNCTIONS <- tribble(
  ~junction_id,  ~type,       ~start,    ~end,
  "canonical_A", "canonical", 52819519L, 52819753L,
  "canonical_B", "canonical", 52819793L, 52819939L,
  "canonical_C", "canonical", 52819991L, 52820290L,
  "skip",        "skip",      52819519L, 52820290L
)

# ── Step 1: recount3 GTEx-Liver project discovery + junction-level RSE ───────
message("Querying recount3::available_projects() for GTEx-Liver...")
all_projects <- recount3::available_projects()
gtex_matches <- all_projects[all_projects$project == "LIVER" &
                             all_projects$file_source == "gtex", ]
if (nrow(gtex_matches) == 0) {
  stop(
    "BLOCKED: no matching GTEx-Liver project found via recount3::available_projects() ",
    "(filter project=='LIVER' & file_source=='gtex'). Available gtex project values: ",
    paste(unique(all_projects$project[all_projects$file_source == "gtex"]), collapse = ", "),
    " -- schema may differ from expectation. Stopping per task instructions."
  )
}
gtex_liver_info <- gtex_matches[1, ]
message(sprintf("Using recount3 project: %s | organism: %s | file_source: %s | n_samples: %d",
                gtex_liver_info$project, gtex_liver_info$organism, gtex_liver_info$file_source,
                gtex_liver_info$n_samples))

message("Building GTEx-Liver junction-level RangedSummarizedExperiment (type='jxn')...")
rse_jxn <- recount3::create_rse(gtex_liver_info, type = "jxn")
message(sprintf("RSE dimensions: %d junctions x %d samples", nrow(rse_jxn), ncol(rse_jxn)))

assay_names <- SummarizedExperiment::assayNames(rse_jxn)
message("Available assays: ", paste(assay_names, collapse = ", "))
unique_assay_name <- assay_names[grepl("unique", assay_names, ignore.case = TRUE)]
counts_assay_name  <- if (length(unique_assay_name) >= 1) unique_assay_name[1] else assay_names[1]
message(sprintf("Using assay for 'unique_reads': %s", counts_assay_name))
unique_counts_mat <- SummarizedExperiment::assay(rse_jxn, counts_assay_name)

multi_assay_name <- assay_names[grepl("all|multi", assay_names, ignore.case = TRUE) &
                                !grepl("unique", assay_names, ignore.case = TRUE)]
has_multi_assay <- length(multi_assay_name) >= 1
if (has_multi_assay) {
  message(sprintf("Using assay for 'multi_reads': %s", multi_assay_name[1]))
  multi_counts_mat <- SummarizedExperiment::assay(rse_jxn, multi_assay_name[1])
} else {
  message("No distinct ALL/multi-mapped-reads assay found in recount3 jxn RSE -- multi_reads columns will be NA.")
  multi_counts_mat <- NULL
}

# ── Step 2: sample metadata ───────────────────────────────────────────────────
cd <- as.data.frame(SummarizedExperiment::colData(rse_jxn))
meta <- tibble(
  colname = colnames(rse_jxn),
  sampid  = as.character(cd$gtex.sampid),
  subjid  = as.character(cd$gtex.subjid),
  smts    = as.character(cd$gtex.smts),
  smtsd   = as.character(cd$gtex.smtsd)
)
message(sprintf("GTEx-Liver samples: %d | unique subjects: %d", nrow(meta), length(unique(meta$subjid))))

# ── Step 3: locus filter + target-junction matching (same logic as LIHC_12) ──
gr <- SummarizedExperiment::rowRanges(rse_jxn)
chrom_norm <- sub("^chr", "", as.character(GenomicRanges::seqnames(gr)))

locus_idx <- which(chrom_norm == LOCUS_CHR &
                   GenomicRanges::strand(gr) %in% c("-", "*") &
                   GenomicRanges::start(gr) <= LOCUS_END &
                   GenomicRanges::end(gr) >= LOCUS_START)
if (length(locus_idx) == 0) {
  message("No minus-strand junctions found at ITIH4 locus -- retrying without strand filter...")
  locus_idx <- which(chrom_norm == LOCUS_CHR &
                     GenomicRanges::start(gr) <= LOCUS_END &
                     GenomicRanges::end(gr) >= LOCUS_START)
}
message(sprintf("Junctions at ITIH4 locus (chr%s:%d-%d): %d", LOCUS_CHR, LOCUS_START, LOCUS_END, length(locus_idx)))
if (length(locus_idx) == 0) {
  stop("BLOCKED: no junctions found at the ITIH4 locus in the GTEx-Liver jxn RSE. Stopping per task instructions.")
}

locus_gr            <- gr[locus_idx]
locus_unique_counts <- unique_counts_mat[locus_idx, , drop = FALSE]
locus_multi_counts  <- if (!is.null(multi_counts_mat)) multi_counts_mat[locus_idx, , drop = FALSE] else NULL

match_junction_gr <- function(target_start, target_end, gr_starts, gr_ends, tol = MATCH_TOL) {
  exact_idx <- which(gr_starts == target_start & gr_ends == target_end)
  if (length(exact_idx) >= 1) return(list(idx = exact_idx, match_type = "exact"))
  d <- abs(gr_starts - target_start) + abs(gr_ends - target_end)
  cand <- which(abs(gr_starts - target_start) <= tol & abs(gr_ends - target_end) <= tol)
  if (length(cand) >= 1) {
    best <- cand[which.min(d[cand])]
    return(list(idx = best, match_type = "near"))
  }
  list(idx = integer(0), match_type = "none")
}

extract_readcounts <- function(counts_mat, idx, n_samples) {
  if (is.null(counts_mat) || length(idx) == 0) return(rep(NA_integer_, n_samples))
  if (length(idx) == 1) return(as.integer(counts_mat[idx, ]))
  as.integer(colSums(counts_mat[idx, , drop = FALSE]))
}

gr_starts <- GenomicRanges::start(locus_gr)
gr_ends   <- GenomicRanges::end(locus_gr)
n_samples <- ncol(rse_jxn)

per_junction_data <- lapply(seq_len(nrow(JUNCTIONS)), function(i) {
  jid <- JUNCTIONS$junction_id[i]
  m <- match_junction_gr(JUNCTIONS$start[i], JUNCTIONS$end[i], gr_starts, gr_ends)
  message(sprintf("  %s (chr%s:%d-%d): match_type=%s, %d matched row(s)",
                  jid, LOCUS_CHR, JUNCTIONS$start[i], JUNCTIONS$end[i], m$match_type, length(m$idx)))
  unique_reads <- if (length(m$idx) == 0) rep(0L, n_samples) else extract_readcounts(locus_unique_counts, m$idx, n_samples)
  multi_reads  <- if (length(m$idx) == 0) rep(NA_integer_, n_samples) else extract_readcounts(locus_multi_counts, m$idx, n_samples)
  list(junction_id = jid, unique_reads = unique_reads, multi_reads = multi_reads,
       match_type = if (length(m$idx) == 0) "none" else m$match_type)
})
names(per_junction_data) <- JUNCTIONS$junction_id

per_sample <- meta
for (jd in per_junction_data) {
  per_sample[[paste0("unique_reads_", jd$junction_id)]] <- jd$unique_reads[match(per_sample$colname, colnames(rse_jxn))]
  per_sample[[paste0("multi_reads_", jd$junction_id)]]  <- jd$multi_reads[match(per_sample$colname, colnames(rse_jxn))]
  per_sample[[paste0(jd$junction_id, "_match")]]        <- jd$match_type
}

# ── Step 4: skip-ratio + dedup (1 sample per subject) ─────────────────────────
per_sample <- per_sample %>%
  dplyr::mutate(
    canonical_mean_unique = rowMeans(dplyr::select(., unique_reads_canonical_A, unique_reads_canonical_B, unique_reads_canonical_C)),
    skip_ratio = dplyr::if_else(
      unique_reads_skip + canonical_mean_unique == 0, NA_real_,
      unique_reads_skip / (unique_reads_skip + canonical_mean_unique)
    ),
    skip_detected = unique_reads_skip >= 1
  )

per_sample_dedup <- per_sample %>%
  dplyr::group_by(subjid) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

message(sprintf("Deduplicated (1 sample/subject): N=%d", nrow(per_sample_dedup)))

write_csv(per_sample_dedup, file.path(OUT_TAB, "GTEx_ITIH4_junction_per_sample.csv"))
message("Saved: GTEx_ITIH4_junction_per_sample.csv")

# ── Step 5: GTEx-Liver vs. TCGA-LIHC Normal / Tumor skip_ratio comparison ────
if (!file.exists(LIHC_JXN_CSV)) {
  stop("BLOCKED: TCGA-LIHC junction per-sample CSV not found at ", LIHC_JXN_CSV,
       " -- run LIHC_12 first. Stopping.")
}
lihc_df <- read_csv(LIHC_JXN_CSV, show_col_types = FALSE)

gtex_ratio  <- per_sample_dedup$skip_ratio
tcga_normal <- lihc_df$skip_ratio[lihc_df$sample_type == "Solid Tissue Normal"]
tcga_tumor  <- lihc_df$skip_ratio[lihc_df$sample_type == "Primary Tumor"]

wt_vs_normal <- wilcox.test(gtex_ratio, tcga_normal, exact = FALSE)
wt_vs_tumor  <- wilcox.test(gtex_ratio, tcga_tumor, exact = FALSE)

comparison_df <- tibble(
  comparison = c("GTEx_Liver_vs_TCGA_Normal", "GTEx_Liver_vs_TCGA_Tumor"),
  n_group1   = c(sum(!is.na(gtex_ratio)), sum(!is.na(gtex_ratio))),
  n_group2   = c(sum(!is.na(tcga_normal)), sum(!is.na(tcga_tumor))),
  median_group1 = c(median(gtex_ratio, na.rm = TRUE), median(gtex_ratio, na.rm = TRUE)),
  median_group2 = c(median(tcga_normal, na.rm = TRUE), median(tcga_tumor, na.rm = TRUE)),
  statistic  = c(unname(wt_vs_normal$statistic), unname(wt_vs_tumor$statistic)),
  p_value    = c(wt_vs_normal$p.value, wt_vs_tumor$p.value)
)

write_csv(comparison_df, file.path(OUT_TAB, "GTEx_vs_TCGA_ITIH4_skipratio_comparison.csv"))
message("Saved: GTEx_vs_TCGA_ITIH4_skipratio_comparison.csv")
print(comparison_df)

# ── Step 6: boxplot GTEx-Liver vs. TCGA-Normal vs. TCGA-Tumor ────────────────
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) sprintf("p = %.2e", p) else sprintf("p = %.3f", p)
}

box_df <- bind_rows(
  tibble(group = "GTEx Liver (healthy)", skip_ratio = gtex_ratio),
  tibble(group = "TCGA-LIHC Normal (tumor-adjacent)", skip_ratio = tcga_normal),
  tibble(group = "TCGA-LIHC Tumor", skip_ratio = tcga_tumor)
) %>%
  dplyr::mutate(group = factor(group, levels = c("GTEx Liver (healthy)",
                                                  "TCGA-LIHC Normal (tumor-adjacent)",
                                                  "TCGA-LIHC Tumor")))

y_max <- max(box_df$skip_ratio, na.rm = TRUE)
p_box <- ggplot(box_df, aes(x = group, y = skip_ratio, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.08, size = 0.9, alpha = 0.35, colour = "grey30") +
  ggsci::scale_fill_nejm() +
  annotate("text", x = 1.5, y = y_max * 1.05, label = fmt_p(wt_vs_normal$p.value), size = 3.6) +
  annotate("text", x = 2.5, y = y_max * 1.12, label = fmt_p(wt_vs_tumor$p.value), size = 3.6) +
  labs(
    title    = "ITIH4 Exon-Skip Junction Ratio — GTEx-Liver vs. TCGA-LIHC",
    subtitle = sprintf("N=%d GTEx-Liver, N=%d TCGA-Normal, N=%d TCGA-Tumor | Wilcoxon rank-sum (unpaired) | recount3/Monorail junctions",
                       sum(!is.na(gtex_ratio)), sum(!is.na(tcga_normal)), sum(!is.na(tcga_tumor))),
    x = NULL, y = "Skip ratio = skip / (skip + mean[canonical A,B,C])"
  ) +
  ylim(0, y_max * 1.2) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        axis.text.x = element_text(angle = 15, hjust = 1))

ggsave(file.path(OUT_PLT, "GTEx_vs_TCGA_skipratio_boxplot.pdf"), p_box, width = 9, height = 6, dpi = 300)
ggsave(file.path(OUT_PLT, "GTEx_vs_TCGA_skipratio_boxplot.png"), p_box, width = 9, height = 6, dpi = 300)
message("Saved: GTEx_vs_TCGA_skipratio_boxplot.pdf/.png")

# ── Step 7: ITIH4 expression across GTEx tissues (descriptive check) ─────────
COMPARISON_TISSUES <- c("LIVER", "BLOOD", "KIDNEY", "PANCREAS", "COLON")
message("\nRetrieving ITIH4 gene-level expression across GTEx tissues: ",
       paste(COMPARISON_TISSUES, collapse = ", "))

get_itih4_expr <- function(tissue_project) {
  proj_row <- all_projects[all_projects$project == tissue_project & all_projects$file_source == "gtex", ][1, ]
  message(sprintf("  %s: building gene-level RSE (n_samples=%d)...", tissue_project, proj_row$n_samples))
  rse_g <- recount3::create_rse(proj_row, type = "gene")
  ensg_itih4 <- SummarizedExperiment::rowData(rse_g)$gene_id[SummarizedExperiment::rowData(rse_g)$gene_name == "ITIH4"][1]
  if (is.na(ensg_itih4)) {
    message("    WARNING - ITIH4 not found in annotation for ", tissue_project, ", skipping.")
    return(tibble())
  }
  SummarizedExperiment::assay(rse_g, "counts") <- recount3::transform_counts(rse_g, by = "auc")
  bp_length <- SummarizedExperiment::rowData(rse_g)$bp_length
  reads_per_base <- SummarizedExperiment::assay(rse_g, "counts") / bp_length
  tpm_mat <- t(t(reads_per_base) / colSums(reads_per_base)) * 1e6
  rownames(tpm_mat) <- rownames(rse_g)
  log2tpm <- as.numeric(log2(tpm_mat[ensg_itih4, ] + 1))
  cd_g <- as.data.frame(SummarizedExperiment::colData(rse_g))
  tibble(
    tissue = tissue_project,
    sampid = as.character(cd_g$gtex.sampid),
    subjid = as.character(cd_g$gtex.subjid),
    smtsd  = as.character(cd_g$gtex.smtsd),
    log2_tpm1 = log2tpm
  ) %>%
    dplyr::group_by(subjid) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()
}

tissue_expr_df <- lapply(COMPARISON_TISSUES, get_itih4_expr) %>% bind_rows()

tissue_summary <- tissue_expr_df %>%
  dplyr::group_by(tissue) %>%
  dplyr::summarise(
    n = dplyr::n(),
    median_log2tpm1 = median(log2_tpm1, na.rm = TRUE),
    mean_log2tpm1   = mean(log2_tpm1, na.rm = TRUE),
    q25 = quantile(log2_tpm1, 0.25, na.rm = TRUE),
    q75 = quantile(log2_tpm1, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(median_log2tpm1))

write_csv(tissue_expr_df, file.path(OUT_TAB, "GTEx_ITIH4_expression_across_tissues.csv"))
message("Saved: GTEx_ITIH4_expression_across_tissues.csv")
print(tissue_summary)

# ── Step 8: tissue expression barplot ─────────────────────────────────────────
tissue_expr_df <- tissue_expr_df %>%
  dplyr::mutate(tissue = factor(tissue, levels = tissue_summary$tissue))

p_tissue <- ggplot(tissue_expr_df, aes(x = tissue, y = log2_tpm1, fill = tissue)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.1, size = 0.6, alpha = 0.2, colour = "grey30") +
  ggsci::scale_fill_nejm() +
  labs(
    title    = "ITIH4 Expression Across GTEx Tissues",
    subtitle = sprintf("Liver + %d comparison tissues (recount3/Monorail, N per tissue in table)",
                       length(COMPARISON_TISSUES) - 1),
    x = NULL, y = "ITIH4 mRNA [log2(TPM+1)]"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

ggsave(file.path(OUT_PLT, "GTEx_ITIH4_expression_tissue_barplot.pdf"), p_tissue, width = 7, height = 6, dpi = 300)
ggsave(file.path(OUT_PLT, "GTEx_ITIH4_expression_tissue_barplot.png"), p_tissue, width = 7, height = 6, dpi = 300)
message("Saved: GTEx_ITIH4_expression_tissue_barplot.pdf/.png")

message("\nLIHC_14 complete.")
