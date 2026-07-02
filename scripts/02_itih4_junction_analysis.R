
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

# ── Step 1: recount3 project discovery + junction-level RSE ──────────────────
message("Querying recount3::available_projects() for TCGA-LIHC...")
all_projects <- recount3::available_projects()
proj_matches <- all_projects[all_projects$project == "LIHC" &
                             all_projects$file_source == "tcga", ]
if (nrow(proj_matches) == 0) {
  stop(
    "BLOCKED: no matching TCGA-LIHC project found via recount3::available_projects() ",
    "(filter project=='LIHC' & file_source=='tcga'). Available file_source values: ",
    paste(unique(all_projects$file_source), collapse = ", "),
    " -- schema may differ from expectation. Stopping per task instructions."
  )
}
proj_info <- proj_matches[1, ]
message(sprintf("Using recount3 project: %s | organism: %s | file_source: %s",
                proj_info$project, proj_info$organism, proj_info$file_source))

message("Building junction-level RangedSummarizedExperiment (type='jxn')...")
rse_jxn <- recount3::create_rse(proj_info, type = "jxn")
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

# ── Step 2: sample metadata (dynamic column discovery, schema may vary) ──────
cd <- as.data.frame(SummarizedExperiment::colData(rse_jxn))

find_column <- function(df, exact_candidates, regex_fallback) {
  hit <- intersect(exact_candidates, colnames(df))
  if (length(hit) >= 1) return(hit[1])
  hit2 <- grep(regex_fallback, colnames(df), ignore.case = TRUE, value = TRUE)
  if (length(hit2) >= 1) return(hit2[1])
  NA_character_
}

barcode_col <- find_column(cd,
  c("tcga.tcga_barcode", "tcga.gdc_cases.samples.portions.analytes.aliquots.submitter_id"),
  "tcga_barcode|barcode")
sampletype_col <- find_column(cd,
  c("tcga.cgc_sample_sample_type", "tcga.gdc_cases.samples.sample_type"),
  "sample_type")

if (is.na(barcode_col) || is.na(sampletype_col)) {
  stop(
    "BLOCKED: could not locate expected TCGA barcode / sample_type columns in ",
    "recount3 colData(rse_jxn) via known names or regex fallback. Available ",
    "columns (", ncol(cd), " total): ", paste(colnames(cd), collapse = ", "),
    " -- metadata schema deviates from expectation. Stopping per task instructions."
  )
}
message(sprintf("Using barcode column: %s | sample_type column: %s", barcode_col, sampletype_col))

meta <- tibble(
  colname     = colnames(rse_jxn),
  barcode     = as.character(cd[[barcode_col]]),
  sample_type = as.character(cd[[sampletype_col]])
) %>%
  dplyr::mutate(patient12 = substr(barcode, 1, 12))

message("sample_type value counts (raw, before filtering):")
print(table(meta$sample_type, useNA = "ifany"))

meta <- meta %>% dplyr::filter(sample_type %in% c("Primary Tumor", "Solid Tissue Normal"))
message(sprintf("Restricted to Primary Tumor + Solid Tissue Normal: %d samples", nrow(meta)))
if (nrow(meta) == 0) {
  stop(
    "BLOCKED: 0 samples remain after filtering sample_type %in% c('Primary Tumor', ",
    "'Solid Tissue Normal') -- exact string match failed, sample_type values likely ",
    "differ from the GDC-style strings this project relies on (see printed table above). ",
    "Stopping per task instructions."
  )
}

# ── Step 3: locus filter + target-junction matching ──────────────────────────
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
  stop(
    "BLOCKED: no junctions found at the ITIH4 locus in the recount3 jxn RSE -- ",
    "check chromosome naming convention (seqnames sample: ",
    paste(head(unique(as.character(GenomicRanges::seqnames(gr)))), collapse = ", "),
    ") or locus coordinates. Stopping per task instructions."
  )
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

# ── Step 4: skip-ratio + dedup (1 sample per patient per sample_type) ────────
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
  dplyr::group_by(patient12, sample_type) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

message(sprintf("Deduplicated (1 sample/patient/type): Tumor=%d, Normal=%d",
                sum(per_sample_dedup$sample_type == "Primary Tumor"),
                sum(per_sample_dedup$sample_type == "Solid Tissue Normal")))

write_csv(per_sample_dedup, file.path(OUT_TAB, "LIHC_ITIH4_junction_per_sample.csv"))
message("Saved: LIHC_ITIH4_junction_per_sample.csv")

# ── Step 5: statistics ────────────────────────────────────────────────────────
tumor_df  <- per_sample_dedup %>% dplyr::filter(sample_type == "Primary Tumor")
normal_df <- per_sample_dedup %>% dplyr::filter(sample_type == "Solid Tissue Normal")

ct <- matrix(c(
  sum(tumor_df$skip_detected, na.rm = TRUE),  sum(!tumor_df$skip_detected, na.rm = TRUE),
  sum(normal_df$skip_detected, na.rm = TRUE), sum(!normal_df$skip_detected, na.rm = TRUE)
), nrow = 2, byrow = TRUE, dimnames = list(c("Tumor", "Normal"), c("Detected", "NotDetected")))
fisher_res <- fisher.test(ct)

wt_unpaired <- wilcox.test(tumor_df$skip_ratio, normal_df$skip_ratio, exact = FALSE)

paired_patients <- intersect(tumor_df$patient12, normal_df$patient12)
has_pairs <- length(paired_patients) >= 5
if (has_pairs) {
  paired_wide <- per_sample_dedup %>%
    dplyr::filter(patient12 %in% paired_patients) %>%
    dplyr::select(patient12, sample_type, skip_ratio) %>%
    tidyr::pivot_wider(names_from = sample_type, values_from = skip_ratio)
  wt_paired <- wilcox.test(paired_wide[["Primary Tumor"]], paired_wide[["Solid Tissue Normal"]],
                           paired = TRUE, exact = FALSE)
} else {
  message("Fewer than 5 paired patients -- skipping paired test.")
  wt_paired <- list(p.value = NA_real_)
  paired_wide <- tibble()
}

summary_stats <- tibble(
  test = c("fisher_detection", "wilcoxon_skip_ratio_unpaired", "wilcoxon_skip_ratio_paired"),
  n_tumor = c(nrow(tumor_df), sum(!is.na(tumor_df$skip_ratio)), length(paired_patients)),
  n_normal = c(nrow(normal_df), sum(!is.na(normal_df$skip_ratio)), length(paired_patients)),
  pct_detected_tumor = c(100 * mean(tumor_df$skip_detected, na.rm = TRUE), NA, NA),
  pct_detected_normal = c(100 * mean(normal_df$skip_detected, na.rm = TRUE), NA, NA),
  median_skip_ratio_tumor = c(NA, median(tumor_df$skip_ratio, na.rm = TRUE), median(paired_wide[["Primary Tumor"]], na.rm = TRUE)),
  median_skip_ratio_normal = c(NA, median(normal_df$skip_ratio, na.rm = TRUE), median(paired_wide[["Solid Tissue Normal"]], na.rm = TRUE)),
  odds_ratio = c(unname(fisher_res$estimate), NA, NA),
  statistic = c(NA, unname(wt_unpaired$statistic), if (has_pairs) unname(wt_paired$statistic) else NA),
  p_value = c(fisher_res$p.value, wt_unpaired$p.value, wt_paired$p.value)
)

write_csv(summary_stats, file.path(OUT_TAB, "LIHC_ITIH4_junction_summary_stats.csv"))
message("Saved: LIHC_ITIH4_junction_summary_stats.csv")
print(summary_stats)

# ── Step 6: plots ──────────────────────────────────────────────────────────────
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) sprintf("p = %.2e", p) else sprintf("p = %.3f", p)
}

plot_df <- per_sample_dedup %>%
  dplyr::mutate(sample_type = factor(sample_type,
                                     levels = c("Solid Tissue Normal", "Primary Tumor"),
                                     labels = c("Normal", "Tumor")))

p_box <- ggplot(plot_df, aes(x = sample_type, y = skip_ratio, fill = sample_type)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  geom_jitter(width = 0.08, size = 0.9, alpha = 0.4, colour = "grey30") +
  ggsci::scale_fill_nejm() +
  annotate("text", x = 1.5, y = max(plot_df$skip_ratio, na.rm = TRUE) * 1.05,
           label = fmt_p(wt_unpaired$p.value), size = 3.8, hjust = 0.5) +
  labs(
    title    = "ITIH4 Exon-Skip Junction Ratio — TCGA-LIHC Tumor vs. Normal",
    subtitle = sprintf("N=%d Tumor, N=%d Normal | Wilcoxon rank-sum (unpaired) | recount3/Monorail junctions",
                       sum(!is.na(tumor_df$skip_ratio)), sum(!is.na(normal_df$skip_ratio))),
    x = NULL, y = "Skip ratio = skip / (skip + mean[canonical A,B,C])"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

ggsave(file.path(OUT_PLT, "LIHC_ITIH4_junction_skip_ratio_boxplot.pdf"), p_box, width = 6, height = 6, dpi = 300)
ggsave(file.path(OUT_PLT, "LIHC_ITIH4_junction_skip_ratio_boxplot.png"), p_box, width = 6, height = 6, dpi = 300)
message("Saved: LIHC_ITIH4_junction_skip_ratio_boxplot.pdf/.png")

detect_df <- tibble(
  sample_type = factor(c("Normal", "Tumor"), levels = c("Normal", "Tumor")),
  pct_detected = c(100 * mean(normal_df$skip_detected, na.rm = TRUE),
                   100 * mean(tumor_df$skip_detected, na.rm = TRUE)),
  n = c(nrow(normal_df), nrow(tumor_df))
)

p_bar <- ggplot(detect_df, aes(x = sample_type, y = pct_detected, fill = sample_type)) +
  geom_col(width = 0.5, alpha = 0.85) +
  geom_text(aes(label = sprintf("%.1f%%\n(N=%d)", pct_detected, n)), vjust = -0.3, size = 3.6) +
  ggsci::scale_fill_nejm() +
  annotate("text", x = 1.5, y = max(detect_df$pct_detected) * 1.15,
           label = fmt_p(fisher_res$p.value), size = 3.8, hjust = 0.5) +
  labs(
    title    = "ITIH4 Skip-Junction Detection Rate — TCGA-LIHC",
    subtitle = "Fisher's exact test, >=1 unique read = detected | recount3/Monorail junctions",
    x = NULL, y = "Samples with skip junction detected (%)"
  ) +
  ylim(0, max(detect_df$pct_detected) * 1.3) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

ggsave(file.path(OUT_PLT, "LIHC_ITIH4_junction_detection_barplot.pdf"), p_bar, width = 6, height = 6, dpi = 300)
ggsave(file.path(OUT_PLT, "LIHC_ITIH4_junction_detection_barplot.png"), p_bar, width = 6, height = 6, dpi = 300)
message("Saved: LIHC_ITIH4_junction_detection_barplot.pdf/.png")

message("\nLIHC_12 complete.")
