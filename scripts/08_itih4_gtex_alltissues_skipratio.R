
set.seed(42)

suppressPackageStartupMessages({
  library(recount3)
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

BASE            <- here::here()
OUT_TAB         <- file.path(BASE, "DGE_GSEA")
OUT_PLT         <- file.path(BASE, "plots")
CHECKPOINT_DIR  <- file.path(OUT_TAB, "checkpoints_persample")
dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PLT, recursive = TRUE, showWarnings = FALSE)
dir.create(CHECKPOINT_DIR, recursive = TRUE, showWarnings = FALSE)

LOCUS_CHR   <- "3"
LOCUS_START <- 52812000
LOCUS_END   <- 52831000
MATCH_TOL   <- 3L
RUNTIME_WARN_MIN <- 45

JUNCTIONS <- tribble(
  ~junction_id,  ~type,       ~start,    ~end,
  "canonical_A", "canonical", 52819519L, 52819753L,
  "canonical_B", "canonical", 52819793L, 52819939L,
  "canonical_C", "canonical", 52819991L, 52820290L,
  "skip",        "skip",      52819519L, 52820290L
)

# ── Step 1: shared helper functions (identical logic to LIHC_12/LIHC_14) ────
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

safe_median <- function(x) { xx <- x[!is.na(x)]; if (length(xx) == 0) return(NA_real_); stats::median(xx) }
safe_mean   <- function(x) { xx <- x[!is.na(x)]; if (length(xx) == 0) return(NA_real_); base::mean(xx) }
safe_iqr    <- function(x) { xx <- x[!is.na(x)]; if (length(xx) == 0) return(NA_real_); stats::IQR(xx) }

# ── Step 2: process a single GTEx tissue project ─────────────────────────────
process_tissue <- function(tissue, proj_row) {
  rse_jxn <- recount3::create_rse(proj_row, type = "jxn")
  n_total_samples <- ncol(rse_jxn)

  assay_names <- SummarizedExperiment::assayNames(rse_jxn)
  unique_assay_name <- assay_names[grepl("unique", assay_names, ignore.case = TRUE)]
  counts_assay_name  <- if (length(unique_assay_name) >= 1) unique_assay_name[1] else assay_names[1]
  unique_counts_mat <- SummarizedExperiment::assay(rse_jxn, counts_assay_name)

  multi_assay_name <- assay_names[grepl("all|multi", assay_names, ignore.case = TRUE) &
                                  !grepl("unique", assay_names, ignore.case = TRUE)]
  has_multi_assay <- length(multi_assay_name) >= 1
  multi_counts_mat <- if (has_multi_assay) SummarizedExperiment::assay(rse_jxn, multi_assay_name[1]) else NULL

  cd <- as.data.frame(SummarizedExperiment::colData(rse_jxn))
  meta <- tibble::tibble(
    colname = colnames(rse_jxn),
    sampid  = as.character(cd$gtex.sampid),
    subjid  = as.character(cd$gtex.subjid),
    smts    = as.character(cd$gtex.smts),
    smtsd   = as.character(cd$gtex.smtsd),
    tissue  = tissue
  )

  gr <- SummarizedExperiment::rowRanges(rse_jxn)
  chrom_norm <- sub("^chr", "", as.character(GenomicRanges::seqnames(gr)))

  locus_idx <- which(chrom_norm == LOCUS_CHR &
                     GenomicRanges::strand(gr) %in% c("-", "*") &
                     GenomicRanges::start(gr) <= LOCUS_END &
                     GenomicRanges::end(gr) >= LOCUS_START)
  if (length(locus_idx) == 0) {
    locus_idx <- which(chrom_norm == LOCUS_CHR &
                       GenomicRanges::start(gr) <= LOCUS_END &
                       GenomicRanges::end(gr) >= LOCUS_START)
  }

  if (length(locus_idx) == 0) {
    rm(rse_jxn, unique_counts_mat, multi_counts_mat); gc(verbose = FALSE)
    return(list(per_sample = tibble::tibble(), status = "no_locus_junctions",
               note = "No junctions found at the ITIH4 locus in this tissue's jxn RSE.",
               n_samples_raw = n_total_samples))
  }

  locus_gr            <- gr[locus_idx]
  locus_unique_counts <- unique_counts_mat[locus_idx, , drop = FALSE]
  locus_multi_counts  <- if (!is.null(multi_counts_mat)) multi_counts_mat[locus_idx, , drop = FALSE] else NULL

  gr_starts <- GenomicRanges::start(locus_gr)
  gr_ends   <- GenomicRanges::end(locus_gr)
  n_samples <- ncol(rse_jxn)

  per_junction_data <- lapply(seq_len(nrow(JUNCTIONS)), function(i) {
    jid <- JUNCTIONS$junction_id[i]
    m <- match_junction_gr(JUNCTIONS$start[i], JUNCTIONS$end[i], gr_starts, gr_ends)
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

  match_types <- vapply(per_junction_data, function(jd) jd$match_type, character(1))
  names(match_types) <- names(per_junction_data)
  n_valid_ratio <- sum(!is.na(per_sample_dedup$skip_ratio))

  status <- unname(dplyr::case_when(
    match_types["skip"] == "none" ~ "skip_junction_not_matched",
    any(match_types[c("canonical_A", "canonical_B", "canonical_C")] == "none") ~ "canonical_junction_missing_denominator_caveat",
    n_valid_ratio == 0 ~ "all_zero_reads",
    TRUE ~ "ok"
  ))
  note <- sprintf("match_types: canonical_A=%s, canonical_B=%s, canonical_C=%s, skip=%s",
                 match_types["canonical_A"], match_types["canonical_B"],
                 match_types["canonical_C"], match_types["skip"])

  rm(rse_jxn, unique_counts_mat, multi_counts_mat); gc(verbose = FALSE)

  list(per_sample = per_sample_dedup, status = status, note = note, n_samples_raw = n_total_samples)
}

# ── Step 3: discover all GTEx tissue projects in recount3 ────────────────────
message("Querying recount3::available_projects() for all GTEx tissue projects...")
all_projects <- recount3::available_projects()
gtex_projects <- all_projects %>%
  dplyr::filter(file_source == "gtex") %>%
  dplyr::distinct(project, .keep_all = TRUE) %>%
  dplyr::arrange(project)
n_tissues <- nrow(gtex_projects)
message(sprintf("Found %d GTEx tissue projects.", n_tissues))

# ── Step 4: loop over tissues, per-tissue checkpointing + resume support ────
results_list <- vector("list", n_tissues)
names(results_list) <- gtex_projects$project
loop_start_time <- Sys.time()
warned_runtime <- FALSE

for (i in seq_len(n_tissues)) {
  proj_row <- gtex_projects[i, ]
  tissue   <- proj_row$project
  checkpoint_file <- file.path(CHECKPOINT_DIR, paste0("GTEx_", tissue, "_persample.rds"))

  message(sprintf("[%d/%d] %s (n_samples=%d)...", i, n_tissues, tissue, proj_row$n_samples))

  if (file.exists(checkpoint_file)) {
    message("  Checkpoint found on disk -- loading, skipping re-download.")
    results_list[[tissue]] <- readRDS(checkpoint_file)
    next
  }

  iter_start <- Sys.time()
  res <- tryCatch({
    process_tissue(tissue, proj_row)
  }, error = function(e) {
    message(sprintf("  ERROR processing %s: %s", tissue, conditionMessage(e)))
    list(per_sample = tibble::tibble(), status = "error", note = conditionMessage(e),
        n_samples_raw = proj_row$n_samples)
  })

  results_list[[tissue]] <- res
  saveRDS(res, checkpoint_file)

  iter_elapsed  <- as.numeric(difftime(Sys.time(), iter_start, units = "secs"))
  total_elapsed <- as.numeric(difftime(Sys.time(), loop_start_time, units = "mins"))
  message(sprintf("  status=%s | %.1fs | cumulative runtime: %.1f min", res$status, iter_elapsed, total_elapsed))

  if (total_elapsed > RUNTIME_WARN_MIN && !warned_runtime) {
    message(sprintf("WARNING: cumulative runtime exceeds %d minutes -- consider interrupting and reporting back per task instructions.",
                    RUNTIME_WARN_MIN))
    warned_runtime <- TRUE
  }
}

message(sprintf("\nAll %d GTEx tissues processed (cumulative runtime: %.1f min).",
                n_tissues, as.numeric(difftime(Sys.time(), loop_start_time, units = "mins"))))

# ── Step 5: combine per-sample tables, write CSV ─────────────────────────────
all_persample <- dplyr::bind_rows(lapply(results_list, function(r) r$per_sample))
write_csv(all_persample, file.path(OUT_TAB, "GTEx_ITIH4_skipratio_alltissues_persample.csv"))
message(sprintf("Saved: GTEx_ITIH4_skipratio_alltissues_persample.csv (%d rows across %d tissues with locus coverage)",
                nrow(all_persample), dplyr::n_distinct(all_persample$tissue)))

# ── Step 6: per-tissue summary (ALL tissues retained, NA not silently dropped)
summary_df <- lapply(names(results_list), function(tissue) {
  r  <- results_list[[tissue]]
  ps <- r$per_sample
  n_samples <- if (nrow(ps) > 0) nrow(ps) else as.integer(r$n_samples_raw)
  n_skip_detected <- if (nrow(ps) > 0) sum(ps$skip_detected, na.rm = TRUE) else NA_integer_
  pct_skip_detected <- if (nrow(ps) > 0 && n_samples > 0) 100 * n_skip_detected / n_samples else NA_real_

  tibble::tibble(
    tissue                   = tissue,
    n_samples                = n_samples,
    n_samples_skip_detected  = n_skip_detected,
    pct_skip_detected        = pct_skip_detected,
    median_skip_ratio        = if (nrow(ps) > 0) safe_median(ps$skip_ratio) else NA_real_,
    mean_skip_ratio          = if (nrow(ps) > 0) safe_mean(ps$skip_ratio) else NA_real_,
    IQR_skip_ratio           = if (nrow(ps) > 0) safe_iqr(ps$skip_ratio) else NA_real_,
    status                   = r$status,
    note                     = r$note
  )
}) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(dplyr::desc(median_skip_ratio))

write_csv(summary_df, file.path(OUT_TAB, "GTEx_ITIH4_skipratio_alltissues_summary.csv"))
message("Saved: GTEx_ITIH4_skipratio_alltissues_summary.csv")

n_ok <- sum(summary_df$status == "ok", na.rm = TRUE)
n_na <- sum(is.na(summary_df$median_skip_ratio))
message(sprintf("\nStatus overview: %d tissues 'ok', %d tissues with NA median_skip_ratio (see status/note columns).",
                n_ok, n_na))
print(dplyr::count(summary_df, status))

message("\nTop 10 tissues by median_skip_ratio:")
print(summary_df %>% dplyr::filter(!is.na(median_skip_ratio)) %>% head(10))

liver_row <- summary_df %>% dplyr::filter(tissue == "LIVER")
message("\nLiver row:")
print(liver_row)

# ── Step 7: horizontal bar plot, valid tissues only, liver highlighted ──────
plot_df <- summary_df %>%
  dplyr::filter(!is.na(median_skip_ratio)) %>%
  dplyr::mutate(
    median_skip_ratio_pct = median_skip_ratio * 100,
    is_liver     = tissue == "LIVER",
    tissue_label = gsub("_", " ", tissue)
  ) %>%
  dplyr::arrange(median_skip_ratio_pct)
plot_df$tissue_label <- factor(plot_df$tissue_label, levels = plot_df$tissue_label)

n_bars <- nrow(plot_df)
plot_height <- max(6, 0.22 * n_bars + 1.5)

p_bar <- ggplot(plot_df, aes(x = tissue_label, y = median_skip_ratio_pct, fill = is_liver)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_samples), hjust = -0.25, size = 2.4, colour = "grey40") +
  coord_flip() +
  scale_fill_manual(
    name   = NULL,
    values = c(`FALSE` = "#9DB4CE", `TRUE` = "#0B3C6B"),
    labels = c(`FALSE` = "Other GTEx tissues", `TRUE` = "Liver (reference)")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = "ITIH4-202 (Exon 15/16 Skip Isoform) -- Relative Frequency Across GTEx Normal Tissues",
    subtitle = sprintf("Median exon-skip junction ratio per tissue, N=%d tissues with detectable ITIH4 locus coverage (of %d GTEx projects total) | numbers = n subjects | recount3/Monorail junctions",
                       n_bars, n_tissues),
    x = NULL, y = "Median skip ratio (%)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 11),
    legend.position  = "bottom",
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.minor   = element_blank()
  )

ggsave(file.path(OUT_PLT, "GTEx_ITIH4_skipratio_alltissues_barplot.pdf"), p_bar,
      width = 9.5, height = plot_height, dpi = 300, limitsize = FALSE)
ggsave(file.path(OUT_PLT, "GTEx_ITIH4_skipratio_alltissues_barplot.png"), p_bar,
      width = 9.5, height = plot_height, dpi = 300, limitsize = FALSE)
message("Saved: GTEx_ITIH4_skipratio_alltissues_barplot.pdf/.png")

message("\nLIHC_18 complete.")
