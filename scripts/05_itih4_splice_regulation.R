
set.seed(42)

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(Biostrings)
  library(GenomicRanges)
  library(IRanges)
  library(rtracklayer)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(purrr)
  library(ggplot2)
  library(ggsci)
})

BASE            <- here::here()
OUT_TAB         <- file.path(BASE, "DGE_GSEA")
OUT_PLT         <- file.path(BASE, "plots")
CACHE_DIR <- file.path(OUT_TAB, "eclip_bed_cache")
dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PLT, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

CHR         <- "chr3"
REGION_START <- 52819300L
REGION_END   <- 52820400L

FEATURES <- tribble(
  ~feature_id,          ~role,    ~mrna_rank, ~start,    ~end,      ~is_skip_exon,
  "Exon_Rang14_flank",  "exon",   14L,        52820291L, 52820317L, FALSE,
  "Intron_Rang15_14",   "intron", NA_integer_, 52819991L, 52820290L, NA,
  "Exon_Rang15_skip",   "exon",   15L,        52819940L, 52819990L, TRUE,
  "Intron_Rang16_15",   "intron", NA_integer_, 52819793L, 52819939L, NA,
  "Exon_Rang16_skip",   "exon",   16L,        52819754L, 52819792L, TRUE,
  "Intron_Rang17_16",   "intron", NA_integer_, 52819519L, 52819753L, NA,
  "Exon_Rang17_flank",  "exon",   17L,        52819393L, 52819518L, FALSE
)

SPLICE_RELEVANT_RBPS <- c(
  "SRSF1","SRSF2","SRSF3","SRSF4","SRSF5","SRSF6","SRSF7","SRSF9","SRSF10","SRSF11",
  "HNRNPA1","HNRNPA2B1","HNRNPC","HNRNPD","HNRNPF","HNRNPH1","HNRNPK","HNRNPL","HNRNPM",
  "HNRNPU","HNRNPUL1","U2AF1","U2AF2","PTBP1","PTBP2","TRA2A","TRA2B","RBFOX2","QKI"
)

# ── Step 1: fetch plus-strand genomic sequence (UCSC REST API) + verify GT-AG orientation ──
message("Fetching plus-strand genomic sequence chr3:", REGION_START, "-", REGION_END, " via UCSC REST API...")
ucsc_url <- sprintf(
  "https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=%s;start=%d;end=%d",
  CHR, REGION_START - 1L, REGION_END
)
ucsc_resp <- httr::GET(ucsc_url, httr::add_headers(Accept = "application/json"))
if (httr::status_code(ucsc_resp) != 200) {
  stop("BLOCKED: UCSC sequence API returned status ", httr::status_code(ucsc_resp))
}
ucsc_json <- jsonlite::fromJSON(httr::content(ucsc_resp, as = "text", encoding = "UTF-8"))
master_seq_plus <- toupper(ucsc_json$dna)
message(sprintf("Fetched %d bp (expected %d bp): %s", nchar(master_seq_plus),
                REGION_END - REGION_START + 1L,
                ifelse(nchar(master_seq_plus) == REGION_END - REGION_START + 1L, "OK", "MISMATCH")))

get_plus  <- function(a, b) substr(master_seq_plus, a - REGION_START + 1L, b - REGION_START + 1L)
get_mrna  <- function(a, b) as.character(Biostrings::reverseComplement(Biostrings::DNAString(get_plus(a, b))))

introns <- FEATURES %>% dplyr::filter(role == "intron")
gt_ag_check <- introns %>%
  dplyr::mutate(
    mrna_seq   = purrr::map2_chr(start, end, get_mrna),
    donor_di   = substr(mrna_seq, 1, 2),
    acceptor_di = substr(mrna_seq, nchar(mrna_seq) - 1, nchar(mrna_seq)),
    gt_ag_ok   = donor_di == "GT" & acceptor_di == "AG"
  )
message("GT-AG orientation check (mRNA-sense = reverseComplement of plus-strand fetch):")
print(gt_ag_check %>% dplyr::select(feature_id, start, end, donor_di, acceptor_di, gt_ag_ok))

if (!all(gt_ag_check$gt_ag_ok)) {
  stop("BLOCKED: GT-AG canonical dinucleotides NOT found at expected positions for all 3 introns ",
       "using reverseComplement(plus-strand) orientation. Coordinates or strand assumption are wrong -- stopping ",
       "per task instructions rather than guessing.")
}
message("VERIFIED: all 3 introns show canonical GT...AG in mRNA-sense orientation. ",
        "Gene confirmed minus-strand; reverseComplement(plus-strand fetch) is the correct transformation.")
message("Consequence for exon order (5'->3', empirically derived from the GT-AG check, ",
        "NOT from the task's own 'stromaufwaerts/stromabwaerts' wording which refers to raw ",
        "chromosome coordinate direction, not transcription direction): ",
        "Exon-rank14 -> Intron(15-14) -> Exon-rank15[SKIP] -> Intron(16-15) -> Exon-rank16[SKIP] -> Intron(17-16) -> Exon-rank17.")

# ── Step 2: donor/acceptor windows + IUPAC consensus scoring ─────────────────────────────
iupac_map <- list(A = "A", C = "C", G = "G", T = "T",
                   M = c("A", "C"), R = c("A", "G"), Y = c("C", "T"))
score_positions <- function(seq_chars, consensus_chars) {
  sum(purrr::map2_lgl(seq_chars, consensus_chars, ~ .x %in% iupac_map[[.y]]))
}

DONOR_CONSENSUS    <- c("M", "A", "G", "G", "T", "R", "A", "G", "T")  # MAG|GTRAGT, 3 exonic + 6 intronic
ACCEPTOR_CONSENSUS <- c("Y", "A", "G", "G")                          # YAG|G, 3 intronic + 1 exonic

compute_splicesite_rows <- function(feat) {
  a <- feat$start; b <- feat$end
  donor_exon  <- FEATURES %>% dplyr::filter(role == "exon", start == b + 1L)
  acceptor_exon <- FEATURES %>% dplyr::filter(role == "exon", end == a - 1L)
  stopifnot(nrow(donor_exon) == 1, nrow(acceptor_exon) == 1)

  intron_mrna <- get_mrna(a, b)
  donor_exon_mrna <- get_mrna(donor_exon$start, donor_exon$end)
  acceptor_exon_mrna <- get_mrna(acceptor_exon$start, acceptor_exon$end)

  exon_last3    <- substr(donor_exon_mrna, nchar(donor_exon_mrna) - 2, nchar(donor_exon_mrna))
  intron_first9 <- substr(intron_mrna, 1, 9)
  donor_window  <- paste0(exon_last3, intron_first9)
  donor_score_seq <- strsplit(paste0(exon_last3, substr(intron_first9, 1, 6)), "")[[1]]
  donor_score <- score_positions(donor_score_seq, DONOR_CONSENSUS)

  intron_last23 <- substr(intron_mrna, nchar(intron_mrna) - 22, nchar(intron_mrna))
  exon_first3   <- substr(acceptor_exon_mrna, 1, 3)
  acceptor_window <- paste0(intron_last23, exon_first3)
  acceptor_yag  <- substr(intron_last23, nchar(intron_last23) - 2, nchar(intron_last23))
  acceptor_score_seq <- strsplit(paste0(acceptor_yag, substr(exon_first3, 1, 1)), "")[[1]]
  acceptor_score <- score_positions(acceptor_score_seq, ACCEPTOR_CONSENSUS)
  polypy_region <- substr(intron_last23, 1, nchar(intron_last23) - 3)
  polypy_frac <- mean(strsplit(polypy_region, "")[[1]] %in% c("C", "T"))

  # Only intron_Rang17_16 and intron_Rang15_14 directly flank a stays<->skip
  # boundary (i.e. their strength determines skip vs. include); intron_Rang16_15
  # is internal to the skipped ExonA-ExonB cassette.
  flanks_skip_boundary <- xor(isTRUE(donor_exon$is_skip_exon), isTRUE(acceptor_exon$is_skip_exon))

  tibble(
    intron_id = feat$feature_id,
    site_type = c("donor", "acceptor"),
    genomic_boundary_pos = c(b, a),
    donor_exon_id   = donor_exon$feature_id,
    acceptor_exon_id = acceptor_exon$feature_id,
    sequence_window = c(donor_window, acceptor_window),
    consensus       = c("MAG|GTRAGT", "YAG|G"),
    score           = c(donor_score, acceptor_score),
    max_score       = c(length(DONOR_CONSENSUS), length(ACCEPTOR_CONSENSUS)),
    score_fraction  = c(donor_score / length(DONOR_CONSENSUS), acceptor_score / length(ACCEPTOR_CONSENSUS)),
    polypyrimidine_tract_fraction = c(NA_real_, polypy_frac),
    flanks_skip_boundary = flanks_skip_boundary
  )
}

splicesite_df <- introns %>%
  split(seq_len(nrow(.))) %>%
  purrr::map_dfr(compute_splicesite_rows)

write_csv(splicesite_df, file.path(OUT_TAB, "LIHC_ITIH4_splicesite_strength.csv"))
message("Saved: LIHC_ITIH4_splicesite_strength.csv")
print(splicesite_df %>% dplyr::select(intron_id, site_type, sequence_window, score, max_score,
                                       score_fraction, flanks_skip_boundary))

boundary_summary <- splicesite_df %>%
  dplyr::group_by(flanks_skip_boundary) %>%
  dplyr::summarise(mean_score_fraction = mean(score_fraction), n = dplyr::n(), .groups = "drop")
message("\nMean consensus score fraction, boundary-flanking (rank17-16 + rank15-14) vs. internal (rank16-15) intron:")
print(boundary_summary)

# ── Step 3: ENCODE eCLIP HepG2 experiments + optimal (IDR, replicate-combined) peaks ─────
message("\nQuerying ENCODE REST API for HepG2 eCLIP experiments...")
encode_url <- paste0(
  "https://www.encodeproject.org/search/?type=Experiment&assay_title=eCLIP",
  "&biosample_ontology.term_name=HepG2&status=released&format=json&limit=all",
  "&field=accession&field=target.genes.symbol&field=status",
  "&field=files.output_type&field=files.assembly&field=files.file_format",
  "&field=files.biological_replicates&field=files.href&field=files.status"
)
encode_resp <- httr::GET(encode_url, httr::add_headers(Accept = "application/json"))
if (httr::status_code(encode_resp) != 200) {
  stop("BLOCKED: ENCODE experiment search API returned status ", httr::status_code(encode_resp),
       " -- query syntax or API availability issue. URL used: ", encode_url)
}
encode_json <- jsonlite::fromJSON(httr::content(encode_resp, as = "text", encoding = "UTF-8"),
                                   simplifyVector = FALSE)
n_experiments <- length(encode_json[["@graph"]])
message(sprintf("Found %d HepG2 eCLIP experiments (status=released).", n_experiments))
if (n_experiments == 0) {
  stop("BLOCKED: 0 experiments returned -- ENCODE API query parameters likely need adjustment. URL used: ", encode_url)
}

extract_experiment <- function(e) {
  accession <- e$accession
  target_genes <- e$target$genes
  rbp <- if (length(target_genes) >= 1) target_genes[[1]]$symbol else NA_character_
  files <- e$files
  peak_file <- purrr::keep(files, function(f) {
    isTRUE(f$output_type == "peaks") &&
      isTRUE(f$file_format == "bed") &&
      isTRUE(f$assembly == "GRCh38") &&
      isTRUE(f$status == "released") &&
      length(f$biological_replicates) == 2 &&
      setequal(unlist(f$biological_replicates), c(1, 2))
  })
  if (length(peak_file) == 0) {
    return(tibble(experiment_accession = accession, rbp = rbp, peak_href = NA_character_))
  }
  tibble(experiment_accession = accession, rbp = rbp, peak_href = peak_file[[1]]$href)
}

experiment_df <- purrr::map_dfr(encode_json[["@graph"]], extract_experiment)
n_missing_peaks <- sum(is.na(experiment_df$peak_href))
message(sprintf("Experiments with a combined-replicate (optimal IDR-thresholded) GRCh38 peaks BED file: %d / %d (missing: %d)",
                sum(!is.na(experiment_df$peak_href)), nrow(experiment_df), n_missing_peaks))
if (n_missing_peaks > 0) {
  message("Experiments missing an optimal-peaks file (skipped): ",
          paste(experiment_df$experiment_accession[is.na(experiment_df$peak_href)], collapse = ", "))
}
experiment_df <- experiment_df %>% dplyr::filter(!is.na(peak_href))

write_csv(experiment_df %>% dplyr::select(experiment_accession, rbp),
          file.path(OUT_TAB, "LIHC_ITIH4_eCLIP_HepG2_experiment_inventory.csv"))
message("Saved: LIHC_ITIH4_eCLIP_HepG2_experiment_inventory.csv (", nrow(experiment_df), " RBPs)")

# ── Step 4: download + import each optimal peaks BED, filter to target region ────────────
region_gr <- GRanges(seqnames = CHR, ranges = IRanges(REGION_START, REGION_END))

download_and_filter <- function(rbp, accession, href) {
  fname <- basename(href)
  dest <- file.path(CACHE_DIR, fname)
  if (!file.exists(dest)) {
    url <- paste0("https://www.encodeproject.org", href)
    tryCatch(
      download.file(url, dest, quiet = TRUE, mode = "wb"),
      error = function(e) {
        message("  DOWNLOAD FAILED for ", rbp, " (", accession, "): ", conditionMessage(e))
      }
    )
  }
  if (!file.exists(dest) || file.size(dest) == 0) return(tibble())
  gr <- tryCatch(rtracklayer::import(dest, format = "narrowPeak"), error = function(e) NULL)
  if (is.null(gr) || length(gr) == 0) return(tibble())
  gr_chr3 <- gr[GenomicRanges::seqnames(gr) == CHR]
  ov <- IRanges::findOverlaps(gr_chr3, region_gr)
  if (length(ov) == 0) return(tibble())
  hits <- gr_chr3[S4Vectors::queryHits(ov)]
  tibble(
    rbp = rbp,
    experiment_accession = accession,
    peak_chrom  = as.character(GenomicRanges::seqnames(hits)),
    peak_start  = GenomicRanges::start(hits),
    peak_end    = GenomicRanges::end(hits),
    peak_strand = as.character(GenomicRanges::strand(hits)),
    log2_fold_enrichment = hits$signalValue,
    neg_log10_pvalue     = hits$pValue
  )
}

message(sprintf("\nDownloading + filtering %d eCLIP peak files to %s:%d-%d (cache: %s)...",
                nrow(experiment_df), CHR, REGION_START, REGION_END, CACHE_DIR))
region_hits_list <- purrr::pmap(
  list(experiment_df$rbp, experiment_df$experiment_accession, experiment_df$peak_href),
  download_and_filter
)
region_hits <- dplyr::bind_rows(region_hits_list)
if (nrow(region_hits) == 0) {
  region_hits <- tibble(
    rbp = character(), experiment_accession = character(), peak_chrom = character(),
    peak_start = integer(), peak_end = integer(), peak_strand = character(),
    log2_fold_enrichment = double(), neg_log10_pvalue = double(),
    overlap_features = character(), gene_strand_match = logical(), splice_relevant_family = logical()
  )
}
message(sprintf("Total peaks overlapping target region across all RBPs: %d (from %d RBPs with >=1 hit)",
                nrow(region_hits), dplyr::n_distinct(region_hits$rbp)))

# ── Step 4b: gene-body-wide sanity check (context for a 0-hit result) ────────────────────
# ITIH4 (minus strand, chr3:52,812,961-52,830,672, NM_002218.5) overlaps ITIH3 (plus strand,
# chr3:52,794,795-52,808,797) at its 5' end. A 0-hit result in the narrow REGION_START/END
# window could in principle mean "peaks exist just outside it" or "ITIH4 is barely expressed
# in HepG2 so eCLIP could never crosslink here regardless of true biology" -- both are checked
# explicitly rather than left as an unexamined caveat.
ITIH4_GENE_START <- 52812961L
ITIH4_GENE_END   <- 52830672L
scan_cached_bed <- function(dest, rbp, accession) {
  if (!file.exists(dest) || file.size(dest) == 0) return(tibble())
  gr <- tryCatch(rtracklayer::import(dest, format = "narrowPeak"), error = function(e) NULL)
  if (is.null(gr) || length(gr) == 0) return(tibble())
  gr_chr3 <- gr[GenomicRanges::seqnames(gr) == CHR &
                GenomicRanges::start(gr) < ITIH4_GENE_END & GenomicRanges::end(gr) > ITIH4_GENE_START]
  if (length(gr_chr3) == 0) return(tibble())
  tibble(rbp = rbp, experiment_accession = accession,
         peak_start = GenomicRanges::start(gr_chr3), peak_end = GenomicRanges::end(gr_chr3),
         peak_strand = as.character(GenomicRanges::strand(gr_chr3)))
}
genebody_hits <- purrr::pmap_dfr(
  list(experiment_df$rbp, experiment_df$experiment_accession,
       file.path(CACHE_DIR, basename(experiment_df$peak_href))),
  scan_cached_bed
)
n_genebody_minus <- if (nrow(genebody_hits) > 0) sum(genebody_hits$peak_strand == "-") else 0L
message(sprintf("\nGene-body-wide sanity check (chr3:%d-%d, full ITIH4 span, any of 105 RBPs): %d peaks total, %d on minus strand (=ITIH4 sense).",
                ITIH4_GENE_START, ITIH4_GENE_END, nrow(genebody_hits), n_genebody_minus))
if (nrow(genebody_hits) > 0) {
  message("All gene-body-overlapping peaks found (context; likely belong to the neighbouring ITIH3/ITIH4-AS1 loci, not necessarily ITIH4 pre-mRNA itself):")
  print(genebody_hits %>% dplyr::arrange(peak_start))
}

message("Checking ITIH4 expression in HepG2 (ENCODE polyA+ RNA-seq gene quantification) -- ",
        "rules out 'ITIH4 too lowly expressed in HepG2 for eCLIP crosslinking' as a trivial explanation for 0 peaks.")
hepg2_rnaseq_url <- paste0(
  "https://www.encodeproject.org/search/?type=Experiment&assay_title=polyA+plus+RNA-seq",
  "&biosample_ontology.term_name=HepG2&status=released&format=json&limit=1",
  "&field=accession&field=files.output_type&field=files.href&field=files.file_format&field=files.assembly"
)
hepg2_rnaseq_json <- tryCatch(
  jsonlite::fromJSON(httr::content(httr::GET(hepg2_rnaseq_url, httr::add_headers(Accept = "application/json")),
                                    as = "text", encoding = "UTF-8"),
                      simplifyVector = FALSE),
  error = function(e) NULL
)
itih4_tpm <- NA_real_
if (!is.null(hepg2_rnaseq_json) && length(hepg2_rnaseq_json[["@graph"]]) >= 1) {
  quant_files <- purrr::keep(hepg2_rnaseq_json[["@graph"]][[1]]$files, function(f) {
    isTRUE(f$output_type == "gene quantifications") && isTRUE(f$file_format == "tsv") &&
      (is.null(f$assembly) || isTRUE(f$assembly == "GRCh38"))
  })
  if (length(quant_files) >= 1) {
    quant_dest <- file.path(CACHE_DIR, basename(quant_files[[1]]$href))
    if (!file.exists(quant_dest)) {
      tryCatch(download.file(paste0("https://www.encodeproject.org", quant_files[[1]]$href),
                              quant_dest, quiet = TRUE, mode = "wb"),
               error = function(e) message("  RNA-seq quant download failed: ", conditionMessage(e)))
    }
    if (file.exists(quant_dest)) {
      quant_tsv <- readr::read_tsv(quant_dest, show_col_types = FALSE)
      itih4_row <- quant_tsv %>% dplyr::filter(stringr::str_starts(gene_id, "ENSG00000021300"))
      if (nrow(itih4_row) == 1) itih4_tpm <- itih4_row$TPM
    }
  }
}
if (!is.na(itih4_tpm)) {
  message(sprintf("ITIH4 TPM in HepG2 (ENCODE polyA+ RNA-seq, ENSG00000021300): %.2f -- %s",
                  itih4_tpm, ifelse(itih4_tpm > 10, "well expressed, low-expression is NOT a plausible explanation for 0 eCLIP peaks.",
                                     "low expression -- may partially explain 0 eCLIP peaks.")))
} else {
  message("Could not retrieve ITIH4 TPM in HepG2 (gene quantification file lookup failed) -- expression-level context unavailable.")
}

sanity_check_df <- tibble(
  check = c("target_region_peaks", "genebody_wide_any_strand", "genebody_wide_minus_strand", "hepg2_itih4_tpm"),
  region_or_source = c(sprintf("%s:%d-%d", CHR, REGION_START, REGION_END),
                       sprintf("%s:%d-%d (full ITIH4 gene body)", CHR, ITIH4_GENE_START, ITIH4_GENE_END),
                       sprintf("%s:%d-%d (full ITIH4 gene body, minus strand only)", CHR, ITIH4_GENE_START, ITIH4_GENE_END),
                       "ENCODE polyA+ RNA-seq HepG2, ENSG00000021300"),
  value = c(nrow(region_hits), nrow(genebody_hits), n_genebody_minus, itih4_tpm)
)
write_csv(sanity_check_df, file.path(OUT_TAB, "LIHC_ITIH4_eCLIP_genebody_sanity_check.csv"))
message("Saved: LIHC_ITIH4_eCLIP_genebody_sanity_check.csv")

# ── Step 5: classify each peak by overlapping sub-feature (exon/intron) ──────────────────
if (nrow(region_hits) > 0) {
  peak_gr <- GRanges(seqnames = region_hits$peak_chrom,
                      ranges = IRanges(region_hits$peak_start, region_hits$peak_end),
                      strand = region_hits$peak_strand)
  feature_gr <- GRanges(seqnames = CHR, ranges = IRanges(FEATURES$start, FEATURES$end),
                         feature_id = FEATURES$feature_id)
  ov2 <- IRanges::findOverlaps(peak_gr, feature_gr)
  overlap_map <- tibble(
    row_idx    = S4Vectors::queryHits(ov2),
    feature_id = feature_gr$feature_id[S4Vectors::subjectHits(ov2)]
  ) %>%
    dplyr::group_by(row_idx) %>%
    dplyr::summarise(overlap_features = paste(sort(unique(feature_id)), collapse = ";"), .groups = "drop")

  region_hits <- region_hits %>%
    tibble::rowid_to_column("row_idx") %>%
    dplyr::left_join(overlap_map, by = "row_idx") %>%
    dplyr::mutate(overlap_features = tidyr::replace_na(overlap_features, "intergenic_flank_only")) %>%
    dplyr::select(-row_idx) %>%
    dplyr::mutate(
      gene_strand_match = peak_strand == "-",
      splice_relevant_family = rbp %in% SPLICE_RELEVANT_RBPS
    ) %>%
    dplyr::arrange(dplyr::desc(splice_relevant_family), peak_start)
}

write_csv(region_hits, file.path(OUT_TAB, "LIHC_ITIH4_eCLIP_RBP_overlap.csv"))
message("Saved: LIHC_ITIH4_eCLIP_RBP_overlap.csv (", nrow(region_hits), " peak rows)")

if (nrow(region_hits) > 0) {
  rbp_summary <- region_hits %>%
    dplyr::group_by(rbp, splice_relevant_family) %>%
    dplyr::summarise(n_peaks = dplyr::n(),
                      features_hit = paste(sort(unique(unlist(strsplit(overlap_features, ";")))), collapse = ";"),
                      .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(splice_relevant_family), dplyr::desc(n_peaks))
  message("\nRBPs with >=1 peak in the target region:")
  print(rbp_summary, n = Inf)
  message("\nOf these, splicing-relevant family (SRSF/HNRNP/U2AF1-2/PTBP1/TRA2/RBFOX2/QKI): ",
          sum(rbp_summary$splice_relevant_family), " / ", nrow(rbp_summary))
} else {
  message("No RBP eCLIP peaks overlap the target region in any of the ", nrow(experiment_df), " HepG2 experiments queried.")
}

# ── Step 6: genome-browser-style ggplot2 track plot ───────────────────────────────────────
feature_plot_df <- FEATURES %>%
  dplyr::mutate(
    ymin = -0.4, ymax = 0.4,
    fill_group = dplyr::case_when(
      role == "intron" ~ "intron",
      is_skip_exon      ~ "exon_skip",
      TRUE              ~ "exon_flank"
    )
  )

if (nrow(region_hits) > 0) {
  rbp_track_order <- region_hits %>%
    dplyr::distinct(rbp, splice_relevant_family) %>%
    dplyr::arrange(dplyr::desc(splice_relevant_family), rbp) %>%
    dplyr::pull(rbp)
  region_hits_plot <- region_hits %>%
    dplyr::mutate(rbp_track = factor(rbp, levels = rev(rbp_track_order)),
                   track_y = as.numeric(rbp_track))
  n_tracks <- length(rbp_track_order)
} else {
  region_hits_plot <- region_hits
  n_tracks <- 0
}

p_track <- ggplot() +
  geom_rect(data = feature_plot_df %>% dplyr::filter(role == "intron"),
            aes(xmin = start, xmax = end, ymin = -0.05, ymax = 0.05),
            fill = "grey50") +
  geom_rect(data = feature_plot_df %>% dplyr::filter(role == "exon"),
            aes(xmin = start, xmax = end, ymin = ymin, ymax = ymax, fill = fill_group),
            colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c(exon_flank = "#0072B5", exon_skip = "#BC3C29", intron = "grey50"),
                     labels = c(exon_flank = "Constitutive exon", exon_skip = "Skipped exon (rank 15/16)",
                                intron = "Intron"),
                     name = NULL) +
  { if (n_tracks > 0)
      geom_point(data = region_hits_plot,
                 aes(x = (peak_start + peak_end) / 2, y = track_y * 1.0 + 0.6,
                     colour = splice_relevant_family),
                 size = 1.6, alpha = 0.8)
  } +
  { if (n_tracks > 0)
      scale_colour_manual(values = c(`TRUE` = "#BC3C29", `FALSE` = "#20854E"),
                           labels = c(`TRUE` = "Splicing-relevant family", `FALSE` = "Other RBP"),
                           name = "eCLIP peak")
  } +
  { if (n_tracks > 0)
      scale_y_continuous(
        breaks = c(0, seq_len(n_tracks) + 0.6),
        labels = c("ITIH4", rev(rbp_track_order)),
        expand = expansion(mult = c(0.02, 0.05))
      )
    else
      scale_y_continuous(breaks = 0, labels = "ITIH4")
  } +
  coord_cartesian(xlim = c(REGION_START, REGION_END)) +
  labs(
    title = "ITIH4 Splice-Skip Region (chr3:52,819,300-52,820,400, hg38) -- Exon/Intron Structure + HepG2 eCLIP Peaks",
    subtitle = sprintf("%d ENCODE HepG2 eCLIP experiments queried | %d RBPs with >=1 peak in region | minus strand",
                       nrow(experiment_df), n_tracks),
    x = "chr3 genomic position (hg38)", y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.y = element_text(size = 7))

plot_height <- max(4, 2 + n_tracks * 0.22)
ggsave(file.path(OUT_PLT, "LIHC_ITIH4_splice_region_RBP_track.pdf"), p_track,
       width = 11, height = plot_height, dpi = 300, limitsize = FALSE)
ggsave(file.path(OUT_PLT, "LIHC_ITIH4_splice_region_RBP_track.png"), p_track,
       width = 11, height = plot_height, dpi = 300, limitsize = FALSE)
message("Saved: LIHC_ITIH4_splice_region_RBP_track.pdf/.png")

message("\nLIHC_15 complete.")
