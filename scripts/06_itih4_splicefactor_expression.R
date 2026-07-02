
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
  library(ggrepel)
  library(patchwork)
})

BASE            <- here::here()
OUT_TAB         <- file.path(BASE, "DGE_GSEA")
OUT_PLT         <- file.path(BASE, "plots")
JXN_CSV    <- file.path(OUT_TAB, "LIHC_ITIH4_junction_per_sample.csv")
dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_PLT, recursive = TRUE, showWarnings = FALSE)

GENE_PANEL <- list(
  SRSF = c("SRSF1", "SRSF2", "SRSF3", "SRSF4", "SRSF5", "SRSF6", "SRSF7",
           "SRSF9", "SRSF10", "SRSF11"),
  HNRNP = c("HNRNPA1", "HNRNPA2B1", "HNRNPC", "HNRNPD", "HNRNPF", "HNRNPH1",
            "HNRNPK", "HNRNPL", "HNRNPM", "HNRNPU", "HNRNPUL1"),
  other_splicing_factor = c("U2AF1", "U2AF2", "PTBP1", "PTBP2", "TRA2A",
                             "TRA2B", "RBFOX2", "QKI")
)
genes_of_interest <- unname(unlist(GENE_PANEL))
gene_family <- tibble(gene = genes_of_interest,
                      family = rep(names(GENE_PANEL), lengths(GENE_PANEL)))

if (!file.exists(JXN_CSV)) {
  stop("BLOCKED: junction per-sample CSV not found at ", JXN_CSV,
       " -- run LIHC_12 first. Stopping.")
}
jxn_df <- read_csv(JXN_CSV, show_col_types = FALSE) %>%
  dplyr::select(barcode, patient12, sample_type, skip_ratio)
message(sprintf("Loaded junction table: %d samples (Tumor=%d, Normal=%d)",
                nrow(jxn_df),
                sum(jxn_df$sample_type == "Primary Tumor"),
                sum(jxn_df$sample_type == "Solid Tissue Normal")))

# ── Step 1: recount3 gene-level RSE (same TCGA-LIHC project as LIHC_12) ──────
message("Querying recount3::available_projects() for TCGA-LIHC...")
all_projects <- recount3::available_projects()
proj_matches <- all_projects[all_projects$project == "LIHC" &
                             all_projects$file_source == "tcga", ]
if (nrow(proj_matches) == 0) {
  stop("BLOCKED: no matching TCGA-LIHC project found via recount3::available_projects(). Stopping.")
}
proj_info <- proj_matches[1, ]

message("Building gene-level RangedSummarizedExperiment (type='gene')...")
rse_gene <- recount3::create_rse(proj_info, type = "gene")
message(sprintf("RSE dimensions: %d genes x %d samples", nrow(rse_gene), ncol(rse_gene)))

missing_genes <- setdiff(genes_of_interest, SummarizedExperiment::rowData(rse_gene)$gene_name)
if (length(missing_genes) > 0) {
  message("WARNING - genes not found in recount3 annotation, skipped: ", paste(missing_genes, collapse = ", "))
}
genes_present <- intersect(genes_of_interest, SummarizedExperiment::rowData(rse_gene)$gene_name)

# ── Step 2: transform raw_counts -> approx. read counts -> TPM -> log2(TPM+1)
message("Transforming raw_counts (AUC-scaled) -> TPM...")
SummarizedExperiment::assay(rse_gene, "counts") <- recount3::transform_counts(rse_gene, by = "auc")
bp_length <- SummarizedExperiment::rowData(rse_gene)$bp_length
reads_per_base <- SummarizedExperiment::assay(rse_gene, "counts") / bp_length
tpm_mat <- t(t(reads_per_base) / colSums(reads_per_base)) * 1e6
rownames(tpm_mat) <- rownames(rse_gene)

# Several panel genes have multiple gene_id entries because GENCODE annotates
# alt-haplotype scaffolds (GL0002xx) separately -- restrict the gene_name ->
# gene_id lookup to primary assembly chromosomes so the correct locus (not a
# near-zero-count alt-scaffold copy) is used.
primary_chr <- grepl("^chr([0-9]{1,2}|X|Y|M)$",
                     as.character(GenomicRanges::seqnames(SummarizedExperiment::rowRanges(rse_gene))))
gene_map <- as.data.frame(SummarizedExperiment::rowData(rse_gene)[primary_chr, c("gene_id", "gene_name")],
                          stringsAsFactors = FALSE)

expr_list <- lapply(genes_present, function(g) {
  ensg <- gene_map$gene_id[gene_map$gene_name == g][1]
  as.numeric(log2(tpm_mat[ensg, ] + 1))
})
names(expr_list) <- genes_present
expr_df <- as.data.frame(expr_list)
expr_df$barcode <- as.character(SummarizedExperiment::colData(rse_gene)$tcga.tcga_barcode)

# ── Step 3: join to junction table via full aliquot barcode ──────────────────
merged <- jxn_df %>%
  dplyr::inner_join(expr_df, by = "barcode")
message(sprintf("Joined junction + expression table: %d samples matched (of %d junction samples)",
                nrow(merged), nrow(jxn_df)))
if (nrow(merged) < nrow(jxn_df)) {
  message("NOTE: not all junction-table samples have a matching gene-level barcode -- ",
         "gene RSE has ", ncol(rse_gene), " samples vs. ", nrow(jxn_df), " in the deduplicated junction table.")
}

tumor_df   <- merged %>% dplyr::filter(sample_type == "Primary Tumor")
normal_df  <- merged %>% dplyr::filter(sample_type == "Solid Tissue Normal")
pooled_df  <- merged

# ── Step 4: Spearman correlation, per subset, per gene ────────────────────────
run_cor <- function(df, gene) {
  x <- df$skip_ratio
  y <- df[[gene]]
  ok <- !is.na(x) & !is.na(y)
  if (sum(ok) < 5) return(tibble(rho = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  tibble(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

subsets <- list(Tumor = tumor_df, Normal = normal_df, Combined_pooled = pooled_df)
res_all <- lapply(names(subsets), function(subset_name) {
  df <- subsets[[subset_name]]
  lapply(genes_present, function(g) {
    r <- run_cor(df, g)
    tibble(subset = subset_name, gene = g, rho = r$rho, p = r$p, n = r$n)
  }) %>% bind_rows()
}) %>% bind_rows()

res_all <- res_all %>%
  dplyr::group_by(subset) %>%
  dplyr::mutate(fdr = p.adjust(p, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(gene_family, by = "gene") %>%
  dplyr::mutate(
    confounded_note = dplyr::if_else(
      subset == "Combined_pooled",
      "Tumor+Normal pooled, NOT adjusted for sample_type (ppcor unavailable) -- confounded by tumor/normal group differences, interpret with caution",
      NA_character_
    )
  ) %>%
  dplyr::arrange(subset, p)

write_csv(res_all, file.path(OUT_TAB, "LIHC_ITIH4_skipratio_splicefactor_correlates.csv"))
message("Saved: LIHC_ITIH4_skipratio_splicefactor_correlates.csv")

message(sprintf("\nAny FDR < 0.1 hits: %d", sum(res_all$fdr < 0.1, na.rm = TRUE)))
print(res_all %>% dplyr::filter(fdr < 0.1) %>% dplyr::arrange(fdr))

message("\nTop 5 by nominal p-value per subset:")
for (s in names(subsets)) {
  message("-- ", s, " --")
  print(res_all %>% dplyr::filter(subset == s) %>% dplyr::arrange(p) %>% head(5))
}

# ── Step 5: plots ──────────────────────────────────────────────────────────────
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) sprintf("p = %.2e", p) else sprintf("p = %.3f", p)
}

sig_hits <- res_all %>% dplyr::filter(fdr < 0.1) %>% dplyr::arrange(fdr)

if (nrow(sig_hits) > 0) {
  top_hits <- sig_hits %>% dplyr::slice_head(n = 3)
  scatter_list <- lapply(seq_len(nrow(top_hits)), function(i) {
    h <- top_hits[i, ]
    df <- subsets[[h$subset]]
    ggplot(df, aes(x = skip_ratio, y = .data[[h$gene]])) +
      geom_point(alpha = 0.5, size = 1.3, colour = "grey30") +
      geom_smooth(method = "lm", se = TRUE, colour = "firebrick", linewidth = 0.6) +
      labs(
        title = sprintf("%s vs. skip_ratio (%s)", h$gene, h$subset),
        subtitle = sprintf("Spearman rho = %.2f, %s, FDR = %.3f, n = %d",
                           h$rho, fmt_p(h$p), h$fdr, h$n),
        x = "ITIH4 skip ratio", y = sprintf("%s mRNA [log2(TPM+1)]", h$gene)
      ) +
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(face = "bold"))
  })
  p_scatter <- patchwork::wrap_plots(scatter_list, ncol = min(3, length(scatter_list)))
  ggsave(file.path(OUT_PLT, "LIHC_ITIH4_skipratio_splicefactor_top_correlates_scatter.pdf"), p_scatter,
        width = 5 * length(scatter_list), height = 5, dpi = 300, limitsize = FALSE)
  ggsave(file.path(OUT_PLT, "LIHC_ITIH4_skipratio_splicefactor_top_correlates_scatter.png"), p_scatter,
        width = 5 * length(scatter_list), height = 5, dpi = 300, limitsize = FALSE)
  message("Saved: LIHC_ITIH4_skipratio_splicefactor_top_correlates_scatter.pdf/.png")
} else {
  message("No gene reached FDR < 0.1 in any subset -- skipping top-correlates scatter plot.")
}

volcano_df <- res_all %>%
  dplyr::mutate(neg_log10_p = -log10(p),
               sig_label = dplyr::if_else(fdr < 0.1, gene, NA_character_))

p_volcano <- ggplot(volcano_df, aes(x = rho, y = neg_log10_p, colour = family)) +
  geom_point(alpha = 0.7, size = 2) +
  ggrepel::geom_text_repel(aes(label = sig_label), size = 3, na.rm = TRUE,
                           show.legend = FALSE, max.overlaps = 20) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  facet_wrap(~ subset, nrow = 1) +
  ggsci::scale_colour_nejm() +
  labs(
    title    = "ITIH4 Skip Ratio vs. Splice Factor Expression — TCGA-LIHC",
    subtitle = "Spearman correlation, 28 splice-relevant RBPs (SRSF/HNRNP/other) | dashed line: nominal p = 0.05",
    x = "Spearman rho (skip_ratio vs. gene)", y = expression(-log[10](p)),
    colour = "Gene family"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(OUT_PLT, "LIHC_ITIH4_skipratio_splicefactor_overview.pdf"), p_volcano,
      width = 13, height = 5, dpi = 300)
ggsave(file.path(OUT_PLT, "LIHC_ITIH4_skipratio_splicefactor_overview.png"), p_volcano,
      width = 13, height = 5, dpi = 300)
message("Saved: LIHC_ITIH4_skipratio_splicefactor_overview.pdf/.png")

message("\nLIHC_16 complete.")
