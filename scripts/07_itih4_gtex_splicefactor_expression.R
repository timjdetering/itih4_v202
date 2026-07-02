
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
})

BASE            <- here::here()
OUT_TAB         <- file.path(BASE, "DGE_GSEA")
OUT_PLT         <- file.path(BASE, "plots")
JXN_CSV <- file.path(OUT_TAB, "GTEx_ITIH4_junction_per_sample.csv")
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
       " -- run LIHC_14 first. Stopping.")
}
jxn_df <- read_csv(JXN_CSV, show_col_types = FALSE) %>%
  dplyr::select(colname, subjid, skip_ratio)
if (dplyr::n_distinct(jxn_df$subjid) != nrow(jxn_df)) {
  stop("BLOCKED: junction table is not deduplicated to 1 sample per subject -- ",
       nrow(jxn_df), " rows vs. ", dplyr::n_distinct(jxn_df$subjid), " unique subjects.")
}
message(sprintf("Loaded junction table: %d GTEx-Liver donors (already deduplicated 1/subject)",
                nrow(jxn_df)))

# ── Step 1: recount3 GTEx-Liver gene-level RSE (same project as LIHC_14) ────
message("Querying recount3::available_projects() for GTEx-Liver...")
all_projects <- recount3::available_projects()
proj_matches <- all_projects[all_projects$project == "LIVER" &
                             all_projects$file_source == "gtex", ]
if (nrow(proj_matches) == 0) {
  stop("BLOCKED: no matching GTEx-Liver project found via recount3::available_projects(). Stopping.")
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
expr_df$colname <- colnames(rse_gene)

# ── Step 3: join to junction table via recount3 colname; verify no NA loss ──
colname_overlap <- intersect(jxn_df$colname, expr_df$colname)
message(sprintf("Colname overlap junction-table vs. gene-RSE: %d of %d junction samples",
                length(colname_overlap), nrow(jxn_df)))
if (length(colname_overlap) < nrow(jxn_df)) {
  message("NOTE: not all junction-table colnames found in the gene-level RSE colnames -- ",
         "gene RSE has ", ncol(rse_gene), " samples vs. ", nrow(jxn_df), " in the junction table.")
}

merged <- jxn_df %>%
  dplyr::inner_join(expr_df, by = "colname")
n_na_after_join <- sum(!complete.cases(merged[, genes_present]))
message(sprintf("Joined junction + expression table: %d samples matched (of %d junction samples), %d rows with any NA expression value",
                nrow(merged), nrow(jxn_df), n_na_after_join))

# ── Step 4: Spearman correlation, single healthy-donor subset, per gene ─────
run_cor <- function(df, gene) {
  x <- df$skip_ratio
  y <- df[[gene]]
  ok <- !is.na(x) & !is.na(y)
  if (sum(ok) < 5) return(tibble(rho = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  tibble(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

res_all <- lapply(genes_present, function(g) {
  r <- run_cor(merged, g)
  tibble(subset = "GTEx_Liver_healthy", gene = g, rho = r$rho, p = r$p, n = r$n)
}) %>% bind_rows()

res_all <- res_all %>%
  dplyr::mutate(fdr = p.adjust(p, method = "BH")) %>%
  dplyr::left_join(gene_family, by = "gene") %>%
  dplyr::arrange(p)

write_csv(res_all, file.path(OUT_TAB, "GTEx_ITIH4_skipratio_splicefactor_correlates.csv"))
message("Saved: GTEx_ITIH4_skipratio_splicefactor_correlates.csv")

message(sprintf("\nAny FDR < 0.1 hits: %d", sum(res_all$fdr < 0.1, na.rm = TRUE)))
print(res_all %>% dplyr::filter(fdr < 0.1) %>% dplyr::arrange(fdr))

message("\nHNRNPF (LIHC_16 replication target):")
print(res_all %>% dplyr::filter(gene == "HNRNPF"))

message("\nTop 5 by nominal p-value:")
print(res_all %>% dplyr::arrange(p) %>% head(5))

# ── Step 5: plots ──────────────────────────────────────────────────────────
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) sprintf("p = %.2e", p) else sprintf("p = %.3f", p)
}

hnrnpf_row <- res_all %>% dplyr::filter(gene == "HNRNPF")
p_hnrnpf <- ggplot(merged, aes(x = skip_ratio, y = HNRNPF)) +
  geom_point(alpha = 0.5, size = 1.3, colour = "grey30") +
  geom_smooth(method = "lm", se = TRUE, colour = "firebrick", linewidth = 0.6) +
  labs(
    title = "HNRNPF vs. skip_ratio (GTEx-Liver, healthy donors)",
    subtitle = sprintf("Spearman rho = %.2f, %s, FDR = %.3f, n = %d",
                       hnrnpf_row$rho, fmt_p(hnrnpf_row$p), hnrnpf_row$fdr, hnrnpf_row$n),
    x = "ITIH4 skip ratio", y = "HNRNPF mRNA [log2(TPM+1)]"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(OUT_PLT, "GTEx_ITIH4_HNRNPF_skipratio_scatter.pdf"), p_hnrnpf,
      width = 5, height = 5, dpi = 300)
ggsave(file.path(OUT_PLT, "GTEx_ITIH4_HNRNPF_skipratio_scatter.png"), p_hnrnpf,
      width = 5, height = 5, dpi = 300)
message("Saved: GTEx_ITIH4_HNRNPF_skipratio_scatter.pdf/.png")

volcano_df <- res_all %>%
  dplyr::mutate(neg_log10_p = -log10(p),
               sig_label = dplyr::if_else(fdr < 0.1 | gene == "HNRNPF", gene, NA_character_))

p_volcano <- ggplot(volcano_df, aes(x = rho, y = neg_log10_p, colour = family)) +
  geom_point(alpha = 0.7, size = 2) +
  ggrepel::geom_text_repel(aes(label = sig_label), size = 3, na.rm = TRUE,
                           show.legend = FALSE, max.overlaps = 20) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  ggsci::scale_colour_nejm() +
  labs(
    title    = "ITIH4 Skip Ratio vs. Splice Factor Expression — GTEx-Liver",
    subtitle = sprintf("Spearman correlation, %d splice-relevant RBPs (SRSF/HNRNP/other), n=%d healthy donors | dashed line: nominal p = 0.05",
                       length(genes_present), nrow(merged)),
    x = "Spearman rho (skip_ratio vs. gene)", y = expression(-log[10](p)),
    colour = "Gene family"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(OUT_PLT, "GTEx_ITIH4_skipratio_splicefactor_overview.pdf"), p_volcano,
      width = 8, height = 6, dpi = 300)
ggsave(file.path(OUT_PLT, "GTEx_ITIH4_skipratio_splicefactor_overview.png"), p_volcano,
      width = 8, height = 6, dpi = 300)
message("Saved: GTEx_ITIH4_skipratio_splicefactor_overview.pdf/.png")

message("\nLIHC_17 complete.")
