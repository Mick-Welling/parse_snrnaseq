
# =============================================================================
# PSEUDOBULK DESeq2: TDP-43 positive vs TDP-negative
# Glutamatergic neurons, FTLD donors
# Paired analysis by donor
# =============================================================================
if (!requireNamespace("msigdbr", quietly = TRUE)) {
  install.packages("msigdbr")
}
library(msigdbr)
library(clusterProfiler)
library(enrichplot)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(DESeq2)
  library(ggplot2)
})

# =============================================================================
# 1. Select relevant cells
# =============================================================================

combined_Glut_FTLD_TDP <- subset(combined_Glut_TDP, subset = group == "FTLD")

combined_Glut_FTLD_CE <- subset(
  combined_Glut_FTLD_TDP,
  subset = TDP43_splicing_positive %in% c("TRUE", "FALSE")
)

# Check groups
table(combined_Glut_FTLD_CE$TDP43_splicing_positive, useNA = "ifany")

# Check metadata
stopifnot(
  !any(is.na(combined_Glut_FTLD_CE$donor_id)),
  !any(is.na(combined_Glut_FTLD_CE$TDP43_splicing_positive))
)

# =============================================================================
# 2. Make unique pseudobulk-ID per donor and TDP43_splicing_positivegroup
# =============================================================================

combined_Glut_FTLD_CE$pb_id_new <- paste(
  combined_Glut_FTLD_CE$donor_id,
  combined_Glut_FTLD_CE$TDP43_splicing_positive,
  sep = "__"
)

# Check combinations
combined_Glut_FTLD_CE@meta.data |>
  dplyr::distinct(donor_id, group, pb_id_new) |>
  dplyr::count(pb_id_new) |>
  dplyr::filter(n > 1)


combined_Glut_FTLD_CE$pb_id_new <- paste0(
  combined_Glut_FTLD_CE$donor_id,
  "__",
  ifelse(
    combined_Glut_FTLD_CE$TDP43_splicing_positive,
    "cryptic-positive",
    "cryptic-negative"
  )
)
# =============================================================================
# 3. AggregateExpression: raw counts per pseudobulk
# =============================================================================

pb_Glut_FTLD <- AggregateExpression(
  combined_Glut_FTLD_CE,
  assays = "RNA",
  group.by = "pb_id_new",
  return.seurat = FALSE
)$RNA

# =============================================================================
# 4. Make metadata for every pseudobulk
# =============================================================================
pb_Glut_FTLD_meta <- combined_Glut_FTLD_CE@meta.data |>
  dplyr::distinct(
    pb_id_new,
    donor_id,
    TDP43_splicing_positive
  ) |>
  as.data.frame()

rownames(pb_Glut_FTLD_meta) <- pb_Glut_FTLD_meta$pb_id_new
# Check for double names after conversion
if (anyDuplicated(rownames(pb_Glut_FTLD_meta))) {
  stop("Double metadata-rownames after conversion of underscores!")
}
# Number of pseudobulk TDP43_splicing_positives
ncol(pb_Glut_FTLD)

# Number of metadatarows
nrow(pb_Glut_FTLD_meta)

rownames(pb_Glut_FTLD_meta) <- gsub(
  "__", "--",
  rownames(pb_Glut_FTLD_meta),
  fixed = TRUE
)

# Check double names
anyDuplicated(rownames(pb_Glut_FTLD_meta))

# Check missing metadata
setdiff(
  colnames(pb_Glut_FTLD),
  rownames(pb_Glut_FTLD_meta)
)

# Metadata without expressiondata?
setdiff(
  rownames(pb_Glut_FTLD_meta),
  colnames(pb_Glut_FTLD)
)
# =============================================================================
# 5. Check distribution across donors and groups
# =============================================================================

cat("\nNumber of pseudobulks per group:\n")
print(table(pb_Glut_FTLD_meta$TDP43_splicing_positive))

cat("\nNumber of pseudobulks per donor and group:\n")
print(table(
  pb_Glut_FTLD_meta$donor_id,
  pb_Glut_FTLD_meta$TDP43_splicing_positive
))

# =============================================================================
# 6. Keep only donors with both groups (gepaarde analyse)
# =============================================================================

paired_donors <- pb_Glut_FTLD_meta |>
  group_by(donor_id) |>
  summarise(
    n_groups = n_distinct(TDP43_splicing_positive),
    .groups = "drop"
  ) |>
  filter(n_groups == 2) |>
  pull(donor_id)

cat("\nNumber of donors with both groups:\n")
print(length(paired_donors))


# Filter metadata
pb_Glut_FTLD_meta_paired <- pb_Glut_FTLD_meta |>
  filter(donor_id %in% paired_donors)

# Filter count matrix
pb_Glut_FTLD_paired <- pb_Glut_FTLD[
  ,
  rownames(pb_Glut_FTLD_meta_paired),
  drop = FALSE
]

# Check order matches
pb_Glut_FTLD_meta_paired <- pb_Glut_FTLD_meta_paired[
  colnames(pb_Glut_FTLD_paired),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(pb_Glut_FTLD_meta_paired),
    colnames(pb_Glut_FTLD_paired)
  )
)

# Check the paired distribution
cat("\nNumber of paired pseudobulks per group:\n")
print(table(pb_Glut_FTLD_meta_paired$TDP43_splicing_positive))

cat("\nPaired donors:\n")
print(table(
  pb_Glut_FTLD_meta_paired$donor_id,
  pb_Glut_FTLD_meta_paired$TDP43_splicing_positive
))

# =============================================================================
# 7. Make DESeq2 dataset
# =============================================================================

# Setup referencegroup
pb_Glut_FTLD_meta_paired$TDP43_splicing_positive <- factor(
  pb_Glut_FTLD_meta_paired$TDP43_splicing_positive,
  levels = c(FALSE, TRUE),
  labels = c("cryptic_negative", "cryptic_positive")
)

pb_Glut_FTLD_meta_paired$donor_id <- factor(
  pb_Glut_FTLD_meta_paired$donor_id
)

table(
  pb_Glut_FTLD_meta_paired$TDP43_splicing_positive,
  useNA = "always"
)
pb_Glut_FTLD_meta_paired %>%
  dplyr::filter(is.na(TDP43_splicing_positive))

dds_Glut_FTLD <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut_FTLD_paired),
  colData = pb_Glut_FTLD_meta_paired,
  design = ~ donor_id + TDP43_splicing_positive
)

# =============================================================================
# 8. Filter low-expression genes
# =============================================================================

keep <- rowSums(counts(dds_Glut_FTLD) >= 10) >= 3

cat("\nNumber of genes before filtering:\n")
print(nrow(dds_Glut_FTLD))

cat("\nNumber of genes after filtering:\n")
print(sum(keep))

dds_Glut_FTLD <- dds_Glut_FTLD[keep, ]

# =============================================================================
# 9. DESeq2
# =============================================================================

dds_Glut_FTLD <- DESeq(dds_Glut_FTLD)



# Positive vs TDP-negative
res_Glut_FTLD <- results(
  dds_Glut_FTLD,
  contrast = c("TDP43_splicing_positive", "cryptic_positive", "cryptic_negative")
)

# =============================================================================
# 10. Sort results
# =============================================================================

res_Glut_FTLD_df <- as.data.frame(res_Glut_FTLD) |>
  tibble::rownames_to_column("gene") |>
  arrange(padj)

# top 20 genes
head(res_Glut_FTLD_df, 20)


# =============================================================================
# 11. Make lists of differentially expressed genes
# =============================================================================

# FDR-significant
Glut_FTLD_sig <- res_Glut_FTLD_df |>
  filter(!is.na(padj), padj < 0.05)

# Explorative: nominal p-value and log2FC
Glut_FTLD_sig_ish <- res_Glut_FTLD_df |>
  filter(
    !is.na(pvalue),
    pvalue < 0.05,
    abs(log2FoldChange) > 0.25
  )

# higher expression in TDP-positive
Glut_FTLD_up <- Glut_FTLD_sig_ish |>
  filter(log2FoldChange > 0.25)

# Higher expression in TDP-negative
Glut_FTLD_down <- Glut_FTLD_sig_ish |>
  filter(log2FoldChange < -0.25)

cat("\nFDR-significant genes:\n")
print(nrow(Glut_FTLD_sig))

cat("\nExplorative differentially expressed genes:\n")
print(nrow(Glut_FTLD_sig_ish))

cat("\nHigher in TDP-positive:\n")
print(nrow(Glut_FTLD_up))

cat("\nHigher in TDP-negative:\n")
print(nrow(Glut_FTLD_down))

# =============================================================================
# 12. MA plot
# =============================================================================

plotMA(
  res_Glut_FTLD,
  ylim = c(-5, 5),
  main = "Glut: TDP-positive vs TDP-negative"
)
# =============================================================================
# 13. GO plot
# =============================================================================


res_Glut_FTLD <- results(
  dds_Glut_FTLD,
  contrast = c("TDP43_splicing_positive", "positive", "TDP_negative")
)

res_Glut_FTLD_df <- as.data.frame(res_Glut_FTLD) |>
  tibble::rownames_to_column("gene") |>
  dplyr::arrange(padj)

# Explorative
Glut_FTLD_sig_ish <- res_Glut_FTLD_df |>
  dplyr::filter(
    !is.na(pvalue),
    pvalue < 0.05,
    abs(log2FoldChange) > 0.25
  )

# Up: higher in TDP-positive
Glut_FTLD_up <- Glut_FTLD_sig_ish |>
  dplyr::filter(log2FoldChange > 0.25)

# Down: higher in TDP-negative
Glut_FTLD_down <- Glut_FTLD_sig_ish |>
  dplyr::filter(log2FoldChange < -0.25)

# FDR-significant
Glut_FTLD_FDR <- res_Glut_FTLD_df |>
  dplyr::filter(!is.na(padj), padj < 0.05)


# ================================================================
# 14. GO analysyis
# ================================================================


head(res_Glut_FTLD_df, 20)

sum(res_Glut_FTLD_df$pvalue < 0.05, na.rm = TRUE)



Glut.sig_ish_pb <- res_Glut_FTLD_df %>%
  filter(padj < 0.05)




Up_Glut.sig_ish_pb <- Glut.sig_ish_pb%>%
  filter(log2FoldChange > 0.25)
Down_Glut.sig_ish_pb <- Glut.sig_ish_pb %>%
  filter(log2FoldChange < -0.25)




genes_up_Glut <- Up_Glut.sig_ish_pb$gene
genes_down_Glut <- Down_Glut.sig_ish_pb$gene


# Ensembl IDs
genes_ensembl_Glut <- genes_up_Glut[grepl("^ENSG", genes_up_Glut)]
# Gene symbols
genes_symbols_Glut <- genes_up_Glut[!grepl("^ENSG", genes_up_Glut)]
# Symbol mapping
mapped_symbols_Glut <- bitr(
  genes_symbols_Glut,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
# Ensembl mapping
mapped_ensembl_Glut <- bitr(
  genes_ensembl_Glut,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

genes_up_entrez_all_Glut <- unique(c(
  mapped_symbols_Glut$ENTREZID,
  mapped_ensembl_Glut$ENTREZID
))


# Ensembl IDs
# Ensembl IDs
genes_ensembl_Glut <- genes_down_Glut[grepl("^ENSG", genes_down_Glut)]

# Gene symbols
genes_symbols_Glut <- genes_down_Glut[!grepl("^ENSG", genes_down_Glut)]

# Symbol mapping
mapped_symbols_Glut_down <- bitr(
  genes_symbols_Glut,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)



# Ensembl mapping
mapped_ensembl_Glut_down <- bitr(
  genes_ensembl_Glut,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)



# Combine mappings
genes_down_entrez_all_Glut <- unique(c(
  mapped_symbols_Glut_down$ENTREZID,
  mapped_ensembl_Glut_down$ENTREZID
))


length(genes_up_entrez_all_Glut)
length(genes_down_entrez_all_Glut)

length(intersect(
  genes_up_entrez_all_Glut,
  genes_down_entrez_all_Glut
))



GO_Glut_Up <- enrichGO(
  gene = genes_up_entrez_all_Glut,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)


GO_Glut_Down <- enrichGO(
  gene = genes_down_entrez_all_Glut,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)


dotplot(GO_Glut_Up, showCategory = 15) +
  ggtitle("GO enrichment – Glut Upregulated")

dotplot(GO_Glut_Down, showCategory = 15) +
  ggtitle("GO enrichment – Glut Downregulated")


# ================================================================
# 15. Hallmark pathway analysis
# ================================================================
hallmark <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

# Convert to TERM2GENE format
hallmark_genes <- hallmark %>%
  dplyr::select(gs_name, ncbi_gene) %>%
  filter(!is.na(ncbi_gene)) %>%
  distinct()

head(hallmark_genes)

# Extract DESeq2 results
gsea_df <- as.data.frame(res_Glut_comparison) %>%
  tibble::rownames_to_column("gene") %>%
  filter(!is.na(stat))

# Separate Ensembl IDs and gene symbols
gsea_ensembl <- gsea_df %>%
  filter(grepl("^ENSG", gene)) %>%
  mutate(gene = sub("\\..*$", "", gene))

gsea_symbols <- gsea_df %>%
  filter(!grepl("^ENSG", gene))

# Map Ensembl IDs
map_ensembl <- bitr(
  unique(gsea_ensembl$gene),
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Map gene symbols
map_symbols <- bitr(
  unique(gsea_symbols$gene),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Combine mappings
gene_mapping <- bind_rows(
  map_ensembl,
  map_symbols
) %>%
  distinct()

# Attach Wald statistics to Entrez IDs
gsea_ranked <- bind_rows(
  gsea_ensembl %>%
    left_join(map_ensembl, by = c("gene" = "ENSEMBL")),
  gsea_symbols %>%
    left_join(map_symbols, by = c("gene" = "SYMBOL"))
) %>%
  filter(!is.na(ENTREZID)) %>%
  group_by(ENTREZID) %>%
  slice_max(abs(stat), n = 1, with_ties = FALSE) %>%
  ungroup()

# Create ranked gene list
gene_list <- gsea_ranked$stat
names(gene_list) <- gsea_ranked$ENTREZID

gene_list <- sort(gene_list, decreasing = TRUE)

# Check
head(gene_list)
length(gene_list)
