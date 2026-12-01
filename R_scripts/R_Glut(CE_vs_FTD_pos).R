
# =============================================================================
# PSEUDOBULK DESeq2: FTLD_negative_CEpos vs FTLD_positive_CEneg
# Glutamatergic neurons, FTLD donors
# Paired analysis by donor
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(DESeq2)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
})

# =============================================================================
# 1. Select relevant cells
# =============================================================================

# Group 1: FTLD, sample negative, cryptic exon positive
# Group 2: FTLD, sample positive, cryptic exon negative

Glut_comparison <- subset(
  Glut_harmony,
  subset =
    (
      group == "FTLD" &
        sample == "TDP_negative" &
        TDP43_splicing_positive == TRUE
    ) |
    (
      group == "FTLD" &
        sample == "positive" &
        TDP43_splicing_positive == FALSE
    )
)

# Create comparison group
Glut_comparison$comparison_group <- ifelse(
  Glut_comparison$sample == "TDP_negative",
  "FTLD_negative_CEpos",
  "FTLD_positive_CEneg"
)

Glut_comparison$comparison_group <- factor(
  Glut_comparison$comparison_group,
  levels = c("FTLD_positive_CEneg", "FTLD_negative_CEpos")
)

# Check selected groups
cat("\nNumber of cells per comparison group:\n")
print(table(Glut_comparison$comparison_group))

cat("\nCheck original metadata combinations:\n")
print(table(
  Glut_comparison$sample,
  Glut_comparison$TDP43_splicing_positive
))

# Check metadata
stopifnot(
  !any(is.na(Glut_comparison$donor_id)),
  !any(is.na(Glut_comparison$comparison_group))
)


# =============================================================================
# 2. Make unique pseudobulk ID per donor and comparison group
# =============================================================================

Glut_comparison$pb_id_new <- paste(
  Glut_comparison$donor_id,
  Glut_comparison$comparison_group,
  sep = "--"
)

# Check combinations
Glut_comparison@meta.data |>
  distinct(donor_id, comparison_group, pb_id_new) |>
  dplyr::count(pb_id_new) |>
  filter(n > 1)


# =============================================================================
# 3. AggregateExpression: raw counts per pseudobulk
# =============================================================================

pb_Glut_comparison <- AggregateExpression(
  Glut_comparison,
  assays = "RNA",
  group.by = "pb_id_new",
  return.seurat = FALSE
)$RNA


# =============================================================================
# 4. Make metadata for every pseudobulk
# =============================================================================

pb_Glut_comparison_meta <- Glut_comparison@meta.data |>
  distinct(
    pb_id_new,
    donor_id,
    comparison_group
  ) |>
  as.data.frame()


rownames(pb_Glut_comparison_meta) <-
  pb_Glut_comparison_meta$pb_id_new

# Replace underscores with hyphens in metadata sample names
rownames(pb_Glut_comparison_meta) <- gsub(
  "_",
  "-",
  rownames(pb_Glut_comparison_meta)
)

# Check for duplicate metadata rownames
if (anyDuplicated(rownames(pb_Glut_comparison_meta))) {
  stop("Duplicate pseudobulk metadata rownames!")
}

# Check number of pseudobulk samples
cat("\nNumber of pseudobulk samples:\n")
print(ncol(pb_Glut_comparison))

cat("\nNumber of metadata rows:\n")
print(nrow(pb_Glut_comparison_meta))

# Check matching names
cat("\nCount matrix samples without metadata:\n")
print(setdiff(
  colnames(pb_Glut_comparison),
  rownames(pb_Glut_comparison_meta)
))

cat("\nMetadata samples without count matrix:\n")
print(setdiff(
  rownames(pb_Glut_comparison_meta),
  colnames(pb_Glut_comparison)
))

# Match metadata order to count matrix
pb_Glut_comparison_meta <- pb_Glut_comparison_meta[
  colnames(pb_Glut_comparison),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(pb_Glut_comparison_meta),
    colnames(pb_Glut_comparison)
  )
)


# =============================================================================
# 5. Check distribution across donors and groups
# =============================================================================

cat("\nNumber of pseudobulks per group:\n")
print(table(pb_Glut_comparison_meta$comparison_group))

cat("\nNumber of pseudobulks per donor and group:\n")
print(table(
  pb_Glut_comparison_meta$donor_id,
  pb_Glut_comparison_meta$comparison_group
))


# =============================================================================
# 6. Keep only donors with both groups (paired analysis)
# =============================================================================

paired_donors <- pb_Glut_comparison_meta |>
  group_by(donor_id) |>
  summarise(
    n_groups = n_distinct(comparison_group),
    .groups = "drop"
  ) |>
  filter(n_groups == 2) |>
  pull(donor_id)

cat("\nNumber of donors with both groups:\n")
print(length(paired_donors))

# Filter metadata
pb_Glut_comparison_meta_paired <- pb_Glut_comparison_meta |>
  filter(donor_id %in% paired_donors)

# Filter count matrix
pb_Glut_comparison_paired <- pb_Glut_comparison[
  ,
  rownames(pb_Glut_comparison_meta_paired),
  drop = FALSE
]

# Match order
pb_Glut_comparison_meta_paired <-
  pb_Glut_comparison_meta_paired[
    colnames(pb_Glut_comparison_paired),
    ,
    drop = FALSE
  ]

# Check order
stopifnot(
  identical(
    rownames(pb_Glut_comparison_meta_paired),
    colnames(pb_Glut_comparison_paired)
  )
)

# Check paired distribution
cat("\nNumber of paired pseudobulks per group:\n")
print(table(pb_Glut_comparison_meta_paired$comparison_group))

cat("\nPaired donors:\n")
print(table(
  pb_Glut_comparison_meta_paired$donor_id,
  pb_Glut_comparison_meta_paired$comparison_group
))

# Stop if no paired donors are available
if (length(paired_donors) < 2) {
  stop("Insufficient paired donors for DESeq2 analysis.")
}


# =============================================================================
# 7. Make DESeq2 dataset
# =============================================================================

pb_Glut_comparison_meta_paired$comparison_group <- factor(
  pb_Glut_comparison_meta_paired$comparison_group,
  levels = c("FTLD_positive_CEneg", "FTLD_negative_CEpos")
)

pb_Glut_comparison_meta_paired$donor_id <- factor(
  pb_Glut_comparison_meta_paired$donor_id
)

dds_Glut_comparison <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut_comparison_paired),
  colData = pb_Glut_comparison_meta_paired,
  design = ~ donor_id + comparison_group
)


# =============================================================================
# 8. Filter low-expression genes
# =============================================================================

keep <- rowSums(counts(dds_Glut_comparison) >= 10) >= 3

cat("\nNumber of genes before filtering:\n")
print(nrow(dds_Glut_comparison))

cat("\nNumber of genes after filtering:\n")
print(sum(keep))

dds_Glut_comparison <- dds_Glut_comparison[keep, ]


# =============================================================================
# 9. DESeq2
# =============================================================================

dds_Glut_comparison <- DESeq(dds_Glut_comparison)

# FTLD_negative_CEpos vs FTLD_positive_CEneg
res_Glut_comparison <- results(
  dds_Glut_comparison,
  contrast = c(
    "comparison_group",
    "FTLD_negative_CEpos",
    "FTLD_positive_CEneg"
  )
)


# =============================================================================
# 10. Sort results
# =============================================================================

res_Glut_comparison_df <- as.data.frame(res_Glut_comparison) |>
  tibble::rownames_to_column("gene") |>
  arrange(padj)

# Top 20 genes
head(res_Glut_comparison_df, 20)


# =============================================================================
# 11. Make lists of differentially expressed genes
# =============================================================================

# FDR-significant
Glut_comparison_FDR <- res_Glut_comparison_df |>
  filter(!is.na(padj), padj < 0.05)

# Explorative: nominal p-value and log2FC
Glut_comparison_sig_ish <- res_Glut_comparison_df |>
  filter(
    !is.na(pvalue),
    pvalue < 0.05,
    abs(log2FoldChange) > 0.25
  )

# Higher expression in FTLD_negative_CEpos
Glut_comparison_up <- Glut_comparison_sig_ish |>
  filter(log2FoldChange > 0.25)

# Higher expression in FTLD_positive_CEneg
Glut_comparison_down <- Glut_comparison_sig_ish |>
  filter(log2FoldChange < -0.25)

cat("\nFDR-significant genes:\n")
print(nrow(Glut_comparison_FDR))

cat("\nExplorative differentially expressed genes:\n")
print(nrow(Glut_comparison_sig_ish))

cat("\nHigher in FTLD_negative_CEpos:\n")
print(nrow(Glut_comparison_up))

cat("\nHigher in FTLD_positive_CEneg:\n")
print(nrow(Glut_comparison_down))


# =============================================================================
# 12. MA plot
# =============================================================================

plotMA(
  res_Glut_comparison,
  ylim = c(-5, 5),
  main = "Glut: FTLD negative CE-positive vs FTLD positive CE-negative"
)


# =============================================================================
# 13. GO analysis
# =============================================================================

# Use FDR-significant genes for GO enrichment
Glut.sig_ish_pb <- Glut_comparison_FDR

# Separate upregulated and downregulated genes
Up_Glut.sig_ish_pb <- Glut.sig_ish_pb |>
  filter(log2FoldChange > 0.25)

Down_Glut.sig_ish_pb <- Glut.sig_ish_pb |>
  filter(log2FoldChange < -0.25)

genes_up_Glut <- Up_Glut.sig_ish_pb$gene
genes_down_Glut <- Down_Glut.sig_ish_pb$gene


# =============================================================================
# 14. Convert gene identifiers to ENTREZ IDs
# =============================================================================

# UPREGULATED GENES

# Ensembl IDs
genes_ensembl_Glut <- genes_up_Glut[
  grepl("^ENSG", genes_up_Glut)
]

# Gene symbols
genes_symbols_Glut <- genes_up_Glut[
  !grepl("^ENSG", genes_up_Glut)
]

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


# DOWNREGULATED GENES

# Ensembl IDs
genes_ensembl_Glut_down <- genes_down_Glut[
  grepl("^ENSG", genes_down_Glut)
]

# Gene symbols
genes_symbols_Glut_down <- genes_down_Glut[
  !grepl("^ENSG", genes_down_Glut)
]

# Symbol mapping
mapped_symbols_Glut_down <- bitr(
  genes_symbols_Glut_down,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Ensembl mapping
mapped_ensembl_Glut_down <- bitr(
  genes_ensembl_Glut_down,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

genes_down_entrez_all_Glut <- unique(c(
  mapped_symbols_Glut_down$ENTREZID,
  mapped_ensembl_Glut_down$ENTREZID
))


# Check gene mapping
cat("\nNumber of mapped UP genes:\n")
print(length(genes_up_entrez_all_Glut))

cat("\nNumber of mapped DOWN genes:\n")
print(length(genes_down_entrez_all_Glut))

cat("\nOverlap between UP and DOWN genes:\n")
print(length(intersect(
  genes_up_entrez_all_Glut,
  genes_down_entrez_all_Glut
)))


# =============================================================================
# 15. GO enrichment
# =============================================================================

# Higher in FTLD_negative_CEpos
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

# Higher in FTLD_positive_CEneg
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


# =============================================================================
# 16. GO plots
# =============================================================================

dotplot(GO_Glut_Up, showCategory = 15) +
  ggtitle("GO enrichment – Higher in FTLD negative CE-positive")

dotplot(GO_Glut_Down, showCategory = 15) +
  ggtitle("GO enrichment – Higher in FTLD positive CE-negative")


# ================================================================
# 17. Hallmark pathway analysis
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


GSEA_Hallmark <- GSEA(
  geneList = gene_list,
  TERM2GENE = hallmark_genes,
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0
)

Hallmark_results <- as.data.frame(GSEA_Hallmark) %>%
  arrange(p.adjust)

head(Hallmark_results, 20)

dotplot(
  GSEA_Hallmark,
  showCategory = 8,
  split = ".sign"
) +
  facet_grid(. ~ .sign) +
  ggtitle("Hallmark pathway enrichment – Glut")
