
# =============================================================================
# PSEUDOBULK DESeq2: FTLD TDP-negative vs Control
# Glutamatergic neurons
# Independent donor-level analysis
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(DESeq2)
  library(ggplot2)
  library(tibble)
})

# =============================================================================
# 1. Select relevant cells
# =============================================================================


# combined_Glut_TDP

# Control present groups
table(combined_Glut$group, useNA = "ifany")

# Check TDP43 status
table(
  combined_Glut$group,
  combined_Glut$TDP43_splicing_positive,
  useNA = "ifany"
)

# Select FTLD TDP43_splice_positive + all Control cells
combined_Glut_FTLD_TDPneg_Control <- Glut_harmony

# Make a comparison variable
combined_Glut_FTLD_TDPneg_Control$analysis_group <- NA_character_

# Controls
combined_Glut_FTLD_TDPneg_Control$analysis_group[
  combined_Glut_FTLD_TDPneg_Control$group == "Control"
] <- "Control"

# FTLD TDP-negative
combined_Glut_FTLD_TDPneg_Control$analysis_group[
  combined_Glut_FTLD_TDPneg_Control$group == "FTLD" &
    as.character(
      combined_Glut_FTLD_TDPneg_Control$TDP43_splicing_positive
    ) %in% c("TRUE")
] <- "FTLD_TDP_CE"

# Delete remaining cells
combined_Glut_FTLD_TDPneg_Control <- subset(
  combined_Glut_FTLD_TDPneg_Control,
  subset = analysis_group %in% c("Control", "FTLD_TDP_CE")
)

# Check selected cells
table(combined_Glut_FTLD_TDPneg_Control$analysis_group)

# Check metadata
stopifnot(
  !any(is.na(combined_Glut_FTLD_TDPneg_Control$donor_id)),
  !any(is.na(combined_Glut_FTLD_TDPneg_Control$analysis_group))
)


# =============================================================================
# 2. Make unique pseudobulk-ID per donor and condition
# =============================================================================

combined_Glut_FTLD_TDPneg_Control$pb_id <- paste(
  combined_Glut_FTLD_TDPneg_Control$donor_id,
  combined_Glut_FTLD_TDPneg_Control$analysis_group,
  sep = "__"
)

# Check every donor has 1 conditon
donor_condition_check <- combined_Glut_FTLD_TDPneg_Control@meta.data %>%
  dplyr::distinct(donor_id, analysis_group) %>%
  dplyr::count(donor_id)

if (any(donor_condition_check$n > 1)) {
  stop("One or more donors are present in both coniditions.")
}


# =============================================================================
# 3. AggregateExpression: raw counts per pseudobulk
# =============================================================================

pb_Glut_FTLD_TDPneg_Control <- AggregateExpression(
  combined_Glut_FTLD_TDPneg_Control,
  assays = "RNA",
  group.by = "pb_id",
  return.seurat = FALSE
)$RNA


# =============================================================================
# 4. Make metadata matching the count matrix
# =============================================================================
library(dplyr)

sample_names <- colnames(pb_Glut_FTLD_TDPneg_Control)
sample_donors <- sub("--.*$", "", sample_names)

donor_meta <- combined_Glut_FTLD_TDPneg_Control@meta.data %>%
  dplyr::select(donor_id, group, analysis_group) %>%
  distinct()

pb_Glut_FTLD_TDPneg_Control_meta <- data.frame(
  sample_id = sample_names,
  donor_id = sample_donors,
  stringsAsFactors = FALSE
) %>%
  left_join(
    donor_meta %>%
      dplyr::select(donor_id, group, analysis_group),
    by = "donor_id"
  ) %>%
  as.data.frame()

# Set sample-ID's as rownames 
rownames(pb_Glut_FTLD_TDPneg_Control_meta) <-
  pb_Glut_FTLD_TDPneg_Control_meta$sample_id

# Group distribution
table(pb_Glut_FTLD_TDPneg_Control_meta$analysis_group)

# Check all samples hav one group
stopifnot(
  !any(is.na(pb_Glut_FTLD_TDPneg_Control_meta$analysis_group))
)

# Check all samples match exactly
stopifnot(
  identical(
    rownames(pb_Glut_FTLD_TDPneg_Control_meta),
    colnames(pb_Glut_FTLD_TDPneg_Control)
  )
)


pb_Glut_FTLD_TDPneg_Control_meta$analysis_group <- factor(
  pb_Glut_FTLD_TDPneg_Control_meta$analysis_group,
  levels = c("Control", "FTLD_TDP_CE")
)

pb_Glut_FTLD_TDPneg_Control_meta$analysis_group[is.na(pb_Glut_FTLD_TDPneg_Control_meta$analysis_group)] <- "FTLD_TDP_CE"

dds_Glut_FTLD_CE_Control <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut_FTLD_TDPneg_Control),
  colData = pb_Glut_FTLD_TDPneg_Control_meta,
  design = ~ analysis_group
)

dds_Glut_FTLD_CE_Control <- DESeq(dds_Glut_FTLD_CE_Control)

res_Glut_FTLD_CE_Control <- results(
  dds_Glut_FTLD_CE_Control,
  contrast = c("analysis_group", "FTLD_TDP_CE", "Control")
)
# =============================================================================
# 5. Check distribution across donors and conditions
# =============================================================================

cat("\nnumber of pseudobulk samples per group:\n")

print(
  table(pb_Glut_FTLD_TDPneg_Control_meta$analysis_group)
)

cat("\nNumber of cells per donor and group:\n")

print(
  table(
    pb_Glut_FTLD_TDPneg_Control_meta$analysis_group
  )
)

cat("\nNumber of donors per group:\n")

print(
  pb_Glut_FTLD_TDPneg_Control_meta %>%
    distinct(donor_id, analysis_group) %>%
    dplyr::count(analysis_group)
)


# =============================================================================
# 6. Make DESeq2 dataset
# =============================================================================


# Set control as referencegroup
pb_Glut_FTLD_TDPneg_Control_meta$analysis_group <- factor(
  pb_Glut_FTLD_TDPneg_Control_meta$analysis_group,
  levels = c("Control", "FTLD_TDP_CE")
)

# Check levels
table(
  pb_Glut_FTLD_TDPneg_Control_meta$analysis_group
)

# DESeq2 dataset
dds_Glut_FTLD_TDPneg_Control <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut_FTLD_TDPneg_Control),
  colData = pb_Glut_FTLD_TDPneg_Control_meta,
  design = ~ analysis_group
)


# =============================================================================
# 7. Filter low-expression genes
# =============================================================================

keep <- rowSums(
  counts(dds_Glut_FTLD_TDPneg_Control) >= 10
) >= 3

cat("\nNumber of genes before filtering:\n")
print(nrow(dds_Glut_FTLD_TDPneg_Control))

cat("\nNumber of genen after filtering:\n")
print(sum(keep))

dds_Glut_FTLD_TDPneg_Control <-
  dds_Glut_FTLD_TDPneg_Control[keep, ]


# =============================================================================
# 8. apply DESeq2
# =============================================================================

dds_Glut_FTLD_TDPneg_Control <- DESeq(
  dds_Glut_FTLD_TDPneg_Control
)


# =============================================================================
# 9. Extract results
# =============================================================================



res_Glut_FTLD_TDPneg_Control <- results(
  dds_Glut_FTLD_TDPneg_Control,
  contrast = c(
    "analysis_group",
    "FTLD_TDP_CE",
    "Control"
  )
)


# =============================================================================
# 10. Sort and export results
# =============================================================================

res_Glut_FTLD_TDPneg_Control_df <-
  as.data.frame(res_Glut_FTLD_TDPneg_Control) %>%
  tibble::rownames_to_column("gene") %>%
  arrange(padj)

# Top 20 genes
head(res_Glut_FTLD_TDPneg_Control_df, 20)



# =============================================================================
# 11. Make lists of differentialy expressed genes
# =============================================================================

# FDR-significant
Glut_FTLD_TDPneg_Control_sig <-
  res_Glut_FTLD_TDPneg_Control_df %>%
  filter(
    !is.na(padj),
    padj < 0.05
  )

# Explorative: nominal p-value + log2FC
Glut_FTLD_TDPneg_Control_sig_ish <-
  res_Glut_FTLD_TDPneg_Control_df %>%
  filter(
    !is.na(pvalue),
    pvalue < 0.05,
    abs(log2FoldChange) > 0.25
  )

# Higher in FTLD TDP-negative
Glut_FTLD_TDPneg_Control_up <-
  Glut_FTLD_TDPneg_Control_sig_ish %>%
  filter(log2FoldChange > 0.25)

# Higher in Control
Glut_FTLD_TDPneg_Control_down <-
  Glut_FTLD_TDPneg_Control_sig_ish %>%
  filter(log2FoldChange < -0.25)

cat("\nFDR-significant genes:\n")
print(nrow(Glut_FTLD_TDPneg_Control_sig))

cat("\nExplorative differentially expressed genes:\n")
print(nrow(Glut_FTLD_TDPneg_Control_sig_ish))

cat("\nHigher in FTLD TDP-negative:\n")
print(nrow(Glut_FTLD_TDPneg_Control_up))

cat("\nHigher in Control:\n")
print(nrow(Glut_FTLD_TDPneg_Control_down))


# =============================================================================
# 12. MA plot
# =============================================================================

plotMA(
  res_Glut_FTLD_TDPneg_Control,
  ylim = c(-5, 5),
  main = "Glut: FTLD TDP-negative vs Control"
)


# =============================================================================
# 13. Volcano plot
# =============================================================================

volcano_Glut_FTLD_TDPneg_Control <-
  res_Glut_FTLD_TDPneg_Control_df %>%
  filter(
    !is.na(padj),
    !is.na(log2FoldChange)
  ) %>%
  mutate(
    significance = case_when(
      padj < 0.05 & log2FoldChange > 0.25 ~ "Higher in FTLD TDP-negative",
      padj < 0.05 & log2FoldChange < -0.25 ~ "Higher in Control",
      TRUE ~ "Not significant"
    )
  )

ggplot(
  volcano_Glut_FTLD_TDPneg_Control,
  aes(
    x = log2FoldChange,
    y = -log10(padj),
    color = significance
  )
) +
  geom_point(alpha = 0.6, size = 1) +
  geom_vline(
    xintercept = c(-0.25, 0.25),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  labs(
    title = "Glut: FTLD TDP-negative vs Control",
    x = "Log2 Fold Change",
    y = "-Log10 adjusted p-value",
    color = "Expression"
  ) +
  theme_classic()

# ================================================================
# 14. GO analysyis
# ================================================================


head(res_Glut_FTLD_TDPneg_Control_df, 20)

sum(res_Glut_FTLD_TDPneg_Control_df$pvalue < 0.05, na.rm = TRUE)



Glut.sig_ish_pb <- res_Glut_FTLD_TDPneg_Control_df %>%
  filter(pvalue < 0.05)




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
  ont = "BP",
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
gsea_df <- as.data.frame(res_Glut_TDP) %>%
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

