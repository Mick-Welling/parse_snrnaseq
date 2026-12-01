Glut_harmony <- readRDS("Glut_harmony")
combined_Glut_FTLD <- subset(Glut_harmony, subset = group = 
)
pb_Glut <- AggregateExpression(
  combined_Glut_FTLD,
  assays = "RNA",
  group.by = "pb_id",
  return.seurat = FALSE
)$RNA

pb_Glut_FTLD <- AggregateExpression(
  combined_Glut_FTLD,
  assays = "RNA",
  group.by = "pb_id",
  return.seurat = FALSE
)$RNA

# Rebuild Metadata
pb_Glut_meta <- combined_Glut@meta.data |>
  dplyr::distinct(pb_id, donor_id, sample) |>
  as.data.frame()

pb_Glut_FTLD_meta <- combined_Glut_FTLD@meta.data |>
  dplyr::distinct(pb_id, donor_id, sample) |>
  as.data.frame()


# Setup Rownames 
rownames(pb_Glut_meta) <- pb_Glut_meta$pb_id
rownames(pb_Glut_FTLD_meta) <- pb_Glut_FTLD_meta$pb_id
# Underscores convert to dash
rownames(pb_Glut_meta) <- gsub("_", "-", rownames(pb_Glut_meta))
rownames(pb_Glut_FTLD_meta) <- gsub("_", "-", rownames(pb_Glut_FTLD_meta))
# Setup order lik pseudobulk matrix
pb_Glut_meta <- pb_Glut_meta[colnames(pb_Glut), ]
pb_Glut_FTLD_meta <- pb_Glut_FTLD_meta[colnames(pb_Glut_FTLD), ]
# Check
stopifnot(identical(
  rownames(pb_meta),
  colnames(pb)
))



pb_Glut_meta$group <- factor(
  pb_Glut_meta$group,
  levels = c("Control", "FTLD")
)

pb_Glut_FTLD_meta$sample <- factor(
  pb_Glut_FTLD_meta$sample,
  levels = c("positive", "TDP_negative")
)

dds_Glut <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut),
  colData = pb_Glut_meta,
  design = ~ group
)

dds_Glut_FTLD <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut_FTLD),
  colData = pb_Glut_FTLD_meta,
  design = ~ sample
)


# Count matrix
head(colnames(pb_Glut_FTLD))

# Metadata
head(rownames(pb_Glut_FTLD_meta))

# Compare
identical(colnames(pb_Glut_FTLD), rownames(pb_Glut_FTLD_meta))

# Missing names
setdiff(colnames(pb_Glut_FTLD), rownames(pb_Glut_FTLD_meta))
setdiff(rownames(pb_Glut_FTLD_meta), colnames(pb_Glut_FTLD))

keep <- rowSums(counts(dds) >= 10) >= 3

dds_Glut <- dds_Glut[keep, ]
dds_Glut_FTLD <- dds_Glut_FTLD[keep, ]

dim(dds_Glut)
dim(dds_Glut_FTLD)
dds_Glut <- DESeq(dds_Glut)
dds_Glut_FTLD <- DESeq(dds_Glut_FTLD)

res_Glut <- results(
  dds_Glut,
  contrast = c("group", "FTLD", "Control")
)
res_Glut_FTLD <- results(
  dds_Glut_FTLD,
  contrast = c("group", "FTLD", "Control")
)

res_df_Glut <- as.data.frame(res_Glut)
res_df_Glut_FTLD <- as.data.frame(res_Glut_FTLD)
res_df_Glut$gene <- rownames(res_df_Glut)
res_df_Glut_FTLD$gene <- rownames(res_df_Glut_FTLD)

res_df_Glut <- res_df_Glut[
  order(res_df_Glut$padj),
]
res_df_Glut_FTLD <- res_df_Glut_FTLD[
  order(res_df_Glut_FTLD$padj),
]

head(res_df_Glut, 20)
head(res_df_Glut_FTLD, 20)

sum(res_df_Glut$padj < 0.05, na.rm = TRUE)
sum(res_df_Glut_FTLD$padj < 0.05, na.rm = TRUE)


Glut_FTLD.sig_ish_pb <- res_df_Glut_FTLD %>%
  filter(pvalue < 0.05)

Glut.sig_ish_pb <- res_df_Glut %>%
  filter(pvalue < 0.05)

Up_Glut_FTLD.sig_ish_pb <- Glut_FTLD.sig_ish_pb%>%
  filter(log2FoldChange > 0.25)
Down_Glut_FTLD.sig_ish_pb <- Glut_FTLD.sig_ish_pb %>%
  filter(log2FoldChange < -0.25)

Up_Glut.sig_ish_pb <- Glut.sig_ish_pb%>%
  filter(log2FoldChange > 0.25)
Down_Glut.sig_ish_pb <- Glut.sig_ish_pb %>%
  filter(log2FoldChange < -0.25)

rownames(Up_Glut.sig)






genes_up_Glut <- rownames(Up_Glut.sig_ish_pb)
genes_down_Glut <- rownames(Down_Glut.sig_ish_pb)
genes_up_Glut_FTLD <- rownames(Up_Glut_FTLD.sig_ish_pb)
genes_down_Glut_FTLD <- rownames(Down_Glut_FTLD.sig_ish_pb)


# Ensembl IDs
genes_ensembl_Glut <- genes_up_Glut[grepl("^ENSG", genes_up_Glut)]
genes_ensembl_Glut_FTLD <- genes_up_Glut_FTLD[grepl("^ENSG", genes_up_Glut_FTLD)]
# Gene symbols
genes_symbols_Glut <- genes_up_Glut[!grepl("^ENSG", genes_up_Glut)]
genes_symbols_Glut_FTLD <- genes_up_Glut_FTLD[!grepl("^ENSG", genes_up_Glut_FTLD)]
# Symbol mapping
mapped_symbols_Glut <- bitr(
  genes_symbols_Glut,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
mapped_symbols_Glut_FTLD <- bitr(
  genes_symbols_Glut_FTLD,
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
mapped_ensembl_Glut_FTLD <- bitr(
  genes_ensembl_Glut_FTLD,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

genes_up_entrez_all_Glut <- unique(c(
  mapped_symbols_Glut$ENTREZID,
  mapped_ensembl_Glut$ENTREZID
))
genes_up_entrez_all_Glut_FTLD <- unique(c(
  mapped_symbols_Glut_FTLD$ENTREZID,
  mapped_ensembl_Glut_FTLD$ENTREZID
))


# Ensembl IDs
# Ensembl IDs
genes_ensembl_Glut <- genes_down_Glut[grepl("^ENSG", genes_down_Glut)]
genes_ensembl_Glut_FTLD <- genes_down_Glut_FTLD[grepl("^ENSG", genes_down_Glut_FTLD)]

# Gene symbols
genes_symbols_Glut <- genes_down_Glut[!grepl("^ENSG", genes_down_Glut)]
genes_symbols_Glut_FTLD <- genes_down_Glut_FTLD[!grepl("^ENSG", genes_down_Glut_FTLD)]

# Symbol mapping
mapped_symbols_Glut_down <- bitr(
  genes_symbols_Glut,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_symbols_Glut_FTLD_down <- bitr(
  genes_symbols_Glut_FTLD,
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

mapped_ensembl_Glut_FTLD_down <- bitr(
  genes_ensembl_Glut_FTLD,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Combine mappings
genes_down_entrez_all_Glut <- unique(c(
  mapped_symbols_Glut_down$ENTREZID,
  mapped_ensembl_Glut_down$ENTREZID
))

genes_down_entrez_all_Glut_FTLD <- unique(c(
  mapped_symbols_Glut_FTLD_down$ENTREZID,
  mapped_ensembl_Glut_FTLD_down$ENTREZID
))

length(genes_up_entrez_all_Glut)
length(genes_down_entrez_all_Glut)
length(genes_up_entrez_all_Glut_FTLD)
length(genes_down_entrez_all_Glut_FTLD)

length(intersect(
  genes_up_entrez_all_Glut,
  genes_down_entrez_all_Glut
))



GO_Glut_Up <- enrichGO(
  gene = genes_up_entrez_all_Glut,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)
GO_Glut_FTLD_Up <- enrichGO(
  gene = genes_up_entrez_all_Glut_FTLD,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.25,
  qvalueCutoff = 0.4,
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

GO_Glut_FTLD_Down <- enrichGO(
  gene = genes_down_entrez_all_Glut_FTLD,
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

dotplot(GO_Glut_FTLD_Up, showCategory = 15) +
  ggtitle("GO enrichment – Glut Upregulated")

dotplot(GO_Glut_FTLD_Down, showCategory = 15) +
  ggtitle("GO enrichment – Glut Downregulated")
