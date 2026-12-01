
pb_Glut <- AggregateExpression(
  Glut_harmony,
  assays = "RNA",
  group.by = "pb_id",
  return.seurat = FALSE
)$RNA

pb_Glut_TDP <- AggregateExpression(
  combined_Glut_TDP,
  assays = "RNA",
  group.by = "pb_id",
  return.seurat = FALSE
)$RNA

# Rebuild Metadata 
pb_Glut_meta <- Glut_harmony@meta.data |>
  dplyr::distinct(pb_id, donor_id, group) |>
  as.data.frame()

pb_Glut_TDP_meta <- combined_Glut_TDP@meta.data |>
  dplyr::distinct(pb_id, donor_id, group) |>
  as.data.frame()


# Setup Rownames 
rownames(pb_Glut_meta) <- pb_Glut_meta$pb_id
rownames(pb_Glut_TDP_meta) <- pb_Glut_TDP_meta$pb_id
# Underscores convert to dashes
rownames(pb_Glut_meta) <- gsub("_", "-", rownames(pb_Glut_meta))
rownames(pb_Glut_TDP_meta) <- gsub("_", "-", rownames(pb_Glut_TDP_meta))
# Setup order like pseudobulk matrix
pb_Glut_meta <- pb_Glut_meta[colnames(pb_Glut), ]
pb_Glut_TDP_meta <- pb_Glut_TDP_meta[colnames(pb_Glut_TDP), ]
# Check
stopifnot(identical(
  rownames(pb_meta),
  colnames(pb)
))



pb_Glut_meta$group <- factor(
  pb_Glut_meta$group,
  levels = c("Control", "FTLD")
)

pb_Glut_TDP_meta$group <- factor(
  pb_Glut_TDP_meta$group,
  levels = c("Control", "FTLD")
)

dds_Glut <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut),
  colData = pb_Glut_meta,
  design = ~ group
)

dds_Glut_TDP <- DESeqDataSetFromMatrix(
  countData = round(pb_Glut_TDP),
  colData = pb_Glut_TDP_meta,
  design = ~ group
)

keep <- rowSums(counts(dds_Glut_TDP) >= 10) >= 3

dds_Glut <- dds_Glut[keep, ]
dds_Glut_TDP <- dds_Glut_TDP[keep, ]

dim(dds_Glut)
dim(dds_Glut_TDP)
dds_Glut <- DESeq(dds_Glut)
dds_Glut_TDP <- DESeq(dds_Glut_TDP)

res_Glut <- results(
  dds_Glut,
  contrast = c("group", "FTLD", "Control")
)
res_Glut_TDP <- results(
  dds_Glut_TDP,
  contrast = c("group", "FTLD", "Control")
)

res_df_Glut <- as.data.frame(res_Glut)
res_df_Glut_TDP <- as.data.frame(res_Glut_TDP)
res_df_Glut$gene <- rownames(res_df_Glut)
res_df_Glut_TDP$gene <- rownames(res_df_Glut_TDP)

res_df_Glut <- res_df_Glut[
  order(res_df_Glut$padj),
]
res_df_Glut_TDP <- res_df_Glut_TDP[
  order(res_df_Glut_TDP$padj),
]

head(res_df_Glut, 20)
head(res_df_Glut_TDP, 20)

sum(res_df_Glut$padj < 0.05, na.rm = TRUE)
sum(res_df_Glut_TDP$padj < 0.05, na.rm = TRUE)


Glut_TDP.sig_ish_pb <- res_df_Glut_TDP %>%
  filter(pvalue < 0.05)

Glut.sig_ish_pb <- res_df_Glut %>%
  filter(pvalue < 0.05)

Up_Glut_TDP.sig_ish_pb <- Glut_TDP.sig_ish_pb%>%
  filter(log2FoldChange > 0.25)
Down_Glut_TDP.sig_ish_pb <- Glut_TDP.sig_ish_pb %>%
  filter(log2FoldChange < -0.25)

Up_Glut.sig_ish_pb <- Glut.sig_ish_pb%>%
  filter(log2FoldChange > 0.25)
Down_Glut.sig_ish_pb <- Glut.sig_ish_pb %>%
  filter(log2FoldChange < -0.25)

rownames(Up_Glut.sig)






genes_up_Glut <- rownames(Up_Glut.sig_ish_pb)
genes_down_Glut <- rownames(Down_Glut.sig_ish_pb)
genes_up_Glut_TDP <- rownames(Up_Glut_TDP.sig_ish_pb)
genes_down_Glut_TDP <- rownames(Down_Glut_TDP.sig_ish_pb)


# Ensembl IDs
genes_ensembl_Glut <- genes_up_Glut[grepl("^ENSG", genes_up_Glut)]
genes_ensembl_Glut_TDP <- genes_up_Glut_TDP[grepl("^ENSG", genes_up_Glut_TDP)]
# Gene symbols
genes_symbols_Glut <- genes_up_Glut[!grepl("^ENSG", genes_up_Glut)]
genes_symbols_Glut_TDP <- genes_up_Glut_TDP[!grepl("^ENSG", genes_up_Glut_TDP)]
# Symbol mapping
mapped_symbols_Glut <- bitr(
  genes_symbols_Glut,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
mapped_symbols_Glut_TDP <- bitr(
  genes_symbols_Glut_TDP,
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
mapped_ensembl_Glut_TDP <- bitr(
  genes_ensembl_Glut_TDP,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

genes_up_entrez_all_Glut <- unique(c(
  mapped_symbols_Glut$ENTREZID,
  mapped_ensembl_Glut$ENTREZID
))
genes_up_entrez_all_Glut_TDP <- unique(c(
  mapped_symbols_Glut_TDP$ENTREZID,
  mapped_ensembl_Glut_TDP$ENTREZID
))


# Ensembl IDs
# Ensembl IDs
genes_ensembl_Glut <- genes_down_Glut[grepl("^ENSG", genes_down_Glut)]
genes_ensembl_Glut_TDP <- genes_down_Glut_TDP[grepl("^ENSG", genes_down_Glut_TDP)]

# Gene symbols
genes_symbols_Glut <- genes_down_Glut[!grepl("^ENSG", genes_down_Glut)]
genes_symbols_Glut_TDP <- genes_down_Glut_TDP[!grepl("^ENSG", genes_down_Glut_TDP)]

# Symbol mapping
mapped_symbols_Glut_down <- bitr(
  genes_symbols_Glut,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

mapped_symbols_Glut_TDP_down <- bitr(
  genes_symbols_Glut_TDP,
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

mapped_ensembl_Glut_TDP_down <- bitr(
  genes_ensembl_Glut_TDP,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Combine mappings
genes_down_entrez_all_Glut <- unique(c(
  mapped_symbols_Glut_down$ENTREZID,
  mapped_ensembl_Glut_down$ENTREZID
))

genes_down_entrez_all_Glut_TDP <- unique(c(
  mapped_symbols_Glut_TDP_down$ENTREZID,
  mapped_ensembl_Glut_TDP_down$ENTREZID
))

length(genes_up_entrez_all_Glut)
length(genes_down_entrez_all_Glut)
length(genes_up_entrez_all_Glut_TDP)
length(genes_down_entrez_all_Glut_TDP)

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
GO_Glut_TDP_Up <- enrichGO(
  gene = genes_up_entrez_all_Glut_TDP,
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

table(combined_Glut_FTLD$TDP43_splicing_positive, combined_Glut_FTLD$sample)

GO_Glut_TDP_Down <- enrichGO(
  gene = genes_down_entrez_all_Glut_TDP,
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

dotplot(GO_Glut_TDP_Up, showCategory = 15) +
  ggtitle("GO enrichment – Glut Upregulated")

dotplot(GO_Glut_TDP_Down, showCategory = 15) +
  ggtitle("GO enrichment – Glut Downregulated")
