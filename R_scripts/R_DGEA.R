
library(dplyr)
library(ggplot2)
library(scales)
library(stringr)
library(tidyr)
library(Seurat)
library(harmony)
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(presto)
library(MAST)
library(shadowtext)
library(msigdbr)
library(tibble)
library(UpSetR)
library(ComplexUpset)
library(randomcoloR)
library(readxl)
library(fgsea)
library(pheatmap)
library(matrix)
library(data.table)


my_colors <- function(n) {
  randomcoloR::distinctColorPalette(n)
}

scale_color_random <- function(...) {
  ggplot2::discrete_scale(
    aesthetics = "colour",
    palette = function(n) my_colors(n),
    ...
  )
}

scale_fill_random <- function(...) {
  ggplot2::discrete_scale(
    aesthetics = "fill",
    palette = function(n) my_colors(n),
    ...
  )
}


setwd("C:/Users/smikk/OneDrive - UvA/UCL/Seurat objects")
base_dir <- "C:/Users/smikk/OneDrive - UvA/UCL"
output_dir <- file.path(base_dir, "splice_junction_results")

combined <- readRDS("combined_all")


loaded_objects <- readRDS(
  file.path(output_dir, "splice_junction_analysis_objects.rds")
)

cell_final <- loaded_objects$cell_final


unique(combined$path_diag)



# Check barcodes
anyDuplicated(cell_final$barcode_original)

# Make metadata
cell_metadata <- cell_final %>%
  select(
    barcode_original,
    n_TDP43_junctions,
    total_TDP43_UMIs,
    TDP43_splicing_positive
  )

# Couple metadata 
metadata <- cell_metadata[
  match(combined$bc_wells, cell_metadata$barcode_original),
]

# Check order
stopifnot(
  identical(metadata$barcode_original, combined$bc_wells)
)


# Add metadata 
rownames(metadata) <- colnames(combined)

combined <- AddMetaData(
  combined,
  metadata = metadata %>%
    select(-barcode_original)
)



meta <- combined@meta.data

colnames(meta)

# Number per diagnosis
table(meta$path_diag, useNA = "ifany")

# Number per donor and diagnosis
unique(meta[, c("donor_id", "path_diag")]) |>
  count(path_diag)

# Number per celltype
table(meta$predicted.class)

meta |>
  distinct(donor_id, path_diag) |>
  count(donor_id) |>
  filter(n > 1)

combined$group <- ifelse(
  combined$path_diag == "control",
  "Control",
  ifelse(
    combined$path_diag %in% c(
      "FTLD-TDPA",
      "FTLD-TDP A",
      "FTLD-TDP B",
      "FTLD-TDPC"
    ),
    "FTLD",
    NA
  )
)

table(combined$group, useNA = "ifany")

# Check combination of donor and group
combined$pb_id <- paste(
  combined$donor_id,
  combined$group,
  sep = "_"
)

combined_filtered <- subset(
  combined,
  cells = colnames(combined)[
    !is.na(combined@meta.data$group) &
      !is.na(combined@meta.data$donor_id) &
      combined@meta.data$donor_id != "unassigned"
  ]
)


pb <- AggregateExpression(
  combined_Glut_pos,
  assays = "RNA",
  group.by = "pb_id",
  return.seurat = FALSE
)$RNA


# Rebuild Metadata
pb_meta <- combined_Glut_pos@meta.data |>
  dplyr::distinct(pb_id, donor_id, group) |>
  as.data.frame()

# Setup Rownames 
rownames(pb_meta) <- pb_meta$pb_id

# Underscores to dashes
rownames(pb_meta) <- gsub("_", "-", rownames(pb_meta))

# setup order as pseudobulk matrix
pb_meta <- pb_meta[colnames(pb), ]

# Check
stopifnot(identical(
  rownames(pb_meta),
  colnames(pb)
))



pb_meta$group <- factor(
  pb_meta$group,
  levels = c("Control", "FTLD")
)

dds <- DESeqDataSetFromMatrix(
  countData = round(pb),
  colData = pb_meta,
  design = ~ group
)

keep <- rowSums(counts(dds) >= 10) >= 3

dds <- dds[keep, ]

dim(dds)
dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("group", "FTLD", "Control")
)

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

res_df <- res_df[
  order(res_df$padj),
]

head(res_df, 20)

sum(res_df$padj < 0.05, na.rm = TRUE)

Glut_pos.sig_ish_pb <- res_df %>%
  filter(pvalue < 0.05)

Up_Glut_pos.sig_ish_pb <- Glut.sig_ish_pb%>%
  filter(log2FoldChange > 0.25)
Down_Glut_pos.sig_ish_pb <- Glut.sig_ish_pb %>%
  filter(log2FoldChange < -0.25)
rownames(Up_Glut.sig)



table(combined$predicted.class)
combined_Glut <- subset(combined, subset = predicted.class == "Glutamatergic")
combined_Glia <- subset(combined, subset = predicted.class == "Non-Neuronal")
combined_Gaba <- subset(combined, subset = predicted.class == "GABAergic")

combined_Glut_pos <- subset(combined_Glut, subset = sample == "positive")
combined_Glut_TDP <- subset(Glut_harmony, subset = sample == "TDP_negative")
combined_Glut_K <- subset(combined_Glut, subset = sample == "K_negative")

combined_Glut_FTLD_TDP <- subset(combined_Glut_TDP, subset = group == "FTLD")
combined_Glut_Control <- subset(combined_Glut, subset = group == "Control")

Idents(combined_Gaba) <- "group"
levels(Idents(combined_filtered))

DefaultAssay(combined_filtered) <- "RNA"
combined_Glut <- JoinLayers(combined_Glut)
combined_Glia <- JoinLayers(combined_Glia)
combined_Gaba <- JoinLayers(combined_Gaba)
Layers(combined_Glut[["RNA"]])
saveRDS(combined_Glut, "combined_Glutamatergic")
saveRDS(combined_Gaba, "combined_GABAergic")
saveRDS(combined_Glia, "combined_Non-Neuronal")

combined_Glut <- readRDS("combined_Glutamatergic")
Glut_harmony <- readRDS("Glut_harmony")
combined_Glia <- readRDS("combined_Non-Neuronal")
combined_Gaba <- readRDS("combined_GABAergic")

markers_combined_Gaba <- FindMarkers(
  combined_Gaba,
  ident.1 = "FTLD",
  ident.2 = "Control",
  test.use = "wilcox",
  min.pct = 0.05,
  logfc.threshold = 0.25
)

top.markers_combined_Gaba <- markers_combined_Gaba %>%
  filter(p_val < 0.05)  # alleen significante genen

genes.FTLD_Gaba <- rownames(top.markers_combined_Gaba)

FTLD.markers_Gaba <- FindMarkers(
  combined_Gaba,
  ident.1 = "FTLD",
  ident.2 = "Control",
  test.use = "MAST",   # standard, robust
  latent.vars = "donor_id",
  features = genes.FTLD_Gaba
)

FTLD.markers_Glut <- readRDS("FTLD_markers_Glutamatergic")
saveRDS(FTLD.markers_Gaba, "FTLD_markers_GABAergic")

Glut.sig <- FTLD.markers_Glut %>%
  filter(p_val_adj < 0.05)

Up_Glut.sig <- Glut.sig %>%
  filter(avg_log2FC > 0.25)
Down_Glut.sig <- Glut.sig %>%
  filter(avg_log2FC < -0.25)
rownames(Up_Glut.sig)


genes_up <- rownames(Up_Glut_pos.sig_ish_pb)
genes_down <- rownames(Down_Glut_pos.sig_ish_pb)


# Ensembl IDs
genes_ensembl <- genes_up[grepl("^ENSG", genes_up)]

# Gene symbols
genes_symbols <- genes_up[!grepl("^ENSG", genes_up)]

# Symbol mapping
mapped_symbols <- bitr(
  genes_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Ensembl mapping
mapped_ensembl <- bitr(
  genes_ensembl,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

genes_up_entrez_all <- unique(c(
  mapped_symbols$ENTREZID,
  mapped_ensembl$ENTREZID
))


# Ensembl IDs
genes_ensembl <- genes_down[grepl("^ENSG", genes_down)]

# Gene symbols
genes_symbols <- genes_down[!grepl("^ENSG", genes_down)]

# Symbol mapping
mapped_symbols <- bitr(
  genes_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# Ensembl mapping
mapped_ensembl <- bitr(
  genes_ensembl,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

genes_down_entrez_all <- unique(c(
  mapped_symbols$ENTREZID,
  mapped_ensembl$ENTREZID
))
length(genes_down_entrez_all)
head(genes_up_entrez_all)

GO_Glut_Up <- enrichGO(
  gene = genes_up_entrez_all,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

GO_Glut_Down <- enrichGO(
  gene = genes_down_entrez_all,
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

