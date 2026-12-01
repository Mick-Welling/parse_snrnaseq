setwd("C:/Users/smikk/OneDrive - UvA/UCL/Seurat objects")

Glia <- readRDS("combined_Non-Neuronal")


# 1. Normalise expression
Glia <- NormalizeData(Glia)

# 2. Select 2.000 variable genes
Glia <- FindVariableFeatures(
  Glia,
  selection.method = "vst",
  nfeatures = 2000
)

# 3. Scale only variable genes
Glia <- ScaleData(
  Glia,
  features = VariableFeatures(Glia)
)

# 4. PCA
Glia <- RunPCA(
  Glia,
  features = VariableFeatures(Glia),
  npcs = 30
)

# 5. Clustering and UMAP
Glia <- FindNeighbors(Glia, dims = 1:30)
Glia <- FindClusters(Glia, resolution = 0.5)
Glia <- RunUMAP(Glia, dims = 1:30)

# Bewaar de oorspronkelijke analyse
Glia_harmony <- Glia

# Controleer of donor_id beschikbaar is
table(Glia_harmony$donor_id)

# Corrigeer de PCA-embedding voor donorverschillen
Glia_harmony <- RunHarmony(
  Glia_harmony,
  group.by.vars = "donor_id",
  reduction.use = "pca",
  dims.use = 1:30
)

Glia_harmony <- FindNeighbors(
  Glia_harmony,
  reduction = "harmony",
  dims = 1:30
)

Glia_harmony <- FindClusters(
  Glia_harmony,
  resolution = 0.5
)

Glia_harmony <- RunUMAP(
  Glia_harmony,
  reduction = "harmony",
  dims = 1:30,
)


DimPlot(
  Glia_harmony,
  group.by = "seurat_clusters",
  label = TRUE
) +
  ggtitle("")

FeaturePlot(
  Glia_harmony,
  features = "RBFOX3",
  min.cutoff = 0,
  max.cutoff = "q50",
  split.by = "sample"
)


donor_distribution <- Glia_harmony@meta.data %>%
  dplyr::count(seurat_clusters, donor_id) %>%
  group_by(seurat_clusters) %>%
  mutate(percentage = n / sum(n) * 100)

ggplot(donor_distribution,
       aes(x = seurat_clusters,
           y = percentage,
           fill = donor_id)) +
  geom_col() +
  labs(
    title = "Donor distribution across Seurat clusters",
    x = "Seurat cluster",
    y = "Cells (%)",
    fill = "Donor"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
)


# Check number of cells per donor and sample
table(
  Glia_harmony$donor_id,
  Glia_harmony$sample
)

# Check assay and available layers
DefaultAssay(Glia_harmony)
Layers(Glia_harmony[["RNA"]])



# Create unique pseudobulk identifiers
Glia_subset$pb_id <- paste(
  Glia_subset$donor_id,
  Glia_subset$sample,
  sep = "__"
)

# Aggregate raw RNA counts per donor and sample
pb_counts <- AggregateExpression(
  Glia_subset,
  assays = "RNA",
  group.by = "pb_id",
  return.seurat = FALSE
)$RNA

# Create pseudobulk metadata
pb_meta <- Glia_subset@meta.data %>%
  dplyr::select(pb_id, donor_id, sample) %>%
  distinct()

# Match metadata to aggregated count matrix
pb_meta$pb_id_agg <- gsub("_", "-", pb_meta$pb_id)

pb_meta <- pb_meta[
  match(colnames(pb_counts), pb_meta$pb_id_agg),
]

# Check alignment
stopifnot(
  all(pb_meta$pb_id_agg == colnames(pb_counts))
)

# Set sample as a factor
pb_meta$sample <- factor(
  pb_meta$sample,
  levels = c("TDP_negative", "positive", "K_negative")
)

rownames(pb_meta) <- pb_meta$pb_id_agg

# Check pseudobulk sample distribution
table(pb_meta$sample)

# Number of unique donors
length(unique(pb_meta$donor_id))

# Donor distribution across groups
table(pb_meta$donor_id, pb_meta$sample)

# Check whether each donor has multiple groups
table(rowSums(table(pb_meta$donor_id, pb_meta$sample) > 0))



# Prepare count matrix
count_matrix <- as.matrix(pb_counts)
storage.mode(count_matrix) <- "integer"

# Prepare metadata
pb_meta$donor_id <- factor(pb_meta$donor_id)

pb_meta$sample <- factor(
  pb_meta$sample,
  levels = c("TDP_negative", "positive", "K_negative")
)

# Ensure metadata and counts are aligned
pb_meta <- pb_meta[colnames(count_matrix), , drop = FALSE]

stopifnot(
  identical(rownames(pb_meta), colnames(count_matrix))
)

# Check design matrix rank
design_matrix <- model.matrix(
  ~ donor_id + sample,
  data = pb_meta
)

stopifnot(
  qr(design_matrix)$rank == ncol(design_matrix)
)

# Filter lowly expressed genes
keep_genes <- rowSums(count_matrix >= 10) >= 3

count_matrix_filtered <- count_matrix[keep_genes, ]

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix_filtered,
  colData = pb_meta,
  design = ~ donor_id + sample
)

# Run DESeq2
dds <- DESeq(dds)

# Check model coefficients
resultsNames(dds)

# K_negative vs TDP_negative
res_K_vs_TDP <- results(
  dds,
  contrast = c("sample", "K_negative", "TDP_negative")
)

# K_negative vs positive (double-positive)
res_K_vs_DP <- results(
  dds,
  contrast = c("sample", "K_negative", "positive")
)

# Convert to data frames and sort by adjusted p-value
res_K_vs_TDP_df <- as.data.frame(res_K_vs_TDP) %>%
  tibble::rownames_to_column("gene") %>%
  arrange(padj)

res_K_vs_DP_df <- as.data.frame(res_K_vs_DP) %>%
  tibble::rownames_to_column("gene") %>%
  arrange(padj)

# Significant genes
sig_K_vs_TDP <- res_K_vs_TDP_df %>%
  filter(!is.na(padj), padj < 0.05)

sig_K_vs_DP <- res_K_vs_DP_df %>%
  filter(!is.na(padj), padj < 0.05)

# Number of significant genes
nrow(sig_K_vs_TDP)
nrow(sig_K_vs_DP)

# Top 20 genes
head(sig_K_vs_TDP, 20)
head(sig_K_vs_DP, 20)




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
gsea_df <- as.data.frame(res_K_vs_TDP) %>%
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
  ggtitle("Hallmark pathway enrichment – K_neg_Glia vs TDP_neg_Glia")
