saveRDS(combined_Glut, "combined_Glut_262")
combined_Glut <- subset(seurat_object, subset = predicted.class == "Glutamatergic")
combined_Glut <- readRDS("combined_Glut_262")
rm(seurat_object)
# ====================================================================
# 15.Make UMAP plot for checking CE localisation 
# ====================================================================

# 1. Normalise expression
combined_Glut <- NormalizeData(combined_Glut)

# Assay layers
Layers(combined_Glut[["RNA"]])

# Assay information
Assays(combined_Glut)
DefaultAssay(combined_Glut)

# 2. Select 2.000 variable genes
combined_Glut <- FindVariableFeatures(
  combined_Glut,
  selection.method = "vst",
  nfeatures = 2000
)

# 3. Scale only variable genes
combined_Glut <- ScaleData(
  combined_Glut,
  features = VariableFeatures(combined_Glut)
)

# 4. PCA
combined_Glut <- RunPCA(
  combined_Glut,
  features = VariableFeatures(combined_Glut),
  npcs = 30
)

# 5. Clustering and UMAP
combined_Glut <- FindNeighbors(combined_Glut, dims = 1:30)
combined_Glut <- FindClusters(combined_Glut, resolution = 0.5)
combined_Glut <- RunUMAP(combined_Glut, dims = 1:30)

DimPlot(
  combined_Glut,
  reduction = "umap",
  group.by = "seurat_clusters"
) + scale_color_random()

# Bewaar de oorspronkelijke analyse
Glut_harmony <- combined_Glut

# Controleer of donor_id beschikbaar is
table(Glut_harmony$donor_id)

# Corrigeer de PCA-embedding voor donorverschillen
Glut_harmony <- RunHarmony(
  Glut_harmony,
  group.by.vars = "donor_id",
  reduction.use = "pca",
  dims.use = 1:30
)

Glut_harmony <- FindNeighbors(
  Glut_harmony,
  reduction = "harmony",
  dims = 1:30
)

Glut_harmony <- FindClusters(
  Glut_harmony,
  resolution = 0.5
)

Glut_harmony <- RunUMAP(
  Glut_harmony,
  reduction = "harmony",
  dims = 1:30,
)


DimPlot(
  Glut_harmony,
  group.by  = "donor_id",
  label = TRUE, 
  reduction = "umap_harmony"
) +
  scale_color_random()

table(CE_cls$seurat_clusters, CE_cls$donor_id)

Idents(Glut_harmony) <- "seurat_clusters"

markers_12 <- FindMarkers(
  Glut_harmony,
  ident.1 = "12",
  test.use = "wilcox"
)

top_markers_12

top_markers_12 <- markers_12 %>%
  filter(p_val_adj < 0.05,
         pct.1 > 0.3,
         pct.2 < 0.1) %>%
  arrange(desc(avg_log2FC))

Idents(Glut_harmony) <- "TDP43_splicing_positive"
clusters_CE <- c("13", "0", "14", "3", "1")
markers_per_cluster <- list()


# Define clusters to analyze
clusters_to_analyze <- c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "11", "13", "14")

markers_per_cluster <- list()

for (cl in clusters_to_analyze) {
  
  message("Analyzing cluster ", cl)
  
  
  cl_obj <- subset(
    Glut_harmony,
    subset = seurat_clusters == cl
  )
  
  
  cl_obj$CE_group <- ifelse(
    tolower(as.character(cl_obj$TDP43_splicing_positive)) == "true",
    "CE_positive",
    "CE_negative"
  )
  
  Idents(cl_obj) <- "CE_group"
  
  
  print(table(Idents(cl_obj)))
  
  
  if (any(table(Idents(cl_obj)) < 3) ||
      !all(c("CE_positive", "CE_negative") %in% levels(Idents(cl_obj)))) {
    message("Skipping cluster ", cl, ": insufficient cells")
    next
  }
  
  
  markers_per_cluster[[cl]] <- FindMarkers(
    cl_obj,
    ident.1 = "CE_positive",
    ident.2 = "CE_negative",
    test.use = "wilcox",
    min.pct = 0.1,
    logfc.threshold = 0.25,
    densify = FALSE
  )
}
significant_markers <- lapply(
  markers_per_cluster,
  function(x) {
    x %>%
      dplyr::filter(p_val_adj < 0.05)
  }
)




saveRDS(Glut_harmony, "Glut_harmony")
Glut_harmony <- readRDS("Glut_harmony")
saveRDS(markers_CE, "markers_CE")

top_markers_CE <- markers_CE %>%
  filter(p_val_adj < 0.05,
         avg_log2FC > 0.5) %>%
  arrange(desc(avg_log2FC))

bottom_markers_CE <- markers_CE %>%
  filter(p_val_adj < 0.05,
         avg_log2FC < -0.5) %>%
  arrange(desc(-avg_log2FC))

head(bottom_markers_CE, 40)

combined_Glut <- AddModuleScore(
  object = combined_Glut,
  features = list(head(rownames(top_markers_CE), 20)),
  name = "Top_CE"
)

combined_Glut <- AddModuleScore(
  object = combined_Glut,
  features = list(head(rownames(bottom_markers_CE), 20)),
  name = "Bottom_CE"
)

table(cl_19$donor_id)

Glut_harmony <- AddModuleScore(
  object = Glut_harmony,
  features = c("GABRA6", "NEUROD1", "CBLN3", "SLC17A7", "ZIC1", "PAX6", "BARHL1","ATOH1"),
  name = "Cerbelar_granule_markers"
)

Glut_harmony <- AddModuleScore(
  object = Glut_harmony,
  features = c("GAD1", "GAD2", "SLC6A1", "LHX6", "DLX1", "DLX2", "PVALB","SST", "LAMP5"),
  name = "Interneurons_markers"
)
# ====================================================================
# 16.Check TDP43 expression
# ====================================================================
cl_12 <- subset(Glut_harmony, subset = seurat_clusters == "12")
CE_cls <- subset(
  Glut_harmony,
  subset = seurat_clusters %in% c("13", "0", "14", "3", "1")
)
table(cl_12$predicted.subclass)

FeaturePlot(
  seurat_obj,
  features = "PDE11A",
  min.cutoff = 0,
  max.cutoff = "q25",
  split.by = "group"
)

table(seurat_obj$TDP43_splicing_positive[seurat_obj$seurat_clusters == "9"])

colnames(Glut_harmony@meta.data)
meta <- Glut_harmony@meta.data
unique(meta$sublibrary)

df <- Glut_harmony@meta.data 


head(df)
ggplot(df, aes(x = seurat_clusters, y = nFeature_RNA, fill = seurat_clusters)) +
  geom_violin(
    position = position_dodge(0.8),
    scale = "width",
    trim = TRUE
  ) +
  labs(
    title = "Gene count per cell:",
    x = "seurat_custers",
    y = "Number of genes",
    fill = "seurat clusters"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggplot(df, aes(x = seurat_clusters, y = nCount_RNA, fill = seurat_clusters)) +
  geom_violin(
    position = position_dodge(0.8),
    scale = "width",
    trim = TRUE
  ) +
  labs(
    title = "UMI count per cell:",
    x = "seurat_clusters",
    y = "Number of UMIs",
    fill = "seurat_clusters"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

df_clean <- df %>%
  filter(!is.na(Ce_status))

stats <- df_clean %>%
  summarise(
    n_Ce_positive = sum(Ce_status == "Ce+"),
    n_Ce_negative = sum(Ce_status == "Ce-"),
    median_UMI = median(nCount_RNA),
    median_gene = median(nFeature_RNA),
    gene_p = wilcox.test(nFeature_RNA ~ Ce_status)$p.value,
    UMI_p = wilcox.test(nCount_RNA ~ Ce_status)$p.value
  )

stats <- stats %>%
  mutate(
    gene_p_adj = p.adjust(gene_p, method = "BH"),
    UMI_p_adj = p.adjust(UMI_p, method = "BH")
  )
stats

plot_data <- combined_Glut@meta.data



ggplot(
  plot_data,
  aes(
    x = seurat_clusters,
    y = Cluster19_Score11
  )
) +
  geom_violin(
    aes(fill = seurat_clusters),
    scale = "width",
    trim = TRUE
  ) +
  geom_boxplot(
    width = 0.1,
    outlier.shape = NA,
    fill = "white"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    title = "Cluster 19 marker gene signature score",
    x = "Seurat cluster",
    y = "Module score"
  )




tardbp_data <- FetchData(
  seurat_obj,
  vars = c("LINGO1", "TDP43_splicing_positive")
)

tardbp_summary <- tardbp_data %>%
  filter(!is.na(TDP43_splicing_positive)) %>%
  group_by(TDP43_splicing_positive) %>%
  summarise(
    n_cells = n(),
    mean_expression = mean(LINGO1),
    median_expression = median(LINGO1),
    percent_expressing = mean(LINGO1 > 0) * 100,
    .groups = "drop"
  )

tardbp_summary



tardbp_data <- FetchData(
  seurat_obj,
  vars = c("TARDBP", "group", "seurat_clusters")
)

tardbp_data <- tardbp_data %>%
  filter(!is.na(TDP43_splicing_positive))


ggplot(
  tardbp_data,
  aes(
    fill = group,
    y = LINGO1,
    x = group
  )
) +
  geom_violin(trim = TRUE) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3,
    fill = "black",
    color = "black"
  ) +
  labs(
    x = "seurat_clusters",
    y = "LINGO1 expression",
    title = "LINGO1 expression per cluster"
  ) +
  theme_classic()

ggplot(
  tardbp_data,
  aes(
    fill = group,
    y = TARDBP,
    x = seurat_clusters
  )
) +
  geom_violin(
    aes(group = interaction(group, seurat_clusters)),
    trim = TRUE,
    position = position_dodge(width = 0.9)
  ) +
  stat_summary(
    aes(group = interaction(group, seurat_clusters)),
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3,
    fill = "white",
    color = "black",
    position = position_dodge(width = 0.9)
  ) +
  labs(
    x = "TDP-43 splicing positive",
    y = "TARDBP expression",
    title = "TARDBP expression by TDP-43 splicing status"
  ) +
  theme_classic()

# ====================================================================
# 17. Check presence of CE across different clusters 
# ====================================================================

(cl_12$donor_id)

cluster_TDP43 <- Glut_harmony@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    n_cells = n(),
    n_positive = sum(TDP43_splicing_positive == TRUE, na.rm = TRUE),
    percentage_positive = 100 * n_positive / sum(!is.na(TDP43_splicing_positive)),
    .groups = "drop"
  ) %>%
  arrange(desc(percentage_positive))

ggplot(cluster_TDP43,
       aes(x = seurat_clusters,
           y = percentage_positive)) +
  geom_col() +
  coord_flip() +
  labs(
    x = "Seurat cluster",
    y = "TDP-43 splicing-positive cells (%)",
    title = "Percentage TDP-43 splicing-positive cells per cluster"
  ) +
  theme_classic()

cluster_TDP43 <- Glut_harmony@meta.data %>%
  filter(!is.na(sample)) %>%
  group_by(seurat_clusters, sample) %>%
  summarise(
    n_cells = n(),
    .groups = "drop"
  ) %>%
  group_by(seurat_clusters) %>%
  mutate(
    total_cells = sum(n_cells),
    percentage = 100 * n_cells / total_cells
  ) %>%
  ungroup()

ggplot(
  cluster_TDP43,
  aes(
    x = seurat_clusters,
    y = percentage,
    fill = sample
  )
) +
  geom_col(position = "stack") +
  coord_flip() +
  labs(
    x = "Seurat cluster",
    y = "Percentage of cells (%)",
    fill = "Sample category",
    title = "Sample category composition per Seurat cluster"
  ) +
  theme_classic()




# Calculate percentage of CE-positive cells per cluster
CE_distribution <- Glut_harmony@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    n_positive = sum(TDP43_splicing_positive == TRUE, na.rm = TRUE),
    n_total = sum(!is.na(TDP43_splicing_positive)),
    percentage_positive = 100 * n_positive / n_total,
    .groups = "drop"
  )

# Calculate sample distribution per cluster
donor_distribution <- Glut_harmony@meta.data %>%
  dplyr::count(seurat_clusters, path_diag) %>%
  group_by(seurat_clusters) %>%
  mutate(percentage = n / sum(n) * 100) %>%
  ungroup() %>%
  left_join(CE_distribution, by = "seurat_clusters")

ggplot(donor_distribution,
       aes(x = reorder(seurat_clusters, percentage_positive),
           y = percentage,
           fill = path_diag)) +
  geom_col() +
  labs(
    title = "cluster distribution across subclasses",
    x = "subclass",
    y = "Cells (%)",
    fill = "FANS sort"
  ) +
  theme_classic() +
  coord_flip() +
  scale_fill_random()+
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

table()