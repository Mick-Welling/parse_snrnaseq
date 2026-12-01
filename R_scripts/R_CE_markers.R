CE_markers <- readRDS("CE_markers_per_cluster")
CE_markers_Ctrl <- readRDS("CE_markers_per_cluster_vs_Ctrl")
CE_markers_TDP <- readRDS("CE_markers_per_cluster_vs_TDP_negative")
markers_FTDneg_vs_Ctrl <- readRDS("markers_TDPneg_vs_Ctrl")



markers_list <- markers_FTDneg_vs_Ctrl

markers_list <- list(
  "13" = markers_13,
  "14" = markers_14,
  "1"  = markers_1,
  "3"  = markers_3,
  "0"  = markers_0
)

cl5_CE_markers <- bind_rows(
  lapply(names(markers_list), function(cl) {
    markers_list[[cl]] %>%
      rownames_to_column("gene") %>%
      mutate(cluster = cl)
  })
)

head(cl5_CE_markers)

all_CE_markers <- bind_rows(
  lapply(names(markers_list), function(cl) {
    
    df <- markers_list[[cl]]
    
    # Skip missing or invalid results
    if (is.null(df) || !is.data.frame(df)) {
      message("Skipping cluster ", cl, ": not a dataframe")
      return(NULL)
    }
    
    df %>%
      rownames_to_column("gene") %>%
      mutate(cluster = cl)
  })
)

head(all_CE_markers)
all_CE_markers <- all_CE_markers %>%
  filter(abs(avg_log2FC) > 2 &
         pct.1 + pct.2  > 0.1)
  
  
  
shared_CE_genes <- all_CE_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(gene) %>%
  summarise(
    n_clusters = n_distinct(cluster),
    clusters = paste(sort(unique(cluster)), collapse = ", "),
    mean_log2FC = mean(avg_log2FC),
    .groups = "drop"
  ) %>%
  filter(n_clusters >= 2) %>%
  arrange(desc(n_clusters))

shared_CE_genes

consistent_CE_genes <- all_CE_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(gene) %>%
  summarise(
    n_clusters = n_distinct(cluster),
    clusters = paste(sort(unique(cluster)), collapse = ", "),
    mean_log2FC = mean(avg_log2FC),
    same_direction = all(avg_log2FC > 0) |
      all(avg_log2FC < 0),
    .groups = "drop"
  ) %>%
  filter(n_clusters >= 2, same_direction) %>%
  arrange(desc(n_clusters))

consistent_CE_genes

top_shared_genes <- all_CE_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(gene) %>%
  summarise(
    n_clusters = n_distinct(cluster),
    mean_abs_logFC = mean(abs(avg_log2FC)),
    .groups = "drop"
  ) %>%
  filter(n_clusters >= 2) %>%
  arrange(desc(n_clusters), desc(mean_abs_logFC)) %>%
  slice_head(n = 30)

top_shared_genes

heatmap_data <- all_CE_markers %>%
  filter(gene %in% top_shared_genes$gene) %>%
  dplyr::select(gene, cluster, avg_log2FC)

ggplot(heatmap_data,
       aes(x = cluster, y = gene, fill = avg_log2FC)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  theme_minimal() +
  labs(
    title = "Shared CE-associated genes across glutamatergic clusters",
    x = "Glutamatergic cluster",
    y = "Gene",
    fill = "log2FC"
  ) +
  theme(
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank()
  )
lapply(all_CE_markers, colnames)

all_genes <- unique(shared_CE_genes$gene)

# Extract significant genes from all clusters
gene_lists <- lapply(markers_FTDneg_vs_Ctrl, function(x) {
  
  if (is.null(x) || nrow(x) == 0 || !"p_val_adj" %in% colnames(x)) {
    return(character(0))
  }
  
  sig_genes <- rownames(x)[
    !is.na(x$p_val_adj) & x$p_val_adj < 0.05
  ]
  
  intersect(sig_genes, all_genes)
})
# Name each set after its cluster
names(gene_lists) <- paste0("Cluster_", names(markers_FTDneg_vs_Ctrl))

# Remove empty gene sets
gene_lists <- gene_lists[lengths(gene_lists) > 0]

# Convert to binary membership matrix
upset_data <- UpSetR::fromList(gene_lists)

table(all_CE_markers$gene)

# Generate UpSet plot
UpSetR::upset(
  upset_data,
  order.by = "freq",
  keep.order = TRUE,
  mainbar.y.label = "Number of CE-associated genes",
  sets.x.label = "Number of significant genes",
  text.scale = 1.3,
  nintersects = NA,
  sets = names(gene_lists)
)









dim(upset_data)
names(upset_data)
str(upset_data)

colSums(upset_data[, c(
  "Cluster_0",
  "Cluster_1",
  "Cluster_3",
  "Cluster_13",
  "Cluster_14"
)])

upset_input <- upset_data %>%
  dplyr::select(Cluster_0, Cluster_1, Cluster_3, Cluster_13, Cluster_14) %>%
  mutate(across(everything(), as.integer))

# Check the number of genes per cluster
colSums(upset_input)

UpSetR::upset(
  upset_input,
  sets = c("Cluster_0", "Cluster_1", "Cluster_3", "Cluster_13", "Cluster_14"),
  nsets = 3,
  order.by = "freq",
  keep.order = TRUE,
  mainbar.y.label = "Number of CE-associated genes",
  sets.x.label = "Number of significant genes",
  text.scale = 1.3
)




shared_3_clusters <- all_CE_markers %>%
  group_by(gene) %>%
  filter(n_distinct(cluster) == 3) %>%
  ungroup() %>%
  pull(gene) %>%
  unique()

length(shared_3_clusters)



#========================================
# Hallmark pathways dgsea
#=====================================
# Select clusters 0, 1, 2 and 3
selected_clusters <- gene_lists[c("0", "1",
                                  "2", "3")]

# Count in how many selected clusters each gene occurs
gene_counts <- table(unlist(selected_clusters))

# Genes present in at least 2 clusters
shared_genes <- names(gene_counts[gene_counts >= 2])

# Keep only genes present in all_CE_markers
shared_genes <- intersect(shared_genes, all_CE_markers$gene)

hallmark <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

hallmark_genes <- hallmark %>%
    dplyr::select(gs_name, gene_symbol) %>%
    distinct()

head(hallmark_genes)
length(unique(hallmark_genes$gs_name))

hallmark_shared <- enricher(
gene = all_genes,
  TERM2GENE = hallmark_genes,
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  minGSSize = 5
)

hallmark_results <- as.data.frame(hallmark_shared)

hallmark_results %>%
  arrange(pvalue) %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    BgRatio,
    pvalue,
    p.adjust,
    Count,
    geneID
  )

dotplot(
  hallmark_shared,
  showCategory = 10,
  x = "GeneRatio",
  color = "pvalue",
  font.size = 10
) +
  ggtitle("Hallmark enrichment of shared CE-associated genes") +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 9)
  )





# Extract significant genes per cluster
gene_lists <- lapply(CE_markers, function(x) {
  rownames(subset(x, p_val_adj < 0.05))
})

# Calculate cluster-specificity
specificity <- lapply(names(gene_lists), function(cl) {
  
  other_genes <- unique(unlist(gene_lists[names(gene_lists) != cl]))
  
  unique_genes <- setdiff(gene_lists[[cl]], other_genes)
  
  data.frame(
    cluster = cl,
    total_genes = length(gene_lists[[cl]]),
    unique_genes = length(unique_genes),
    unique_percentage =
      100 * length(unique_genes) / length(gene_lists[[cl]])
  )
})

specificity <- do.call(rbind, specificity)

specificity


ggplot(specificity, aes(
  x = reorder(cluster, unique_percentage),
  y = unique_percentage
)) +
  geom_col() +
  coord_flip() +
  labs(
    x = "Cluster",
    y = "Cluster-specific genes (%)",
    title = "Cluster specificity of CE-associated genes"
  ) +
  theme_classic()




# Calculate pairwise Jaccard similarity
clusters <- names(gene_lists)

jaccard_matrix <- matrix(
  0,
  nrow = length(clusters),
  ncol = length(clusters),
  dimnames = list(clusters, clusters)
)

for (i in seq_along(clusters)) {
  for (j in seq_along(clusters)) {
    
    A <- gene_lists[[i]]
    B <- gene_lists[[j]]
    
    jaccard_matrix[i, j] <-
      length(intersect(A, B)) / length(union(A, B))
  }
}

# Visualize similarity
library(pheatmap)

pheatmap(
  jaccard_matrix,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  display_numbers = TRUE,
  main = "Jaccard similarity of CE-associated genes"
)



# Extract log2FC values from all clusters
logFC_list <- lapply(CE_markers, function(x) {
  x$avg_log2FC[match(all_genes, rownames(x))]
})

# Combine into matrix
logFC_matrix <- do.call(cbind, logFC_list)

rownames(logFC_matrix) <- all_genes
colnames(logFC_matrix) <- names(CE_markers)

# Calculate pairwise correlations
logFC_cor <- cor(
  logFC_matrix,
  use = "pairwise.complete.obs",
  method = "spearman"
)

# Visualize
pheatmap(
  logFC_cor,
  display_numbers = TRUE,
  main = "Correlation of CE-associated gene effects"
)

# Remove genes with no finite values or zero variation
valid_genes <- apply(logFC_matrix, 1, function(x) {
  sum(is.finite(x)) >= 3 &&
    sd(x, na.rm = TRUE) > 0
})

logFC_matrix_clean <- logFC_matrix[valid_genes, ]

# Calculate Spearman correlation
logFC_cor <- cor(
  logFC_matrix_clean,
  use = "pairwise.complete.obs",
  method = "spearman"
)

# Replace any remaining invalid correlations
logFC_cor[!is.finite(logFC_cor)] <- 0

# Plot
pheatmap(
  logFC_cor,
  display_numbers = TRUE,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Correlation of CE-associated gene effects"
)



table(Glut_harmony$seurat_clusters[Glut_harmony$seurat_clusters == "14"],Glut_harmony$predicted.subclass[Glut_harmony$seurat_clusters == "14"] )
table(Glut_harmony$seurat_clusters[Glut_harmony$seurat_clusters == "14"],Glut_harmony$predicted.subclass[Glut_harmony$seurat_clusters == "14"] )
