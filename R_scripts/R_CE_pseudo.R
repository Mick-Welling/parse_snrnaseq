
# --------------------------------------------------
# SETTINGS
# --------------------------------------------------
table(seurat_obj$predicted.subclass)
# Seurat object
seurat_obj <- readRDS("Glut_harmony")

# Metadata columns
subclass_col <- "predicted.subclass"
donor_col    <- "donor_id"
group_col    <- "group"

# TDP-43 status column
tdp_col <- "sample"

# CE status column
ce_col <- "TDP43_splicing_positive"

# Subclasses to analyze
subclasses_to_analyze <- c("L2/3 IT", "L6 IT")

# Output directory
output_dir <- "DESeq2_Pseudobulk_L2-3IT_L6IT"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# --------------------------------------------------
# CREATE ANALYSIS GROUPS
# --------------------------------------------------

meta <- seurat_obj@meta.data

# Adjust these labels if needed to match your metadata
meta$analysis_group <- NA_character_

# Controls
meta$analysis_group[meta[[group_col]] == "Control"] <- "Control"

# FTLD, TDP-negative
meta$analysis_group[
  meta[[group_col]] == "FTLD" &
    meta[[tdp_col]] == "TDP_negative"
] <- "FTLD_TDP_neg"

# FTLD, TDP-negative, CE-positive
meta$analysis_group[
  meta[[group_col]] == "FTLD" &
    meta[[tdp_col]] == "TDP_negative" &
    meta[[ce_col]] == TRUE
] <- "FTLD_TDP_neg_CE_pos"

# FTLD, TDP-negative, CE-negative
meta$analysis_group[
  meta[[group_col]] == "FTLD" &
    meta[[tdp_col]] == "TDP_negative" &
    meta[[ce_col]] == FALSE
] <- "FTLD_TDP_neg_CE_neg"

# Add analysis_group to Seurat object
seurat_obj$analysis_group <- meta$analysis_group

# Check group sizes
table(seurat_obj$analysis_group, useNA = "ifany")

meta <- seurat_obj@meta.data

# --------------------------------------------------
# Pooled group: all TDP-negative FTLD, regardless of CE status
# --------------------------------------------------

meta$analysis_group_pooled <- NA_character_

meta$analysis_group_pooled[
  meta$group == "Control"
] <- "Control"

meta$analysis_group_pooled[
  meta$group == "FTLD" &
    meta$sample == "TDP_negative"
] <- "FTLD_TDP_neg"


# --------------------------------------------------
# CE-specific groups
# --------------------------------------------------

meta$analysis_group <- NA_character_

meta$analysis_group[
  meta$group == "Control"
] <- "Control"

meta$analysis_group[
  meta$group == "FTLD" &
    meta$sample == "TDP_negative" &
    meta$TDP43_splicing_positive == TRUE
] <- "FTLD_TDP_neg_CE_pos"

meta$analysis_group[
  meta$group == "FTLD" &
    meta$sample == "TDP_negative" &
    meta$TDP43_splicing_positive == FALSE
] <- "FTLD_TDP_neg_CE_neg"


# --------------------------------------------------
# Add metadata back to Seurat object
# --------------------------------------------------

seurat_obj$analysis_group_pooled <- meta$analysis_group_pooled
seurat_obj$analysis_group <- meta$analysis_group


# --------------------------------------------------
# PSEUDOBULK DESEQ2 FUNCTION
# --------------------------------------------------


run_pseudobulk_deseq2 <- function(
    seurat_obj,
    subclass,
    comparison_name,
    group1,
    group2,
    output_dir,
    subclass_col = "predicted_subclass",
    donor_col = "donor_id",
    group_col = "analysis_group",
    min_cells = 10
) {
  
  message("\n======================================")
  message("Subclass: ", subclass)
  message("Comparison: ", comparison_name)
  message("======================================")
  
  # ------------------------------------------
  # 1. Select cells belonging to the subclass
  #    and the two groups being compared
  # ------------------------------------------
  
  meta <- seurat_obj@meta.data
  
  cells_use <- rownames(meta)[
    meta[[subclass_col]] == subclass &
      meta[[group_col]] %in% c(group1, group2)
  ]
  
  if (length(cells_use) == 0) {
    stop("No cells found for this subclass and comparison.")
  }
  
  obj_sub <- subset(seurat_obj, cells = cells_use)
  
  meta_sub <- obj_sub@meta.data
  
  meta_sub$condition <- meta_sub[[group_col]]
  
  # ------------------------------------------
  # 2. Create unique pseudobulk IDs
  # ------------------------------------------
  
  meta_sub$pb_id <- paste(
    meta_sub[[donor_col]],
    meta_sub$condition,
    sep = "__PB__"
  )
  
  obj_sub$pb_id <- meta_sub$pb_id
  
  # ------------------------------------------
  # 3. Count cells per donor and condition
  # ------------------------------------------
  
  cell_table <- meta_sub %>%
    dplyr::count(
      .data[[donor_col]],
      condition,
      pb_id,
      name = "n_cells"
    )
  
  print(cell_table)
  
  # Save cell count table
  subclass_safe <- gsub("/", "_", subclass)
  
  comparison_dir <- file.path(
    output_dir,
    subclass_safe,
    comparison_name
  )
  
  dir.create(
    comparison_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  write.csv(
    cell_table,
    file.path(comparison_dir, "Cells_per_donor.csv"),
    row.names = FALSE
  )
  
  # ------------------------------------------
  # 4. Keep pseudobulk samples with enough cells
  # ------------------------------------------
  
  valid_pb <- cell_table %>%
    dplyr::filter(n_cells >= min_cells)
  
  valid_pb_ids <- valid_pb$pb_id
  
  cells_valid <- rownames(meta_sub)[
    meta_sub$pb_id %in% valid_pb_ids
  ]
  
  if (length(cells_valid) == 0) {
    stop("No pseudobulk samples remain after cell filtering.")
  }
  
  obj_sub <- subset(obj_sub, cells = cells_valid)
  
  # ------------------------------------------
  # 5. Aggregate raw counts by pseudobulk ID
  # ------------------------------------------
  
  pb_counts <- AggregateExpression(
    obj_sub,
    assays = "RNA",
    group.by = "pb_id",
    slot = "counts",
    return.seurat = FALSE
  )$RNA
  
  # ------------------------------------------
  # 6. Create pseudobulk metadata
  #    and account for Seurat name conversion
  # ------------------------------------------
  
  pb_meta_lookup <- meta_sub %>%
    dplyr::select(
      pb_id,
      donor = all_of(donor_col),
      condition
    ) %>%
    dplyr::distinct()
  
  # Reproduce Seurat's underscore-to-hyphen conversion
  pb_meta_lookup$pb_id_seurat <- gsub(
    "_",
    "-",
    pb_meta_lookup$pb_id
  )
  
  # Check whether conversion created duplicate names
  if (anyDuplicated(pb_meta_lookup$pb_id_seurat)) {
    stop("Duplicate pseudobulk IDs after Seurat name conversion.")
  }
  
  # Match pseudobulk metadata to the count matrix
  pb_meta <- pb_meta_lookup[
    match(colnames(pb_counts), pb_meta_lookup$pb_id_seurat),
    ,
    drop = FALSE
  ]
  
  # Check for failed matches
  if (anyNA(pb_meta$pb_id)) {
    stop("Some pseudobulk samples could not be matched to metadata.")
  }
  
  # Set rownames to actual count matrix column names
  rownames(pb_meta) <- colnames(pb_counts)
  
  # ------------------------------------------
  # 7. Check pseudobulk sample numbers
  # ------------------------------------------
  
  print(table(pb_meta$condition))
  
  # Check donor numbers
  print(table(pb_meta$donor, pb_meta$condition))
  
  # Ensure both groups are present
  if (!all(c(group1, group2) %in% pb_meta$condition)) {
    stop("One or both groups are missing after pseudobulk aggregation.")
  }
  
  if (any(table(pb_meta$condition) < 2)) {
    stop("Less than 2 donors in at least one group. DESeq2 stopped.")
  }
  
  # ------------------------------------------
  # 8. Filter low-count genes
  # ------------------------------------------
  
  keep_genes <- rowSums(pb_counts >= 10) >= 2
  
  pb_counts <- pb_counts[keep_genes, , drop = FALSE]
  
  # ------------------------------------------
  # 9. Prepare DESeq2 input
  # ------------------------------------------
  
  pb_meta$condition <- factor(
    pb_meta$condition,
    levels = c(group2, group1)
  )
  
  dds <- DESeqDataSetFromMatrix(
    countData = round(pb_counts),
    colData = pb_meta,
    design = ~ condition
  )
  
  # ------------------------------------------
  # 10. Run DESeq2
  # ------------------------------------------
  
  dds <- DESeq(dds)
  
  res <- results(
    dds,
    contrast = c("condition", group1, group2)
  )
  
  res_df <- as.data.frame(res)
  
  res_df$gene <- rownames(res_df)
  
  res_df <- res_df %>%
    dplyr::arrange(padj)
  
  # ------------------------------------------
  # 11. Save results
  # ------------------------------------------
  
  write.csv(
    res_df,
    file.path(comparison_dir, "DESeq2_results.csv"),
    row.names = FALSE
  )
  
  sig_genes <- res_df %>%
    dplyr::filter(!is.na(padj), padj < 0.05)
  
  write.csv(
    sig_genes,
    file.path(comparison_dir, "Significant_genes_padj05.csv"),
    row.names = FALSE
  )
  
  saveRDS(
    dds,
    file.path(comparison_dir, "DESeq2_object.rds")
  )
  
  message("Finished: ", comparison_name)
  
  return(res_df)
}




# --------------------------------------------------
# DEFINE COMPARISONS
# --------------------------------------------------
comparisons <- list(
  
  FTLD_TDP_neg_vs_Control = list(
    group1 = "FTLD_TDP_neg",
    group2 = "Control",
    group_col = "analysis_group_pooled"
  ),
  
  FTLD_TDP_neg_CE_pos_vs_Control = list(
    group1 = "FTLD_TDP_neg_CE_pos",
    group2 = "Control",
    group_col = "analysis_group"
  ),
  
  FTLD_TDP_neg_CE_neg_vs_Control = list(
    group1 = "FTLD_TDP_neg_CE_neg",
    group2 = "Control",
    group_col = "analysis_group"
  ),
  
  FTLD_TDP_neg_CE_pos_vs_CE_neg = list(
    group1 = "FTLD_TDP_neg_CE_pos",
    group2 = "FTLD_TDP_neg_CE_neg",
    group_col = "analysis_group"
  )
)
# --------------------------------------------------
# RUN ALL ANALYSES
# --------------------------------------------------

all_results <- list()

for (subclass in subclasses_to_analyze) {
  
  for (comparison_name in names(comparisons)) {
    
    comparison <- comparisons[[comparison_name]]
    
    result <- run_pseudobulk_deseq2(
      seurat_obj = seurat_obj,
      subclass = subclass,
      comparison_name = comparison_name,
      group1 = comparison$group1,
      group2 = comparison$group2,
      output_dir = output_dir,
      subclass_col = subclass_col,
      donor_col = donor_col,
      group_col = comparison$group_col  # <-- important fix
    )
    
    all_results[[paste(subclass, comparison_name, sep = "_")]] <- result
  }
}



# Save all results in one R object
saveRDS(
  all_results,
  file.path(output_dir, "All_DESeq2_results.rds")
)

message("All analyses completed!")


#===================================================
# Visualize results
#===================================================

# Number of genes to display
top_n_genes <- 60

# Minimum average expression for gene selection
min_baseMean <- 10


# Extract results for the pooled FTLD TDP-negative vs Control comparison
res_L23_pooled <- all_results[["L2/3 IT_FTLD_TDP_neg_vs_Control"]]
res_L6_pooled  <- all_results[["L6 IT_FTLD_TDP_neg_vs_Control"]]

# Select top genes based on absolute log2 fold change
top_genes_L23 <- res_L23_pooled %>%
  filter(
    !is.na(log2FoldChange),
    !is.na(baseMean),
    baseMean > min_baseMean
  ) %>%
  arrange(desc(abs(log2FoldChange))) %>%
  slice_head(n = top_n_genes) %>%
  pull(gene)

top_genes_L6 <- res_L6_pooled %>%
  filter(
    !is.na(log2FoldChange),
    !is.na(baseMean),
    baseMean > min_baseMean
  ) %>%
  arrange(desc(abs(log2FoldChange))) %>%
  slice_head(n = top_n_genes) %>%
  pull(gene)

comparison_order <- c(
  "FTLD_TDP_neg_CE_pos_vs_CE_neg",
  "FTLD_TDP_neg_CE_neg_vs_Control",
  "FTLD_TDP_neg_vs_Control",
  "FTLD_TDP_neg_CE_pos_vs_Control"
  
)

comparison_labels <- c(
  "Cryptic+ vs Cryptic-",
  "Cryptic- vs Healthy",
  "Disease vs Healthy",
  "Cryptic+ vs Healthy"
)

get_heatmap_data <- function(subclass, selected_genes) {
  
  results_list <- lapply(comparison_order, function(comparison_name) {
    
    result_name <- paste(subclass, comparison_name, sep = "_")
    
    res <- all_results[[result_name]]
    
    if (is.null(res)) {
      stop(paste("Missing results:", result_name))
    }
    
    res %>%
      filter(gene %in% selected_genes) %>%
      mutate(comparison = comparison_name)
  })
  
  bind_rows(results_list)
}

# Cluster genes based on their log2 fold-change patterns
cluster_genes <- function(data) {
  
  # Create a gene x comparison matrix
  logFC_matrix <- data %>%
    dplyr::select(gene, comparison, log2FoldChange) %>%
    pivot_wider(
      names_from = comparison,
      values_from = log2FoldChange
    ) %>%
    column_to_rownames("gene") %>%
    as.matrix()
  
  # Replace missing values with 0
  logFC_matrix[is.na(logFC_matrix)] <- 0
  
  # Hierarchical clustering of genes
  gene_clustering <- hclust(
    dist(logFC_matrix),
    method = "complete"
  )
  
  # Return genes in clustered order
  gene_order <- gene_clustering$labels[gene_clustering$order]
  
  return(gene_order)
}

prepare_heatmap_data <- function(data, selected_genes) {
  
  # Cluster genes based on log2FC patterns
  clustered_genes <- cluster_genes(data)
  
  data %>%
    mutate(
      significance = case_when(
        is.na(padj)  ~ "",
        padj < 0.001 ~ "***",
        padj < 0.01  ~ "**",
        padj < 0.05  ~ "*",
        TRUE         ~ ""
      )
    ) %>%
    mutate(
      comparison = factor(
        comparison,
        levels = comparison_order,
        labels = comparison_labels
      ),
      gene = factor(
        gene,
        levels = rev(clustered_genes)
      )
    )
}

plot_gene_heatmap <- function(data, subclass, max_abs_logFC = 5) {
  
  ggplot(data, aes(x = comparison, y = gene, fill = log2FoldChange)) +
    
    geom_tile(color = "grey85", linewidth = 0.3) +
    
    geom_text(
      aes(label = significance),
      size = 4,
      color = "black"
    ) +
    
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-max_abs_logFC, max_abs_logFC),
      oob = scales::squish,
      name = "log2 FC"
    ) +
    
    labs(
      title = paste("FTLD-associated gene expression changes:", subclass, "(non depth-matched)"),
      x = NULL,
      y = NULL
    ) +
    
    theme_minimal(base_size = 12) +
    
    theme(
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5,
        size = 10
      ),
      axis.text.y = element_text(
        size = 9,
        face = "italic"
      ),
      panel.grid = element_blank(),
      plot.title = element_text(
        face = "bold",
        size = 13
      ),
      legend.position = "right"
    )
}


# -------------------------
# L2/3 IT
# -------------------------

heatmap_data_L23 <- get_heatmap_data(
  subclass = "L2/3 IT",
  selected_genes = top_genes_L23
)

heatmap_data_L23 <- prepare_heatmap_data(
  heatmap_data_L23,
  top_genes_L23
)

p_L23 <- plot_gene_heatmap(
  heatmap_data_L23,
  subclass = "L2/3 IT"
)

p_L23

# Save plot
ggsave(
  filename = "Heatmap_L23IT.pdf",
  plot = p_L23,
  width = 10,
  height = 9
)


# -------------------------
# L6 IT
# -------------------------

heatmap_data_L6 <- get_heatmap_data(
  subclass = "L6 IT",
  selected_genes = top_genes_L6
)

heatmap_data_L6 <- prepare_heatmap_data(
  heatmap_data_L6,
  top_genes_L6
)

p_L6 <- plot_gene_heatmap(
  heatmap_data_L6,
  subclass = "L6 IT"
)

p_L6

# Save plot
ggsave(
  filename = "Heatmap_L6IT.pdf",
  plot = p_L6,
  width = 10,
  height = 9
)


###############
#debug
#########
subclass <- "L2/3 IT"
group1 <- "FTLD_TDP_neg"
group2 <- "Control"
group_col <- "analysis_group_pooled"

meta <- seurat_obj@meta.data

cells_use <- rownames(meta)[
  meta$predicted.subclass == subclass &
    meta[[group_col]] %in% c(group1, group2)
]

obj_sub <- subset(seurat_obj, cells = cells_use)

meta_sub <- obj_sub@meta.data
meta_sub$condition <- meta_sub[[group_col]]

meta_sub$pb_id <- paste(
  meta_sub$donor_id,
  meta_sub$condition,
  sep = "__PB__"
)

obj_sub$pb_id <- meta_sub$pb_id

# Expected pseudobulk sample names
head(unique(meta_sub$pb_id))
tail(unique(meta_sub$pb_id))

# Aggregate raw counts
pb_counts <- AggregateExpression(
  obj_sub,
  assays = "RNA",
  group.by = "pb_id",
  slot = "counts",
  return.seurat = FALSE
)$RNA

# Actual pseudobulk sample names
head(colnames(pb_counts))
tail(colnames(pb_counts))

# Compare names
setdiff(colnames(pb_counts), unique(meta_sub$pb_id))
setdiff(unique(meta_sub$pb_id), colnames(pb_counts))
