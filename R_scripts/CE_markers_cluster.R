
# Set identity
Idents(Glut_harmony) <- "seurat_clusters"

# Define clusters to analyze (excluding cluster 12)
clusters_to_analyze <- c(
  "0", "1", "2", "3", "4", "5", "6",
  "7", "8", "9","10", "11", "13", "14"
)

# Initialize result lists
markers_CE_vs_CEneg <- list()
markers_CE_vs_Control <- list()
markers_CE_vs_TDPneg <- list()

for (cl in clusters_to_analyze) {
  
  message("Analyzing cluster ", cl)
  
  # Subset cluster
  cl_obj <- subset(
    Glut_harmony,
    subset = seurat_clusters == cl
  )
  
  # Create CE group
  cl_obj$CE_group <- ifelse(
    tolower(as.character(cl_obj$TDP43_splicing_positive)) == "true",
    "CE_positive",
    "CE_negative"
  )
  
  # Create comparison groups
  cl_obj$comparison_group <- NA_character_
  
  
  cl_obj$comparison_group[
    cl_obj$group == "Control"
  ] <- "Control"
  
  cl_obj$comparison_group[
    cl_obj$group == "FTLD" &
      cl_obj$sample == "TDP_negative"
  ] <- "FTLD_TDP_negative"
  
  cl_obj$comparison_group[
    cl_obj$CE_group == "CE_positive"
  ] <- "CE_positive"
  
  # --------------------------------------------------
  # 1. CE_positive vs CE_negative
  # --------------------------------------------------
  
  Idents(cl_obj) <- "CE_group"
  
  print(table(Idents(cl_obj)))
  
  if (all(c("CE_positive", "CE_negative") %in% levels(Idents(cl_obj))) &&
      all(table(Idents(cl_obj))[c("CE_positive", "CE_negative")] >= 3)) {
    
    markers_CE_vs_CEneg[[cl]] <- FindMarkers(
      cl_obj,
      ident.1 = "CE_positive",
      ident.2 = "CE_negative",
      test.use = "wilcox",
      min.pct = 0.1,
      logfc.threshold = 0.25,
      densify = FALSE
    )
    
  } else {
    message("Skipping CE vs CE-negative in cluster ", cl)
  }
  
  # --------------------------------------------------
  # 2. CE_positive vs Control
  # --------------------------------------------------
  
  Idents(cl_obj) <- "comparison_group"
  
  print(table(Idents(cl_obj), useNA = "ifany"))
  
  if (all(c("CE_positive", "Control") %in% levels(Idents(cl_obj))) &&
      all(table(Idents(cl_obj))[c("CE_positive", "Control")] >= 3)) {
    
    markers_CE_vs_Control[[cl]] <- FindMarkers(
      cl_obj,
      ident.1 = "CE_positive",
      ident.2 = "Control",
      test.use = "wilcox",
      min.pct = 0.1,
      logfc.threshold = 0.25,
      densify = FALSE
    )
    
  } else {
    message("Skipping CE vs Control in cluster ", cl)
  }
  
  # --------------------------------------------------
  # 3. CE_positive vs FTD TDP-negative
  # --------------------------------------------------
  
  if (all(c("CE_positive", "FTLD_TDP_negative") %in% levels(Idents(cl_obj))) &&
      all(table(Idents(cl_obj))[c("CE_positive", "FTLD_TDP_negative")] >= 3)) {
    
    markers_CE_vs_TDPneg[[cl]] <- FindMarkers(
      cl_obj,
      ident.1 = "CE_positive",
      ident.2 = "FTLD_TDP_negative",
      test.use = "wilcox",
      min.pct = 0.1,
      logfc.threshold = 0.25,
      densify = FALSE
    )
    
  } else {
    message("Skipping CE vs FTLP-negative in cluster ", cl)
  }
}


# Extract significant markers
significant_CE_vs_CEneg <- lapply(
  markers_CE_vs_CEneg,
  function(x) dplyr::filter(x, p_val_adj < 0.05)
)

significant_CE_vs_Control <- lapply(
  markers_CE_vs_Control,
  function(x) dplyr::filter(x, p_val_adj < 0.05)
)

significant_CE_vs_TDPneg <- lapply(
  markers_CE_vs_TDPneg,
  function(x) dplyr::filter(x, p_val_adj < 0.05)
)

# Define clusters to analyze (excluding cluster 12)
clusters_to_analyze <- c(
  "0", "1", "2", "3", "4", "5", "6",
  "7", "8", "9", "10", "11", "13", "14"
)

# Initialize results list
markers_TDPneg_vs_Control <- list()

for (cl in clusters_to_analyze) {
  
  message("Analyzing cluster ", cl)
  
  # Subset cluster
  cl_obj <- subset(
    Glut_harmony,
    subset = seurat_clusters == cl
  )
  
  # Define comparison groups
  cl_obj$FTLD_group <- NA_character_
  
  cl_obj$FTLD_group[
    cl_obj$group == "Control"
  ] <- "Control"
  
  cl_obj$FTLD_group[
    cl_obj$group == "FTLD" &
      cl_obj$sample == "TDP_negative"
  ] <- "FTLD_TDP_negative"
  
  # Set identities
  Idents(cl_obj) <- "FTLD_group"
  
  # Check cell numbers
  counts <- table(Idents(cl_obj))
  
  print(counts)
  
  # Check whether both groups have sufficient cells
  if (!all(c("Control", "FTLD_TDP_negative") %in% names(counts)) ||
      any(counts[c("Control", "FTLD_TDP_negative")] < 3)) {
    
    message("Skipping cluster ", cl, ": insufficient cells")
    next
  }
  
  # Differential expression
  markers_TDPneg_vs_Control[[cl]] <- FindMarkers(
    cl_obj,
    ident.1 = "FTLD_TDP_negative",
    ident.2 = "Control",
    test.use = "wilcox",
    min.pct = 0.1,
    logfc.threshold = 0.25,
    densify = FALSE
  )
}

# Extract significant markers
significant_TDPneg_vs_Control <- lapply(
  markers_TDPneg_vs_Control,
  function(x) {
    dplyr::filter(x, p_val_adj < 0.05)
  }
)

saveRDS(significant_TDPneg_vs_Control, "markers_TDPneg_vs_Ctrl")

# Get clusters present in both comparisons
common_clusters <- intersect(
  names(CE_markers_Ctrl),
  names(CE_markers_TDP)
)

# Calculate overlap per cluster
overlap_per_cluster <- lapply(common_clusters, function(cl) {
  
  genes_ctrl <- rownames(CE_markers_Ctrl[[cl]])
  genes_tdp <- rownames(CE_markers_TDP[[cl]])
  
  shared <- intersect(genes_ctrl, genes_tdp)
  
  data.frame(
    cluster = cl,
    n_Control = length(genes_ctrl),
    n_TDPneg = length(genes_tdp),
    n_shared = length(shared),
    n_unique_Control = length(setdiff(genes_ctrl, genes_tdp)),
    n_unique_TDPneg = length(setdiff(genes_tdp, genes_ctrl)),
    Jaccard = length(shared) /
      length(union(genes_ctrl, genes_tdp))
  )
})

# Combine results
overlap_summary <- dplyr::bind_rows(overlap_per_cluster)

overlap_summary

overlap_long <- overlap_summary %>%
  dplyr::select(cluster, n_shared, n_unique_Control, n_unique_TDPneg) %>%
  mutate(cluster = as.character(cluster)) %>%
  pivot_longer(
    cols = -cluster,
    names_to = "category",
    values_to = "n_genes"
  ) %>%
  mutate(
    n_genes = replace_na(n_genes, 0)
  )

cluster_totals <- overlap_summary %>%
  mutate(
    cluster = as.character(cluster),
    total_genes = n_shared + n_unique_Control + n_unique_TDPneg
  )


ggplot(overlap_long, aes(
  x = cluster,
  y = n_genes,
  fill = category
)) +
  geom_col(position = "fill") +
  
  geom_text(
    data = cluster_totals,
    aes(
      x = cluster,
      y = 1.04,
      label = total_genes
    ),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  
  scale_y_continuous(
    labels = scales::percent,
    breaks = seq(0, 1, 0.25)
  ) +
  
  coord_cartesian(ylim = c(0, 1.12), clip = "off") +
  
  theme_classic() +
  labs(
    title = "Distribution of shared and unique CE-associated markers",
    x = "Cluster",
    y = "Percentage of genes",
    fill = "Gene category"
  )


shared_genes <- lapply(common_clusters, function(cl) {
  intersect(
    rownames(significant_CE_vs_Control[[cl]]),
    rownames(significant_CE_vs_TDPneg[[cl]])
  )
})


# Count how often each shared gene occurs across clusters
shared_gene_frequency <- sort(
  table(unlist(shared_genes)),
  decreasing = TRUE
)

# Convert to dataframe
shared_gene_frequency <- data.frame(
  gene = names(shared_gene_frequency),
  n_clusters = as.integer(shared_gene_frequency)
)

head(shared_gene_frequency, 30)








# Combine all significant genes across clusters
all_FTDneg_genes <- dplyr::bind_rows(
  lapply(names(markers_FTDneg_vs_Ctrl), function(cl) {
    
    x <- markers_FTDneg_vs_Ctrl[[cl]]
    
    if (is.null(x) || nrow(x) == 0 ||
        !"p_val_adj" %in% colnames(x)) {
      return(NULL)
    }
    
    x <- x[!is.na(x$p_val_adj) & x$p_val_adj < 0.05, ]
    
    x$gene <- rownames(x)
    x$cluster <- cl
    
    x
  })
)

# Select the top 10% across all clusters
n_top <- ceiling(nrow(all_FTDneg_genes) * 0.10)

top_FTDneg_genes <- all_FTDneg_genes %>%
  arrange(p_val_adj) %>%
  slice_head(n = n_top)

# Convert back to a list per cluster
FTDneg_vs_Ctrl_top <- split(
  top_FTDneg_genes,
  top_FTDneg_genes$cluster
)

# Check distribution
table(top_FTDneg_genes$cluster)







# Keep the top 10% of significant genes per cluster
markers_FTDneg_vs_Ctrl_top <- lapply(markers_FTDneg_vs_Ctrl, function(x) {
  
  if (is.null(x) || nrow(x) == 0 || !"p_val_adj" %in% colnames(x)) {
    return(x[0, , drop = FALSE])
  }
  
  # Keep significant genes
  x <- x[!is.na(x$p_val_adj) & x$p_val_adj < 0.05, ]
  
  # Sort by adjusted p-value
  x <- x[order(x$p_val_adj), ]
  
  # Select top 10%
  n_top <- ceiling(nrow(x) * 0.10)
  
  head(x, n_top)
})



# Number of selected genes per cluster
sapply(markers_FTDneg_vs_Ctrl_top, nrow)

# Total number of selected genes (including duplicates across clusters)
sum(sapply(markers_FTDneg_vs_Ctrl_top, nrow))

# Number of unique genes across all clusters
length(unique(unlist(lapply(
  markers_FTDneg_vs_Ctrl_top, rownames
))))





# Get clusters present in all three comparisons
common_clusters <- Reduce(
  intersect,
  list(
    names(CE_markers_Ctrl),
    names(CE_markers_TDP),
    names(FTDneg_vs_Ctrl_top)
  )
)

# Calculate overlap per cluster
overlap_per_cluster <- lapply(common_clusters, function(cl) {
  
  genes_ctrl <- rownames(CE_markers_Ctrl[[cl]])
  genes_tdp <- rownames(CE_markers_TDP[[cl]])
  genes_ftd <- rownames(FTDneg_vs_Ctrl_top[[cl]])
  
  # Shared in all three comparisons
  shared_all <- Reduce(intersect, list(
    genes_ctrl, genes_tdp, genes_ftd
  ))
  
  # Shared in exactly two comparisons
  shared_ctrl_tdp <- setdiff(
    intersect(genes_ctrl, genes_tdp),
    genes_ftd
  )
  
  shared_ctrl_ftd <- setdiff(
    intersect(genes_ctrl, genes_ftd),
    genes_tdp
  )
  
  shared_tdp_ftd <- setdiff(
    intersect(genes_tdp, genes_ftd),
    genes_ctrl
  )
  
  # Unique to each comparison
  unique_ctrl <- setdiff(
    genes_ctrl, union(genes_tdp, genes_ftd)
  )
  
  unique_tdp <- setdiff(
    genes_tdp, union(genes_ctrl, genes_ftd)
  )
  
  unique_ftd <- setdiff(
    genes_ftd, union(genes_ctrl, genes_tdp)
  )
  
  data.frame(
    cluster = cl,
    n_shared_all = length(shared_all),
    n_CE_Ctrl_only = length(unique_ctrl),
    n_CE_TDPneg_only = length(unique_tdp),
    n_FTD_TDPneg_Ctrl_only = length(unique_ftd),
    n_CE_Ctrl_CE_TDPneg = length(shared_ctrl_tdp),
    n_CE_Ctrl_FTD_TDPneg_Ctrl = length(shared_ctrl_ftd),
    n_CE_TDPneg_FTD_TDPneg_Ctrl = length(shared_tdp_ftd)
  )
})

# Combine results
overlap_summary <- bind_rows(overlap_per_cluster)


# Prepare data for plotting
overlap_long <- overlap_summary %>%
  pivot_longer(
    cols = -cluster,
    names_to = "category",
    values_to = "n_genes"
  ) %>%
  mutate(
    cluster = as.character(cluster),
    category = recode(
      category,
      n_shared_all = "Shared in all 3",
      n_CE_Ctrl_only = "Only CE vs Control",
      n_CE_TDPneg_only = "Only CE vs TDP-negative",
      n_FTD_TDPneg_Ctrl_only = "Only FTLD TDP-negative vs Control",
      n_CE_Ctrl_CE_TDPneg = "CE vs Control + CE vs TDP-negative",
      n_CE_Ctrl_FTD_TDPneg_Ctrl = "CE vs Control + FTLD TDP-negative vs Control",
      n_CE_TDPneg_FTD_TDPneg_Ctrl = "CE vs TDP-negative + FTLD TDP-negative vs Control"
    )
  )


# Calculate total number of genes per cluster
cluster_totals <- overlap_summary %>%
  mutate(
    cluster = as.character(cluster),
    total_genes = rowSums(
      across(-cluster)
    )
  )

cluster_totals
# Plot
ggplot(overlap_long, aes(
  x = cluster,
  y = n_genes,
  fill = category
)) +
  geom_col(position = "fill") +
  
  geom_text(
    data = cluster_totals,
    aes(
      x = cluster,
      y = 1.04,
      label = total_genes
    ),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  
  scale_y_continuous(
    labels = scales::percent,
    breaks = seq(0, 1, 0.25)
  ) +
  
  coord_cartesian(
    ylim = c(0, 1.12),
    clip = "off"
  ) +
  
  theme_classic() +
  
  labs(
    title = "Overlap of significant genes across three comparisons",
    x = "Cluster",
    y = "Percentage of genes",
    fill = "Gene category"
  )

