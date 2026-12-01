results_all <- readRDS("DESeq2_Pseudobulk_L2-3IT_L6IT_L5IT_depthmatched/All_DESeq2_results.rds")

results_L23_CE_pos_vs_neg <-results_all$`L2/3 IT_FTLD_TDP_neg_CE_pos_vs_CE_neg`
external_data <- fread("C:/Users/smikk/OneDrive - UvA/UCL/Seurat objects/DESeq2_Pseudobulk_L2-3IT_L6IT_depthmatched/4_CEpos_vs_CEneg_matched.csv")

head(external_data)
colnames(external_data)

sig_genes_1 <- results_L23_CE_pos_vs_neg %>%
  filter(pvalue < 0.05) %>%
  pull(gene) %>%
  unique()

sig_genes_2 <- external_data %>%
  filter(FDR < 0.05) %>%
  pull(gene) %>%
  unique()

overlap_genes <- intersect(sig_genes_1, sig_genes_2)

length(sig_genes_1)
length(sig_genes_2)
length(overlap_genes)

overlap_genes


sig_up_1 <- results_L23_CE_pos_vs_neg %>%
  filter(pvalue < 0.05, log2FoldChange > 0) %>%
  pull(gene)

sig_down_1 <- results_L23_CE_pos_vs_neg %>%
  filter(pvalue < 0.05, log2FoldChange < 0) %>%
  pull(gene)

sig_up_2 <- external_data %>%
  filter(FDR < 0.05, logFC > 0) %>%
  pull(gene)

sig_down_2 <- external_data %>%
  filter(FDR < 0.05, logFC < 0) %>%
  pull(gene)


# Upregulated in both datasets
intersect(sig_up_1, sig_up_2)

# Downregulated in both datasets
intersect(sig_down_1, sig_down_2)

# Opposite direction
intersect(sig_up_1, sig_down_2)
intersect(sig_down_1, sig_up_2)

comparison_table <- results_L23_CE_pos_vs_neg %>%
  dplyr::select(gene, log2FoldChange, pvalue) %>%
  rename(
    logFC_dataset1 = log2FoldChange,
    FDR_dataset1 = pvalue
  ) %>%
  inner_join(
    external_data %>%
      dplyr::select(gene, logFC, FDR) %>%
      rename(
        logFC_dataset2 = logFC,
        FDR_dataset2 = FDR
      ),
    by = "gene"
  ) %>%
  mutate(
    direction_dataset1 = ifelse(logFC_dataset1 > 0, "Up", "Down"),
    direction_dataset2 = ifelse(logFC_dataset2 > 0, "Up", "Down"),
    same_direction = direction_dataset1 == direction_dataset2
  ) %>%
  arrange(desc(abs(logFC_dataset1)))




ggplot(comparison_table, aes(x = logFC_dataset1, y = logFC_dataset2)) +
  geom_point(alpha = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_smooth(method = "lm", se = TRUE) +
  theme_classic() +
  labs(
    title = "CE+ vs CE−: logFC concordance between datasets",
    x = "Log fold change – Dataset 1",
    y = "Log fold change – Dataset 2"
  )


cor(
  comparison_table$logFC_dataset1,
  comparison_table$logFC_dataset2,
  method = "spearman",
  use = "complete.obs"
)


comparison_table <- comparison_table %>%
  mutate(
    same_direction = sign(logFC_dataset1) == sign(logFC_dataset2)
  )

mean(comparison_table$same_direction, na.rm = TRUE) * 100

comparison_table %>%
  filter(abs(logFC_dataset1) > 0.25) %>%
  summarise(
    percentage_same_direction =
      mean(sign(logFC_dataset1) == sign(logFC_dataset2)) * 100
  )


# Download Hallmark gene sets from MSigDB
hallmark <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

hallmark_list <- split(
  hallmark$gene_symbol,
  hallmark$gs_name
)


# Run Hallmark GSEA for all comparisons in results_all

gsea_all <- lapply(names(results_all), function(comparison_name) {
  
  df <- results_all[[comparison_name]]
  
  # Create ranked gene list using DESeq2 Wald statistic
  gene_list <- df$stat
  names(gene_list) <- df$gene
  
  # Remove missing values and genes without valid names
  gene_list <- gene_list[
    !is.na(gene_list) &
      !is.na(names(gene_list)) &
      names(gene_list) != ""
  ]
  
  # Remove duplicated gene names
  gene_list <- gene_list[!duplicated(names(gene_list))]
  
  # Sort genes in descending order
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  # Run Hallmark GSEA
  fgsea_res <- fgseaMultilevel(
    pathways = hallmark_list,
    stats = gene_list,
    minSize = 15,
    maxSize = 500
  )
  
  # Add comparison information
  fgsea_res$comparison <- comparison_name
  
  return(fgsea_res)
})

# Combine all GSEA results into one dataframe
gsea_all <- bind_rows(gsea_all)

# Sort results
gsea_all <- gsea_all %>%
  arrange(comparison, padj)

# View results
head(gsea_all)






# Prepare ranked gene list
gene_list_external <- external_data$logFC

names(gene_list_external) <- external_data$gene

# Remove missing values
gene_list_external <- gene_list_external[
  !is.na(gene_list_external) &
    !is.na(names(gene_list_external)) &
    names(gene_list_external) != ""
]

# Remove duplicate gene names
gene_list_external <- gene_list_external[
  !duplicated(names(gene_list_external))
]

# Sort from highest to lowest logFC
gene_list_external <- sort(
  gene_list_external,
  decreasing = TRUE
)

head(gene_list_external)
tail(gene_list_external)


gsea_external <- fgseaMultilevel(
  pathways = hallmark_list,
  stats = gene_list_external,
  minSize = 15,
  maxSize = 500
)

# Sort by adjusted p-value
gsea_external <- gsea_external %>%
  arrange(padj)

# Add comparison name
gsea_external$comparison <- "L2/3 IT_CE_pos_vs_CE_neg_External"

# View results
gsea_external
# Rename the external comparison
gsea_external$comparison <- "L2/3 IT_CE_pos_vs_CE_neg_External"

# Combine internal and external GSEA results
gsea_combined <- bind_rows(
  gsea_all,
  gsea_external
)

# Select pathways significant in at least one comparison
selected_pathways <- gsea_combined %>%
  filter(padj < 0.05) %>%
  pull(pathway) %>%
  unique()

# Create NES matrix
nes_matrix <- gsea_combined %>%
  filter(pathway %in% selected_pathways) %>%
  dplyr::select(pathway, comparison, NES) %>%
  pivot_wider(
    names_from = comparison,
    values_from = NES
  ) %>%
  as.data.frame()

# Set pathway names as rownames
rownames(nes_matrix) <- nes_matrix$pathway

nes_matrix <- nes_matrix %>%
  dplyr::select(-pathway) %>%
  as.matrix()

colnames(nes_matrix)
my_order <- c(
  "L2/3 IT_CE_pos_vs_CE_neg_External",
  "L2/3 IT_FTLD_TDP_neg_CE_pos_vs_CE_neg",
  "L2/3 IT_FTLD_TDP_neg_CE_pos_vs_Control",
  "L2/3 IT_FTLD_TDP_neg_vs_Control",
  "L2/3 IT_FTLD_TDP_neg_CE_neg_vs_Control",
  "L6 IT_FTLD_TDP_neg_CE_pos_vs_CE_neg",
  "L6 IT_FTLD_TDP_neg_CE_pos_vs_Control",
  "L6 IT_FTLD_TDP_neg_vs_Control",
  "L6 IT_FTLD_TDP_neg_CE_neg_vs_Control",
  "L5 IT_FTLD_TDP_neg_CE_pos_vs_CE_neg",
  "L5 IT_FTLD_TDP_neg_CE_pos_vs_Control",
  "L5 IT_FTLD_TDP_neg_vs_Control",
  "L5 IT_FTLD_TDP_neg_CE_neg_vs_Control"
)

nes_matrix <- nes_matrix[, my_order]
# Generate heatmap
pheatmap(
  nes_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  gaps_col = c(5,9),
  na_col = "grey90",
  main = "Hallmark GSEA – Normalized Enrichment Scores",
  fontsize_row = 8,
  fontsize_col = 7,
  border_color = NA
)
