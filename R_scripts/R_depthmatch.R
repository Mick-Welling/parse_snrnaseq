library(ggplot2)
library(dplyr)

seurat_obj <- readRDS("Glut_harmony")

meta <- seurat_obj@meta.data

depth_meta <- meta %>%
  filter(
    predicted.subclass == "L2/3 IT",
    group == "FTLD",
    sample == "TDP_negative",
    !is.na(TDP43_splicing_positive)
  ) %>%
  mutate(
    CE_status = ifelse(
      TDP43_splicing_positive,
      "CE+",
      "CE-"
    )
  )

# UMI distribution
p_umi <- ggplot(
  depth_meta,
  aes(x = CE_status, y = nCount_RNA)
) +
  geom_violin(trim = TRUE, fill = "grey85") +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_y_log10() +
  theme_classic() +
  labs(
    title = "UMI distribution in L2/3 IT cells",
    x = NULL,
    y = "UMI counts per cell (log10)"
  )

p_umi


# Gene detection distribution
p_genes <- ggplot(
  depth_meta,
  aes(x = CE_status, y = nFeature_RNA)
) +
  geom_violin(trim = TRUE, fill = "grey85") +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_y_log10() +
  theme_classic() +
  labs(
    title = "Gene detection in L2/3 IT cells",
    x = NULL,
    y = "Detected genes per cell (log10)"
  )

p_genes



p_umi_donor <- ggplot(
  depth_meta,
  aes(x = CE_status, y = nCount_RNA)
) +
  geom_violin(trim = TRUE, fill = "grey85") +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_y_log10() +
  facet_wrap(~ donor_id) +
  theme_classic() +
  labs(
    title = "UMI distribution by donor",
    x = NULL,
    y = "UMI counts per cell (log10)"
  )

p_umi_donor




#==============================
#Depth matching
#==============================

set.seed(123)

# Matching parameters
max_ratio <- 6
n_bins <- 10

# Subclasses included in the depth-matching analysis
target_subclasses <- c("L2/3 IT", "L6 IT",  "L5 IT")

# Extract metadata
meta <- seurat_obj@meta.data %>%
  rownames_to_column("cell")

# Define FTLD TDP-negative cells
meta_FTLD_TDPneg <- meta %>%
  dplyr::filter(
    group == "FTLD",
    sample == "TDP_negative",
    predicted.subclass %in% target_subclasses
  )

# Define CE-positive and CE-negative cells
CE_pos <- meta_FTLD_TDPneg %>%
  filter(TDP43_splicing_positive == TRUE)

CE_neg <- meta_FTLD_TDPneg %>%
  filter(TDP43_splicing_positive == FALSE)

# Define Control cells in the target subclasses
Control_cells <- meta %>%
  filter(
    group == "Control",
    predicted.subclass %in% target_subclasses
  )

# Check starting cell numbers
table(CE_pos$predicted.subclass)
table(CE_neg$predicted.subclass)
table(Control_cells$predicted.subclass)

match_depth <- function(reference, candidates,
                        max_ratio = 6,
                        n_bins = 10,
                        donor_balance = FALSE) {
  
  if (nrow(reference) == 0 || nrow(candidates) == 0) {
    return(character(0))
  }
  
  reference$log_UMI <- log10(reference$nCount_RNA)
  candidates$log_UMI <- log10(candidates$nCount_RNA)
  
  # Adapt number of bins to reference group size
  n_bins_actual <- min(n_bins, nrow(reference))
  
  # Quantile-based bin boundaries from reference cells
  quantile_breaks <- quantile(
    reference$log_UMI,
    probs = seq(0, 1, length.out = n_bins_actual + 1),
    na.rm = TRUE
  )
  
  internal_breaks <- unique(quantile_breaks[-c(1, length(quantile_breaks))])
  
  breaks <- c(-Inf, internal_breaks, Inf)
  
  # Assign bins
  reference$UMI_bin <- cut(
    reference$log_UMI,
    breaks = breaks,
    include.lowest = TRUE
  )
  
  candidates$UMI_bin <- cut(
    candidates$log_UMI,
    breaks = breaks,
    include.lowest = TRUE
  )
  
  selected_cells <- character(0)
  
  for (bin in levels(reference$UMI_bin)) {
    
    ref_bin <- reference %>%
      filter(UMI_bin == bin)
    
    candidate_bin <- candidates %>%
      filter(UMI_bin == bin)
    
    if (nrow(ref_bin) == 0 || nrow(candidate_bin) == 0) {
      next
    }
    
    # Maximum number of cells to select in this bin
    n_select <- min(
      nrow(candidate_bin),
      nrow(ref_bin) * max_ratio
    )
    
    if (donor_balance && "donor_id" %in% colnames(candidate_bin)) {
      
      # Randomize candidates within each donor
      donor_candidates <- split(
        candidate_bin$cell,
        candidate_bin$donor_id
      )
      
      donor_candidates <- lapply(
        donor_candidates,
        sample
      )
      
      # Randomized donor order for balanced sampling
      donor_order <- sample(names(donor_candidates))
      
      selected_bin <- character(0)
      
      while (length(selected_bin) < n_select) {
        
        added <- FALSE
        
        for (donor in donor_order) {
          
          remaining <- setdiff(
            donor_candidates[[donor]],
            selected_bin
          )
          
          if (length(remaining) > 0) {
            selected_bin <- c(
              selected_bin,
              remaining[1]
            )
            
            added <- TRUE
          }
          
          if (length(selected_bin) >= n_select) {
            break
          }
        }
        
        if (!added) {
          break
        }
      }
      
    } else {
      
      selected_bin <- sample(
        candidate_bin$cell,
        size = n_select,
        replace = FALSE
      )
    }
    
    selected_cells <- c(selected_cells, selected_bin)
  }
  
  unique(selected_cells)
}


# Get donor-subclass combinations represented among CE-positive cells
matching_groups <- CE_pos %>%
  distinct(donor_id, predicted.subclass)

matched_CE_neg_cells <- character(0)

for (i in seq_len(nrow(matching_groups))) {
  
  donor <- matching_groups$donor_id[i]
  subclass <- matching_groups$predicted.subclass[i]
  
  ref <- CE_pos %>%
    filter(
      donor_id == donor,
      predicted.subclass == subclass
    )
  
  candidates <- CE_neg %>%
    filter(
      donor_id == donor,
      predicted.subclass == subclass
    )
  
  matched <- match_depth(
    reference = ref,
    candidates = candidates,
    max_ratio = max_ratio,
    n_bins = n_bins,
    donor_balance = FALSE
  )
  
  matched_CE_neg_cells <- c(
    matched_CE_neg_cells,
    matched
  )
}

matched_CE_neg_cells <- unique(matched_CE_neg_cells)

length(matched_CE_neg_cells)

matched_Control_cells <- character(0)

for (subclass in target_subclasses) {
  
  ref <- CE_pos %>%
    filter(predicted.subclass == subclass)
  
  candidates <- Control_cells %>%
    filter(predicted.subclass == subclass)
  
  matched <- match_depth(
    reference = ref,
    candidates = candidates,
    max_ratio = max_ratio,
    n_bins = n_bins,
    donor_balance = TRUE
  )
  
  matched_Control_cells <- c(
    matched_Control_cells,
    matched
  )
}

matched_Control_cells <- unique(matched_Control_cells)

length(matched_Control_cells)

# All CE-negative cells eligible for matching
all_CE_neg_cells <- CE_neg$cell

# All Control cells eligible for matching
all_Control_cells <- Control_cells$cell

# Identify cells to remove
unmatched_CE_neg_cells <- setdiff(
  all_CE_neg_cells,
  matched_CE_neg_cells
)

unmatched_Control_cells <- setdiff(
  all_Control_cells,
  matched_Control_cells
)

# Combine cells to remove
cells_to_remove <- c(
  unmatched_CE_neg_cells,
  unmatched_Control_cells
)

# Build matched object from original object
seurat_obj_depthmatched <- subset(
  seurat_obj,
  cells = setdiff(
    colnames(seurat_obj),
    cells_to_remove
  )
)

# Check group counts
table(seurat_obj_depthmatched$group)


# Summary before matching
summary_before <- meta %>%
  filter(
    predicted.subclass %in% target_subclasses,
    group == "Control" |
      (group == "FTLD" & sample == "TDP_negative")
  ) %>%
  dplyr::count(predicted.subclass, group, TDP43_splicing_positive)

# Summary after matching
summary_after <- seurat_obj_depthmatched@meta.data %>%
  rownames_to_column("cell") %>%
  filter(
    predicted.subclass %in% target_subclasses,
    group == "Control" |
      (group == "FTLD" & sample == "TDP_negative")
  ) %>%
  dplyr::count(predicted.subclass, group, TDP43_splicing_positive)

summary_before
summary_after

matching_summary <- seurat_obj_depthmatched@meta.data %>%
  rownames_to_column("cell") %>%
  filter(
    group == "FTLD",
    sample == "TDP_negative",
    predicted.subclass %in% target_subclasses
  ) %>%
  dplyr::count(
    predicted.subclass,
    donor_id,
    TDP43_splicing_positive
  )

matching_summary



# Metadata before matching
meta_before <- seurat_obj@meta.data %>%
  rownames_to_column("cell") %>%
  mutate(dataset = "Before matching")

# Metadata after matching
meta_after <- seurat_obj_depthmatched_L5_IT@meta.data %>%
  rownames_to_column("cell") %>%
  mutate(dataset = "After matching")

# Combine metadata
meta_depth_comparison <- bind_rows(
  meta_before,
  meta_after
) %>%
  filter(
    predicted.subclass %in% target_subclasses,
    group == "Control" |
      (group == "FTLD" & sample == "TDP_negative")
  ) %>%
  mutate(
    condition = case_when(
      group == "Control" ~ "Control",
      TDP43_splicing_positive == TRUE ~ "FTLD CE+",
      TDP43_splicing_positive == FALSE ~ "FTLD CE-",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(condition))

# Plot UMI distributions
ggplot(
  meta_depth_comparison,
  aes(
    x = condition,
    y = nCount_RNA,
    fill = condition
  )
) +
  geom_violin(trim = TRUE, scale = "width") +
  facet_grid(dataset ~ predicted.subclass) +
  scale_y_log10() +
  theme_bw() +
  labs(
    title = "UMI depth before and after matching",
    x = NULL,
    y = "UMI counts (log10)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
  )
