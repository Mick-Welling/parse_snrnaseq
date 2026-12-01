# ============================================================
# ParseFANS STARsolo splice-junction analysis
# Clean analysis script
# ============================================================


# 1. Packages and paths
library(Matrix)
library(data.table)
library(ggplot2)

base_dir <- "C:/Users/smikk/OneDrive - UvA/UCL/SJ_missing_82385_fixed"
whitelist_dir <- file.path("C:/Users/smikk/OneDrive - UvA/UCL/SJ_missing_82385_fixed/whitelist")
output_dir <- file.path("C:/Users/smikk/OneDrive - UvA/UCL/splice_junction_results_82k")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

junction_file <- "C:/Users/smikk/OneDrive - UvA/UCl/possible_junctions_2026-10-30.csv"
annotation_file <- file.path(base_dir, "cell_annotations.csv")

# 2. Read the possible-junction list and STARsolo files
junction_list <- fread(junction_file)

required_junction_columns <- c("junction_coords", "strand")
stopifnot(all(required_junction_columns %in% names(junction_list)))

n_libraries <- 16L
library_names <- paste0("ParseFANS", seq_len(n_libraries))

sj_data <- setNames(vector("list", n_libraries), library_names)

for (lib in library_names) {
  folder <- file.path(base_dir, "solo", lib, "Solo.out", "SJ", "raw")
  
  sj_data[[lib]] <- list(
    matrix = readMM(file.path(folder, "matrix.mtx")),
    barcodes = fread(file.path(folder, "barcodes.tsv"), header = FALSE),
    features = fread(file.path(folder, "features.tsv"), header = FALSE),
    library = lib
  )
  
  sj_data[[lib]]$features[, key := paste(V1, V2, V3, V4, sep = ":")]
}
###################
# Inspect STARsolo barcode format
sum(sapply(sj_data, function(x) nrow(x$barcodes)))

data.frame(
  library = names(sj_data),
  n_barcodes = sapply(sj_data, function(x) nrow(x$barcodes))
)
###################
# 3. Convert the candidate junction coordinates to STARsolo coordinates
# STARsolo splice-junction coordinates are represented here as
# start + 1 and end - 1 relative to junction_coords.
junction_list[, c("chromosome", "start", "end") :=
                tstrsplit(junction_coords, "[:-]", type.convert = FALSE)]

junction_list[, `:=`(
  start = as.integer(start),
  end = as.integer(end),
  strand_STAR = fifelse(
    strand == "+", 1L,
    fifelse(strand == "-", 2L, NA_integer_)
  )
)]

junction_list[, junction_key := paste(
  chromosome, start + 1L, end - 1L, strand_STAR, sep = ":"
)]

target_keys <- unique(junction_list[!is.na(strand_STAR), junction_key])

# 4. Extract target junction matrices and calculate per-cell metrics
target_matrices <- setNames(vector("list", n_libraries), library_names)
cell_junction_metrics <- vector("list", n_libraries)
junction_match_summary <- vector("list", n_libraries)

for (lib in library_names) {
  dat <- sj_data[[lib]]
  
  feature_index <- match(target_keys, dat$features$key)
  matched_positions <- which(!is.na(feature_index))
  matched_feature_rows <- feature_index[matched_positions]
  matched_keys <- target_keys[matched_positions]
  
  target_matrix <- dat$matrix[matched_feature_rows, , drop = FALSE]
  rownames(target_matrix) <- matched_keys
  colnames(target_matrix) <- dat$barcodes[[1]]
  
  target_matrices[[lib]] <- target_matrix
  
  n_junctions <- Matrix::colSums(target_matrix > 0)
  total_umis <- Matrix::colSums(target_matrix)
  
  cell_junction_metrics[[lib]] <- data.table(
    sublibrary = lib,
    barcode = dat$barcodes[[1]],
    n_TDP43_junctions = as.integer(n_junctions),
    total_TDP43_UMIs = as.integer(total_umis),
    TDP43_splicing_positive = n_junctions > 0
  )
  
  junction_match_summary[[lib]] <- data.table(
    sublibrary = lib,
    candidate_junctions = length(target_keys),
    matched_junctions = length(matched_positions),
    junctions_with_UMI = sum(Matrix::rowSums(target_matrix) > 0),
    total_cells = ncol(target_matrix),
    positive_cells = sum(n_junctions > 0)
  )
}


cell_junction_metrics <- rbindlist(cell_junction_metrics)
junction_match_summary <- rbindlist(junction_match_summary)

# 5. Read the cell whitelist and cell annotations
whitelist_files <- list.files(
  whitelist_dir,
  pattern = "cells\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

whitelist_data <- rbindlist(
  lapply(whitelist_files, fread),
  use.names = TRUE,
  fill = TRUE
)

cell_annotations <- fread(annotation_file)

required_annotation_columns <- c(
  "sublibrary", "bc_wells", "donor_id", "sample",
  "condition", "predicted.class", "predicted.cluster",
  "predicted.subclass", "qc_pass"
)
stopifnot(all(required_annotation_columns %in% names(cell_annotations)))
stopifnot(all(c("sublibrary", "cb", "barcode_original") %in%
                names(whitelist_data)))

# bc_wells in the annotation file corresponds to barcode_original
# in the whitelist file. Keep the annotation sample as the canonical sample.
annotations_for_join <- cell_annotations[, .(
  sublibrary,
  barcode_original = bc_wells,
  donor_id,
  sample_annotation = sample,
  path_diag,
  condition,
  predicted.class,
  predicted.cluster,
  predicted.subclass,
  qc_pass
)]

cell_mapping <- merge(
  whitelist_data,
  annotations_for_join,
  by = c("sublibrary", "barcode_original"),
  all.x = TRUE,
  sort = FALSE
)

# Match STARsolo cell barcodes (cb) to the cell-level junction metrics.
cell_final <- merge(
  cell_mapping[, .(
    sublibrary,
    barcode = cb,
    barcode_original,
    donor_id,
    sample = sample_annotation,
    path_diag,
    condition,
    predicted.class,
    predicted.cluster,
    predicted.subclass,
    qc_pass
  )],
  cell_junction_metrics,
  by = c("sublibrary", "barcode"),
  all.x = TRUE,
  sort = FALSE
)

cell_final <- cell_final[
  !is.na(donor_id) & donor_id != "unassigned"
]


# Remove unassigned donors from downstream biological summaries.
cell_final <- cell_final[
  !is.na(donor_id) & donor_id != "unassigned"
]

# Save the merged cell-level dataset.
fwrite(
  cell_final,
  file.path(output_dir, "TDP43_junction_combined_cells.csv")
)

# 6. Overall summaries by sample and broad cell class
junction_summary <- cell_final[, .(
  total_cells = .N,
  positive_cells = sum(TDP43_splicing_positive, na.rm = TRUE),
  percentage_positive = 100 * mean(TDP43_splicing_positive, na.rm = TRUE),
  total_junction_UMIs = sum(total_TDP43_UMIs, na.rm = TRUE),
  mean_junction_UMIs = mean(total_TDP43_UMIs, na.rm = TRUE)
), by = .(sample, predicted.class)]

setorder(junction_summary, predicted.class, sample)

fwrite(
  junction_summary,
  file.path(output_dir, "junction_summary_by_sample_and_class.csv")
)

# 7. Summaries for neuronal subclasses
neurons <- cell_final[
  predicted.class %in% c("Glutamatergic", "GABAergic") &
    sample %in% c("positive", "TDP_negative")
]

neuron_summary <- neurons[, .(
  total_cells = .N,
  positive_cells = sum(TDP43_splicing_positive, na.rm = TRUE),
  percentage_positive = 100 * mean(TDP43_splicing_positive, na.rm = TRUE),
  mean_junction_UMIs = mean(total_TDP43_UMIs, na.rm = TRUE),
  median_junctions = as.double(median(n_TDP43_junctions, na.rm = TRUE))
), by = .(predicted.class, predicted.subclass, sample)]

setorder(neuron_summary, predicted.class, predicted.subclass, sample)

fwrite(
  neuron_summary,
  file.path(output_dir, "junction_summary_by_neuronal_subclass.csv")
)

neuron_summary_filtered <- neuron_summary[total_cells > 5]

p_neuron_positive <- ggplot(
  neuron_summary_filtered,
  aes(x = predicted.subclass, y = percentage_positive, fill = sample)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ predicted.class, scales = "free_x") +
  labs(
    title = "Cryptic splicing in neuronal subclasses",
    x = "Neuronal subclass",
    y = "Junction-positive cells (%)",
    fill = "Sample"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_neuron_positive

p_neuron_umis <- ggplot(
  neuron_summary_filtered,
  aes(x = predicted.subclass, y = mean_junction_UMIs, fill = sample)
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ predicted.class, scales = "free_x") +
  labs(
    title = "Mean cryptic-splicing signal in neuronal subclasses",
    x = "Neuronal subclass",
    y = "Mean junction UMIs per cell",
    fill = "Sample"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_neuron_umis

ggsave(
  file.path(output_dir, "neuronal_subclasses_percentage_positive.png"),
  p_neuron_positive, width = 13, height = 7, dpi = 300
)
ggsave(
  file.path(output_dir, "neuronal_subclasses_mean_UMIs.png"),
  p_neuron_umis, width = 13, height = 7, dpi = 300
)

# 8. Calculate junction-level counts by sample for neuronal cells
# IMPORTANT: use rownames(mat), not target_keys. Each library contains
# only the subset of target junctions present in that library.
junction_counts <- rbindlist(lapply(library_names, function(lib) {
  mat <- target_matrices[[lib]]
  cells <- cell_final[sublibrary == lib]
  
  # Keep matrix columns and cell annotations in the same barcode order.
  cells <- cells[match(colnames(mat), barcode)]
  stopifnot(nrow(cells) == ncol(mat))
  stopifnot(identical(cells$barcode, colnames(mat)))
  
  rbindlist(lapply(c("positive", "TDP_negative"), function(s) {
    keep <- which(
      cells$sample == s &
        cells$predicted.class %in% c("Glutamatergic", "GABAergic")
    )
    
    if (length(keep) == 0L) return(NULL)
    
    mat_sub <- mat[, keep, drop = FALSE]
    
    data.table(
      junction_key = rownames(mat),
      sample = s,
      cells_detected = as.numeric(Matrix::rowSums(mat_sub > 0)),
      total_UMIs = as.numeric(Matrix::rowSums(mat_sub))
    )
  }))
}), use.names = TRUE, fill = TRUE)

junction_summary_all <- junction_counts[, .(
  cells_detected = sum(cells_detected),
  total_UMIs = sum(total_UMIs)
), by = junction_key]

setorder(junction_summary_all, -total_UMIs)

# Select the 20 most abundant junctions across positive and TDP-negative
# neuronal cells combined.
top20_keys <- head(junction_summary_all$junction_key, 20L)

# 9. Annotate junctions with gene names
possible_junctions <- copy(junction_list)

# Splits de chromosoom- en coördinaatgegevens
possible_junctions[, c("chr", "coords") :=
                     tstrsplit(junction_coords, ":", fixed = TRUE)]

possible_junctions[, c("start_original", "end_original") :=
                     tstrsplit(coords, "-", fixed = TRUE)]

# Zet alle coördinaten expliciet om naar numerieke waarden
possible_junctions[, `:=`(
  start_original = as.numeric(start_original),
  end_original = as.numeric(end_original)
)]

possible_junctions[, `:=`(
  start_corrected = start_original + 1,
  end_corrected = end_original - 1
)]

top20_coordinates <- data.table(junction_key = top20_keys)

top20_coordinates[, c("chr", "start", "end", "strand_STAR") :=
                    tstrsplit(junction_key, ":", fixed = TRUE)]

top20_coordinates[, `:=`(
  start = as.numeric(start),
  end = as.numeric(end),
  strand_STAR = as.integer(strand_STAR)
)]

gene_matches <- merge(
  top20_coordinates,
  possible_junctions,
  by = "chr",
  allow.cartesian = TRUE
)

gene_matches <- gene_matches[
  !is.na(start.x) &
    !is.na(end.x) &
    !is.na(start_corrected) &
    !is.na(end_corrected) &
    strand_STAR.x == strand_STAR.y &
    abs(start.x - start_corrected) <= 1 &
    abs(end.x - end_corrected) <= 1
]

gene_mapping <- unique(
  gene_matches[, .(
    junction_key = junction_key.x,
    gene_name
  )]
)


gene_mapping <- gene_mapping[!is.na(gene_name)]

top20_junctions <- merge(
  junction_summary_all[junction_key %in% top20_keys],
  top20_coordinates,
  by = "junction_key",
  all.x = TRUE
)

top20_junctions <- merge(
  top20_junctions,
  gene_mapping,
  by = "junction_key",
  all.x = TRUE
)

# Retain a readable label if a junction has no gene annotation.
top20_junctions[, gene_label := fifelse(
  is.na(gene_name) | gene_name == "",
  junction_key,
  gene_name
)]

setorder(top20_junctions, -total_UMIs)

fwrite(
  top20_junctions,
  file.path(output_dir, "top20_splice_junctions_annotated.csv")
)

# 10. Top-20 junction summaries by sample and neuronal class
class_summary_top20 <- rbindlist(lapply(library_names, function(lib) {
  mat <- target_matrices[[lib]]
  cells <- cell_final[sublibrary == lib]
  
  cells <- cells[match(colnames(mat), barcode)]
  stopifnot(nrow(cells) == ncol(mat))
  stopifnot(identical(cells$barcode, colnames(mat)))
  
  rbindlist(lapply(
    c("positive", "TDP_negative", "K_negative"),
    function(s) {
      rbindlist(lapply(
        c("Glutamatergic", "GABAergic"),
        function(cl) {
          keep <- which(cells$sample == s & cells$predicted.class == cl)
          
          if (length(keep) == 0L) return(NULL)
          
          mat_sub <- mat[, keep, drop = FALSE]
          
          data.table(
            junction_key = rownames(mat),
            sample = s,
            predicted.class = cl,
            total_cells = length(keep),
            cells_detected = as.numeric(Matrix::rowSums(mat_sub > 0)),
            total_UMIs = as.numeric(Matrix::rowSums(mat_sub))
          )
        }
      ))
    }
  ))
}), use.names = TRUE, fill = TRUE)

class_summary_top20 <- class_summary_top20[
  junction_key %in% top20_keys
]

class_summary_top20 <- merge(
  class_summary_top20,
  top20_junctions[, .(junction_key, gene_name, gene_label)],
  by = "junction_key",
  all.x = TRUE
)

class_summary_final <- class_summary_top20[, .(
  total_cells = sum(total_cells),
  cells_detected = sum(cells_detected),
  total_UMIs = sum(total_UMIs)
), by = .(junction_key, gene_name, gene_label, sample, predicted.class)]

class_summary_final[, `:=`(
  percentage_positive = 100 * cells_detected / total_cells,
  mean_UMIs = total_UMIs / total_cells
)]

setorder(class_summary_final, gene_label, sample, predicted.class)

fwrite(
  class_summary_final,
  file.path(output_dir, "top20_junctions_by_sample_and_class.csv")
)

# 11. Plots for the top 20 junctions
p_top20_percentage <- ggplot(
  class_summary_final,
  aes(x = reorder(gene_label, -percentage_positive),
      y = percentage_positive, fill = sample)
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  facet_wrap(~ predicted.class, scales = "free_y") +
  labs(
    title = "Top 20 splice junctions across neuronal cell classes",
    x = "Gene",
    y = "Cells with junction (%)",
    fill = "Sample"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

p_top20_mean_umis <- ggplot(
  class_summary_final,
  aes(x = reorder(gene_label, -mean_UMIs),
      y = mean_UMIs, fill = sample)
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  facet_wrap(~ predicted.class, scales = "free_y") +
  labs(
    title = "Mean splice-junction UMIs per cell",
    x = "Gene",
    y = "Mean junction UMIs per cell",
    fill = "Sample"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

p_top20_mean_umis
p_top20_percentage

ggsave(
  file.path(output_dir, "top20_junctions_percentage_positive.png"),
  p_top20_percentage, width = 16, height = 8, dpi = 300
)
ggsave(
  file.path(output_dir, "top20_junctions_mean_UMIs.png"),
  p_top20_mean_umis, width = 16, height = 8, dpi = 300
)

# 12. Save the main R objects for later use
saveRDS(
  list(
    cell_final = cell_final,
    target_matrices = target_matrices,
    junction_match_summary = junction_match_summary,
    junction_summary = junction_summary,
    neuron_summary = neuron_summary,
    junction_summary_all = junction_summary_all,
    top20_junctions = top20_junctions,
    class_summary_final = class_summary_final
  ),
  file = file.path(output_dir, "splice_junction_analysis_objects.rds")
)

message("Analysis completed. Results saved in: ", output_dir)







# Check the number of new whitelist cells
nrow(whitelist_data)

# Check the number of unique whitelist cell identifiers
uniqueN(whitelist_data, by = c("sublibrary", "barcode_original"))

# Check annotation coverage for the new cells
sum(
  cell_annotations$sublibrary %in% whitelist_data$sublibrary &
    cell_annotations$bc_wells %in% whitelist_data$barcode_original
)
annotation_check <- merge(
  whitelist_data[, .(sublibrary, barcode_original)],
  cell_annotations[, .(
    sublibrary,
    barcode_original = bc_wells
  )],
  by = c("sublibrary", "barcode_original")
)

nrow(annotation_check)
uniqueN(annotation_check, by = c("sublibrary", "barcode_original"))








seurat_object <- readRDS("combined_all_Harmony_annotated_262622.rds")

# Inspect Seurat cell names
head(colnames(seurat_object))

# Inspect metadata columns
colnames(seurat_object@meta.data)

# Inspect the new junction metrics
head(cell_junction_metrics)

# Inspect the whitelist barcode mapping
head(whitelist_data)

head(seurat_object@meta.data[, c(
  "sublibrary", "barcode", "bc_wells"
)])

head(rownames(seurat_object@meta.data))

# Check whether the Seurat identifiers are unique
anyDuplicated(rownames(seurat_object@meta.data))

# Check uniqueness of the library + well barcode combination
anyDuplicated(
  seurat_object@meta.data[, c("sublibrary", "bc_wells")]
)


old_whitelist_dir <- file.path(
  "C:/Users/smikk/OneDrive - UvA/UCL",
  "cells_whitelist_all"
)

old_whitelist_files <- list.files(
  old_whitelist_dir,
  pattern = "cells\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

old_whitelist_data <- rbindlist(
  lapply(old_whitelist_files, fread),
  use.names = TRUE,
  fill = TRUE
)

dim(old_whitelist_data)
head(old_whitelist_data)


new_junction_metadata <- merge(
  whitelist_data[, .(
    sublibrary,
    bc_wells,
    barcode = cb
  )],
  cell_junction_metrics,
  by = c("sublibrary", "barcode"),
  all = FALSE
)

# Check
nrow(new_junction_metadata)

uniqueN(
  new_junction_metadata,
  by = c("sublibrary", "bc_wells")
)


old_junction_metadata <- fread(
  file.path(
    "C:/Users/smikk/OneDrive - UvA/UCL",
    "splice_junction_results",
    "TDP43_junction_combined_cells.csv"
  )
)

dim(old_junction_metadata)
head(old_junction_metadata)


# Rebuild old junction metadata using barcode_original
old_junction_metadata_correct <- merge(
  old_junction_metadata[, .(
    sublibrary,
    barcode,
    n_TDP43_junctions,
    total_TDP43_UMIs,
    TDP43_splicing_positive
  )],
  old_whitelist_data[, .(
    sublibrary,
    barcode = cb,
    barcode_original
  )],
  by = c("sublibrary", "barcode"),
  all.x = TRUE
)

# Rebuild new junction metadata
new_junction_metadata_correct <- merge(
  cell_junction_metrics,
  whitelist_data[, .(
    sublibrary,
    barcode = cb,
    barcode_original
  )],
  by = c("sublibrary", "barcode"),
  all.x = TRUE
)

junction_metadata_all <- rbindlist(
  list(
    old_junction_metadata_correct,
    new_junction_metadata_correct
  ),
  use.names = TRUE
)

# Check
dim(junction_metadata_all)

head(junction_metadata_all$barcode_original)
head(seurat_object$bc_wells)

sum(
  seurat_object$bc_wells %in%
    junction_metadata_all$barcode_original
)

uniqueN(
  junction_metadata_all,
  by = c("sublibrary", "barcode")
)

anyDuplicated(
  junction_metadata_all[, .(sublibrary, barcode)]
)

# Match each Seurat cell to its junction metadata
match_idx <- match(
  seurat_object$bc_wells,
  junction_metadata_all$barcode_original
)

# Verify that every cell has a match
sum(!is.na(match_idx))
sum(is.na(match_idx))

# Add splice-junction metadata
seurat_object$TDP43_splicing_positive <-
  junction_metadata_all$TDP43_splicing_positive[match_idx]

seurat_object$n_TDP43_junctions <-
  junction_metadata_all$n_TDP43_junctions[match_idx]

seurat_object$total_TDP43_UMIs <-
  junction_metadata_all$total_TDP43_UMIs[match_idx]

# Create a lookup table using the Seurat cell identifiers
junction_lookup <- junction_metadata_all[, .(
  cell_id = paste0(bc_wells),
  TDP43_splicing_positive,
  n_TDP43_junctions,
  total_TDP43_UMIs
)]

# Match using sublibrary + bc_wells
seurat_meta <- seurat_object@meta.data

seurat_keys <- paste(
  seurat_meta$sublibrary,
  seurat_meta$bc_wells,
  sep = "__"
)

junction_keys <- paste(
  junction_metadata_all$sublibrary,
  junction_metadata_all$bc_wells,
  sep = "__"
)

match_idx <- match(seurat_keys, junction_keys)

# Check matching
sum(!is.na(match_idx))
sum(is.na(match_idx))


seurat_object$TDP43_splicing_positive <-
  junction_metadata_all$TDP43_splicing_positive[match_idx]

seurat_object$n_TDP43_junctions <-
  junction_metadata_all$n_TDP43_junctions[match_idx]

seurat_object$total_TDP43_UMIs <-
  junction_metadata_all$total_TDP43_UMIs[match_idx]

table(
  seurat_object$TDP43_splicing_positive,
  useNA = "always"
)

sum(is.na(seurat_object$TDP43_splicing_positive))

table(seurat_object$sublibrary)







######
# Inspect the combined junction metadata
names(junction_metadata_all)

head(junction_metadata_all[, .(
  sublibrary,
  bc_wells
)])

# Inspect Seurat identifiers
head(seurat_object@meta.data[, c(
  "sublibrary",
  "bc_wells"
)])

# Compare the constructed keys
head(seurat_keys)
head(junction_keys)

# Check whether the well barcodes overlap
length(intersect(
  seurat_object$bc_wells,
  junction_metadata_all$bc_wells
))

# Check the format of the library names
unique(seurat_object$sublibrary)
unique(junction_metadata_all$sublibrary)

# Check the number of matching well barcodes without library information
sum(seurat_object$bc_wells %in% junction_metadata_all$bc_wells)



head(old_whitelist_data[, .(
  sublibrary,
  cb,
  bc_wells,
  barcode_original
)])

head(whitelist_data[, .(
  sublibrary,
  cb,
  bc_wells,
  barcode_original
)])



table(seurat_object$TDP43_splicing_positive, seurat_object$group)
