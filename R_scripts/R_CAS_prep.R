# =====================================================
# =====================================================
# =====================================================
# Using CAS to annotate celltypes
# =====================================================
# =====================================================
# =====================================================

#
Combined <- readRDS("combined_all")
combined <- Combined

Glut_harmony <- readRDS("Glut_harmony")
combined_Glia <- readRDS("combined_Non-Neuronal")
combined_Gaba <- readRDS("combined_GABAergic")

# 1. Normalise expression
combined_Glia<- JoinLayers(combined_Glia, assay = "RNA")
combined_Glia <- NormalizeData(combined_Glia)

# 2. Select 2.000 variable genes
combined_Glia <- FindVariableFeatures(
  combined_Glia,
  selection.method = "vst",
  nfeatures = 2000
)

# 3. Scale only variable genes
combined_Glia <- ScaleData(
  combined_Glia,
  features = VariableFeatures(combined_Glia)
)

# 4. PCA
combined_Glia <- RunPCA(
  combined_Glia,
  features = VariableFeatures(combined_Glia),
  npcs = 30
)

# Bewaar de oorspronkelijke analyse
Glia_harmony <- combined_Glia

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
  group.by = "donor_id"
)
















library(zellkonverter)
library(SingleCellExperiment)

# Export each object separately
for (nm in names(objects)) {
  
  message("Exporting: ", nm)
  
  sce <- as.SingleCellExperiment(
    objects[[nm]],
    assay = "RNA"
  )
  
  writeH5AD(
    sce,
    file = paste0(nm, "_CAS.h5ad"),
    X_name = "counts"
  )
  
  rm(sce)
  gc()
}









combined_Glut
obj <- readRDS("combined_all_Harmony_annotated_262622.rds")


Glia_CAS_annotations <- read.csv(
  "Glia_CAS_annotations.csv",
  row.names = 1,
  check.names = FALSE
)

# Load CAS annotations
Gaba_CAS_annotations <- read.csv(
  "Gaba_CAS_annotations.csv",
  row.names = 1,
  check.names = FALSE
)


# Combine Glia and GABA annotations
CAS_annotations <- rbind(
  Glia_CAS_annotations,
  Gaba_CAS_annotations
)

# Check for duplicate cell barcodes
sum(duplicated(rownames(CAS_annotations)))

# Check dimensions
dim(CAS_annotations)
dim(obj)
# Check annotation columns
colnames(CAS_annotations)
head(CAS_annotations)

# Check how many cells overlap
sum(rownames(CAS_annotations) %in% colnames(obj))

# Check whether any CAS barcodes are missing from the Seurat object
sum(!rownames(CAS_annotations) %in% colnames(obj))

# Add CAS annotations to metadata
obj <- AddMetaData(
  object = obj,
  metadata = CAS_annotations
)



rm(remaining_cells)


colnames(obj@metadata)

obj <- Glia_harmony



Reductions(obj_remaining)

# Check number of cells in each reduction
sapply(Reductions(obj_remaining), function(x) {
  nrow(Embeddings(obj_remaining, reduction = x))
})

ncol(obj_remaining)

# Create a copy for CAS
obj_remaining_CAS <- obj_remaining

# Remove all dimensionality reductions
obj_remaining_CAS@reductions <- list()

# Check
Reductions(obj_remaining_CAS)

dim(obj)

Assays(obj)

DefaultAssay(obj)

head(obj@meta.data)

colnames(obj@meta.data)

head(rownames(obj), 20)

head(grepl("^ENSG", rownames(obj)))

sum(duplicated(rownames(obj)))

Layers(obj_remaining[["RNA"]])


if (!requireNamespace("zellkonverter", quietly = TRUE)) {
  BiocManager::install("zellkonverter")
}

library(Seurat)
library(SingleCellExperiment)
library(zellkonverter)

rm(obj_remaining_CAS)
sce <- as.SingleCellExperiment(obj_remaining_CAS, assay = "RNA")

assayNames(sce)

zellkonverter::writeH5AD(
  sce,
  file = "Rest.h5ad",
  X_name = "counts"
)























# Identify cells without CAS annotation
remaining_cells <- setdiff(
  colnames(obj),
  rownames(CAS_annotations_matched)
)

# Create new object
obj_remaining <- subset(
  obj,
  cells = remaining_cells
)

# Check
dim(obj_remaining)


# Keep only cells present in Seurat object
CAS_annotations_matched <- CAS_annotations[
  rownames(CAS_annotations) %in% colnames(obj),
  ,
  drop = FALSE
]

# Add annotations
obj <- AddMetaData(
  object = obj,
  metadata = CAS_annotations_matched
)




# Use original cell barcodes from bc_wells
rownames(CAS_annotations) <- CAS_annotations$bc_wells

# Check overlap
sum(rownames(CAS_annotations) %in% colnames(obj))

# Check duplicates
sum(duplicated(rownames(CAS_annotations)))


# Dimensions
dim(CAS_annotations)
dim(obj)

# Structure of CAS annotations
head(rownames(CAS_annotations))
head(CAS_annotations)

# Seurat cell names
head(colnames(obj))

# Check overlap
sum(rownames(CAS_annotations) %in% colnames(obj))

# Check duplicates
sum(duplicated(rownames(CAS_annotations)))

# Check rownames
head(rownames(obj@meta.data))
