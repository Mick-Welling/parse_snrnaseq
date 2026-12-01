Glia_harmony <- readRDS("Glia_harmony")
saveRDS(Glia_harmony, "Glia_harmony")
# Load CAS annotations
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


# Check barcode overlap
sum(colnames(Glia_harmony) %in% rownames(Glia_CAS_annotations))

# Add CAS annotations to Seurat metadata
Glia_harmony <- AddMetaData(
  object = obj,
  metadata = Glia_CAS_annotations
)


table(Glia_harmony$predicted.subclass, Glia_harmony$cas_cell_type_label_1)

DimPlot(
  Glia_harmony_filtered,
  group.by = "donor_id",
  split.by = "sample"
)+
  scale_color_random()

FeaturePlot(
  Glia_harmony_filtered,
  features = "HNRNPK",
  split.by = "sample",
  min.cutoff = 0,
  max.cutoff = "q80"
)

Glia_subclasses <- c(
  "Pvalb",
  "Vip",
  "Lamp5",
  "Sst",
  "Sncg",
  "Sst Chodl"
)

Glia_harmony_clean <- subset(
  Glia_harmony,
  subset = predicted.subclass %in% Glia_subclasses
)

donor_distribution <- Glia_harmony@meta.data %>%
  dplyr::count(sample, path_diag) %>%
  group_by(sample) %>%
  mutate(percentage = n / sum(n) * 100)

ggplot(donor_distribution,
       aes(x = sample,
           y = percentage,
           fill = path_diag)) +
  geom_col() +
  labs(
    title = "diagnosis distribution across samples",
    x = "sample",
    y = "Cells (%)",
    fill = "diagnosis"
  ) +
  theme_classic() +
  scale_fill_random()+
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Identify cell types with at least 20 cells
keep_celltypes <- names(
  which(table(Glia_harmony$cas_cell_type_label_1) >= 20)
)

# Subset Seurat object
Glia_harmony_filtered <- subset(
  Glia_harmony,
  subset = cas_cell_type_label_1 %in% keep_celltypes
)
table(Glia_harmony_filtered$cas_cell_type_label_1)
table(Glia_harmony$predicted.subclass[Glia_harmony_clean$cas_cell_type_label_1 == "cerebellar granule cell"])
