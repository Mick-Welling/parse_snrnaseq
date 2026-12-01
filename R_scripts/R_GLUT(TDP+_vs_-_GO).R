
# =============================================================================
# GO ENRICHMENT ANALYSIS
# Glutamatergic neurons: FTLD TDP-positive vs TDP-negative
# GO Biological Process (BP)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

# =============================================================================
# 1. DESeq2 resultaten ophalen
# =============================================================================

res_Glut_FTLD <- results(
  dds_Glut_FTLD,
  contrast = c("sample", "positive", "TDP_negative")
)

res_Glut_FTLD_df <- as.data.frame(res_Glut_FTLD) |>
  tibble::rownames_to_column("gene") |>
  dplyr::arrange(padj)

# =============================================================================
# 2. Genen selecteren
# =============================================================================

# Exploratieve selectie:
# nominale p < 0.05 en absolute log2FC > 0.25

Glut_FTLD_sig_ish <- res_Glut_FTLD_df |>
  dplyr::filter(
    !is.na(pvalue),
    pvalue < 0.05,
    abs(log2FoldChange) > 0.25
  )

# Hoger in TDP-positive
Glut_FTLD_up <- Glut_FTLD_sig_ish |>
  dplyr::filter(log2FoldChange > 0.25)

# Hoger in TDP-negative
Glut_FTLD_down <- Glut_FTLD_sig_ish |>
  dplyr::filter(log2FoldChange < -0.25)

# FDR-significante genen
Glut_FTLD_FDR <- res_Glut_FTLD_df |>
  dplyr::filter(
    !is.na(padj),
    padj < 0.05
  )

# FDR up/down afzonderlijk
Glut_FTLD_FDR_up <- Glut_FTLD_FDR |>
  dplyr::filter(log2FoldChange > 0)

Glut_FTLD_FDR_down <- Glut_FTLD_FDR |>
  dplyr::filter(log2FoldChange < 0)

# Overzicht aantallen
cat("\n--- AANTALLEN GENEN ---\n")
cat("Exploratief totaal:", nrow(Glut_FTLD_sig_ish), "\n")
cat("Exploratief hoger in TDP-positive:", nrow(Glut_FTLD_up), "\n")
cat("Exploratief hoger in TDP-negative:", nrow(Glut_FTLD_down), "\n")
cat("FDR-significant totaal:", nrow(Glut_FTLD_FDR), "\n")
cat("FDR hoger in TDP-positive:", nrow(Glut_FTLD_FDR_up), "\n")
cat("FDR hoger in TDP-negative:", nrow(Glut_FTLD_FDR_down), "\n")

# =============================================================================
# 3. Output directory
# =============================================================================

output_dir <- "GO_Glut_FTLD_TDPpositive_vs_TDPnegative"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# =============================================================================
# 4. Helperfunctie: gene IDs omzetten naar Entrez IDs
# =============================================================================

convert_to_entrez <- function(genes) {
  
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  
  # Verwijder eventuele Ensembl-versienummers
  genes <- sub("\\.[0-9]+$", "", genes)
  
  # Herken Ensembl en gene symbols
  ensembl_genes <- genes[grepl("^ENSG[0-9]+$", genes)]
  symbol_genes <- genes[!grepl("^ENSG[0-9]+$", genes)]
  
  mapping_list <- list()
  
  # Ensembl naar Entrez
  if (length(ensembl_genes) > 0) {
    
    map_ensembl <- tryCatch(
      bitr(
        ensembl_genes,
        fromType = "ENSEMBL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db
      ),
      error = function(e) NULL
    )
    
    if (!is.null(map_ensembl) && nrow(map_ensembl) > 0) {
      mapping_list[["ensembl"]] <- map_ensembl
    }
  }
  
  # Gene symbols naar Entrez
  if (length(symbol_genes) > 0) {
    
    map_symbols <- tryCatch(
      bitr(
        symbol_genes,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db
      ),
      error = function(e) NULL
    )
    
    if (!is.null(map_symbols) && nrow(map_symbols) > 0) {
      mapping_list[["symbols"]] <- map_symbols
    }
  }
  
  if (length(mapping_list) == 0) {
    return(character(0))
  }
  
  mapping <- dplyr::bind_rows(mapping_list)
  
  unique(mapping$ENTREZID)
}

# =============================================================================
# 5. Achtergrondset (universe) maken
# =============================================================================

# Alle genen die daadwerkelijk door DESeq2 getest zijn
universe_genes <- res_Glut_FTLD_df |>
  dplyr::filter(!is.na(pvalue)) |>
  dplyr::pull(gene) |>
  unique()


library(AnnotationDbi)
library(org.Hs.eg.db)
library(dplyr)

convert_to_entrez <- function(genes) {
  
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  
  # Verwijder eventuele Ensembl-versienummers
  genes <- sub("\\.[0-9]+$", "", genes)
  
  # Splits Ensembl IDs en gene symbols
  ensembl_genes <- genes[grepl("^ENSG[0-9]+$", genes)]
  symbol_genes <- genes[!grepl("^ENSG[0-9]+$", genes)]
  
  mapping_list <- list()
  
  # Ensembl IDs omzetten
  if (length(ensembl_genes) > 0) {
    
    mapping_ensembl <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys = ensembl_genes,
      keytype = "ENSEMBL",
      columns = "ENTREZID"
    )
    
    mapping_list[["ensembl"]] <- mapping_ensembl
  }
  
  # Gene symbols omzetten
  if (length(symbol_genes) > 0) {
    
    mapping_symbols <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys = symbol_genes,
      keytype = "SYMBOL",
      columns = "ENTREZID"
    )
    
    mapping_list[["symbols"]] <- mapping_symbols
  }
  
  # Combineer mappings
  mapping <- dplyr::bind_rows(mapping_list)
  
  # Verwijder ontbrekende Entrez IDs
  mapping <- mapping |>
    dplyr::filter(!is.na(ENTREZID)) |>
    dplyr::distinct(ENTREZID)
  
  unique(mapping$ENTREZID)
}
universe_entrez <- convert_to_entrez(universe_genes)

cat("\nAantal genen in DESeq2 universe:",
    length(universe_genes), "\n")

cat("Aantal gemapte Entrez IDs in universe:",
    length(universe_entrez), "\n")

if (length(universe_entrez) == 0) {
  stop("Geen genen konden naar Entrez IDs worden omgezet.")
}

# =============================================================================
# 6. Helperfunctie: GO BP enrichment
# =============================================================================

run_GO_BP <- function(gene_vector, universe, analysis_name) {
  
  entrez_genes <- convert_to_entrez(gene_vector)
  
  cat("\n", analysis_name, "\n")
  cat("Aantal inputgenen:", length(gene_vector), "\n")
  cat("Aantal gemapte Entrez IDs:", length(entrez_genes), "\n")
  
  if (length(entrez_genes) < 5) {
    message("Te weinig gemapte genen voor betrouwbare GO-analyse.")
    return(NULL)
  }
  
  go_result <- tryCatch(
    enrichGO(
      gene = entrez_genes,
      universe = universe,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.20,
      readable = TRUE
    ),
    error = function(e) {
      message("GO-analyse mislukt: ", e$message)
      NULL
    }
  )
  
  if (is.null(go_result) || nrow(as.data.frame(go_result)) == 0) {
    message("Geen significante GO-termen gevonden.")
    return(NULL)
  }
  
  go_df <- as.data.frame(go_result)
  
  cat("Aantal significante GO-termen:", nrow(go_df), "\n")
  
  # Resultaten exporteren
  write.csv(
    go_df,
    file.path(output_dir, paste0(analysis_name, ".csv")),
    row.names = FALSE
  )
  
  # Dotplot
  p <- dotplot(
    go_result,
    showCategory = 20,
    font.size = 10
  ) +
    ggtitle(analysis_name) +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.y = element_text(size = 9)
    )
  
  print(p)
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0(analysis_name, "_dotplot.png")
    ),
    plot = p,
    width = 10,
    height = 8,
    dpi = 300
  )
  
  return(go_result)
}

# =============================================================================
# 7. EXPLORATIEVE GO ANALYSE
# =============================================================================

# Up: hoger in TDP-positive
GO_Glut_FTLD_Up <- run_GO_BP(
  gene_vector = Glut_FTLD_up$gene,
  universe = universe_entrez,
  analysis_name = "GO_Glut_FTLD_Exploratory_Up_TDPpositive"
)

# Down: hoger in TDP-negative
GO_Glut_FTLD_Down <- run_GO_BP(
  gene_vector = Glut_FTLD_down$gene,
  universe = universe_entrez,
  analysis_name = "GO_Glut_FTLD_Exploratory_Down_TDPnegative"
)

# =============================================================================
# 8. FDR-GEBASEERDE GO ANALYSE
# =============================================================================

# FDR up: hoger in TDP-positive
GO_Glut_FTLD_FDR_Up <- run_GO_BP(
  gene_vector = Glut_FTLD_FDR_up$gene,
  universe = universe_entrez,
  analysis_name = "GO_Glut_FTLD_FDR_Up_TDPpositive"
)

# FDR down: hoger in TDP-negative
GO_Glut_FTLD_FDR_Down <- run_GO_BP(
  gene_vector = Glut_FTLD_FDR_down$gene,
  universe = universe_entrez,
  analysis_name = "GO_Glut_FTLD_FDR_Down_TDPnegative"
)

# =============================================================================
# 9. Resultaten opslaan
# =============================================================================

write.csv(
  res_Glut_FTLD_df,
  file.path(output_dir, "DESeq2_all_results.csv"),
  row.names = FALSE
)

write.csv(
  Glut_FTLD_sig_ish,
  file.path(output_dir, "DESeq2_exploratory_genes.csv"),
  row.names = FALSE
)

write.csv(
  Glut_FTLD_FDR,
  file.path(output_dir, "DESeq2_FDR_significant_genes.csv"),
  row.names = FALSE
)

cat("\n========================================\n")
cat("GO ANALYSE VOLTOOID\n")
cat("Resultaten opgeslagen in:", output_dir, "\n")
cat("========================================\n")


library(enrichplot)
library(ggplot2)

# Map voor de dotplots
GO_plot_dir <- "GO_dotplots"

if (!dir.exists(GO_plot_dir)) {
  dir.create(GO_plot_dir)
}

# Functie om GO dotplots te maken en op te slaan
save_GO_dotplot <- function(
    GO_result,
    plot_title,
    filename,
    showCategory = 20
) {
  
  if (is.null(GO_result) || nrow(as.data.frame(GO_result)) == 0) {
    message("Geen GO-termen gevonden voor: ", plot_title)
    return(NULL)
  }
  
  p <- enrichplot::dotplot(
    GO_result,
    showCategory = showCategory,
    font.size = 10,
    title = plot_title
  ) +
    theme_bw() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      axis.text.y = element_text(size = 9)
    )
  
  ggsave(
    filename = file.path(GO_plot_dir, filename),
    plot = p,
    width = 10,
    height = 8,
    dpi = 300
  )
  
  print(p)
  
  return(p)
}
