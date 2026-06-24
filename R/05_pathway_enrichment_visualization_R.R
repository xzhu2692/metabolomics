# ============================================================
# Pathway enrichment visualization in R
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
})

source("R/utils_metabolomics_R.R")

# ---------------------------
# User parameters
# ---------------------------

enrichment_csv <- "results/09_pathway_enrichment.csv"
output_dir <- "results/R_pathway_enrichment"

create_dir(output_dir)

if (!file.exists(enrichment_csv)) {
  stop("Pathway enrichment file not found.")
}

enrich <- read.csv(enrichment_csv)

if (nrow(enrich) > 0) {
  top <- enrich %>%
    arrange(fdr) %>%
    head(20) %>%
    mutate(pathway = factor(pathway, levels = rev(pathway)))

  p <- ggplot(top, aes(x = pathway, y = -log10(fdr + 1e-300), size = overlap_count)) +
    geom_point() +
    coord_flip() +
    theme_classic() +
    labs(
      title = "Metabolomics pathway enrichment",
      x = "Pathway",
      y = "-log10 FDR",
      size = "Overlap"
    )

  save_plot(p, file.path(output_dir, "pathway_enrichment_dotplot.png"), width = 8, height = 7)
}

message("Pathway enrichment visualization finished.")
