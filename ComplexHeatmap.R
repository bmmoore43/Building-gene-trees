# Heatmap of gene counts per species for each gene family, from the
# filtered_count_matrix.txt written by filter_fasta.py.
#
# Usage:
#   Rscript ComplexHeatmap.R <count matrix> [clade annotation file]
#
# Count matrix: tab-separated, header = species, column 1 = fasta file (gene family),
#   values = gene counts. This is the format of filtered_count_matrix.txt. You can
#   edit it first (remove rows/columns, reorder, rename) - the heatmap keeps your order.
# Clade annotation (optional): tab-separated, header = species names (same as the
#   count matrix), one row giving the clade of each species. Adds a clade bar on top.
#
# Output: <count matrix>_heatmap.pdf
#
# Needs: ComplexHeatmap (Bioconductor) and circlize. To install:
#   install.packages(c("BiocManager", "circlize"))
#   BiocManager::install("ComplexHeatmap")

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript ComplexHeatmap.R <count matrix> [clade annotation file]")
}
nc <- args[1]

counts <- read.table(nc, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                     na.strings = c("", " ", "NA"), comment.char = "")
mat <- as.matrix(counts)
mat[is.na(mat)] <- 0
rownames(mat) <- sub("\\.(fa|fasta)$", "", rownames(mat))  # gene family names

# bar plot of total genes per family
ha_barplot <- rowAnnotation(count = anno_barplot(rowSums(mat), baseline = 0,
                                                 gp = gpar(fill = "cyan")))

# optional clade bar on top
column_ha <- NULL
if (length(args) >= 2) {
  ann <- read.table(args[2], header = TRUE, sep = "\t", check.names = FALSE)
  missing <- setdiff(colnames(mat), colnames(ann))
  if (length(missing) > 0) {
    stop("Species missing from annotation file: ", paste(missing, collapse = ", "))
  }
  column_ha <- HeatmapAnnotation(clade = unlist(ann[1, colnames(mat)]))
}

hm <- Heatmap(mat, name = "gene count", column_title = "Species",
              row_title = "gene family", column_title_side = "bottom",
              col = colorRamp2(c(0, max(1, max(mat))), c("white", "darkred")),
              cluster_columns = FALSE, cluster_rows = FALSE,
              show_column_names = TRUE, column_names_gp = gpar(fontsize = 8),
              show_row_names = TRUE, row_names_gp = gpar(fontsize = 8),
              right_annotation = ha_barplot, top_annotation = column_ha,
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.0f", mat[i, j]), x, y, gp = gpar(fontsize = 6))
              })

# page grows with the number of species/families
out <- paste0(basename(nc), "_heatmap.pdf")
pdf(file = out, width = max(8.5, 3 + 0.2 * ncol(mat)), height = max(8.5, 3 + 0.2 * nrow(mat)))
draw(hm)
invisible(dev.off())
cat("Wrote", out, "\n")
