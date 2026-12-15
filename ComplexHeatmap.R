if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.11")
BiocManager::install(c("ComplexHeatmap"))

library(ComplexHeatmap)
library(circlize)
library(colorspace)
library(GetoptLong)
library("reshape2")
setwd() #choose working directory

#Read in data- takes a matrix file (column 1 = genes, header = treatment, values are numbers.. like logFC or 1,0)
nc ="phenylpropanoid_genes3.2_monocot_Mar05_filtered_count_matrix_mod_noTFs_FNSII-C5H_newCHI_CHIL_pal-ptal.txt"
##read in matrix file
fcq1 <- read.table(nc, header=T, sep='\t', na.strings=c(""," ","NA"),row.names=1)
## Read in file to annotate classes (optional)
df2 <- read.table("annotation.txt", header=T, sep='\t')

## get total counts for bar plot
df1 <- fcq1[,1,drop=FALSE]
## subset to get only counts
fcq2<- fcq1[,2:35]

## Make matrix and add back in rownames
mat <- as.matrix(sapply(fcq2, as.numeric, rownames=TRUE))  
y <- rownames(fcq2)
y
rownames(mat) <- y
# check matrix vs table- should be the same
print(fcq2[1,1])
print(mat[1,1])

# Make annotations for heatmap
# if species clade is available
column_ha = HeatmapAnnotation(clade = unlist(df2[1,]))
# bar plot with count totals
ha_barplot= rowAnnotation(count = anno_barplot(as.numeric(df1[,1]), baseline = 0, gp = gpar(fill = "cyan"))) #right_annotation

# Draw heatmap with gene counts
hm<- Heatmap(mat, name= "gene count", column_title = "Species", 
             row_title = "enzyme family", column_title_side = "bottom", col = colorRamp2(c(0,30), c("white","darkred")),
             cluster_columns = F, cluster_rows= F, show_row_dend = F, column_names_gp = gpar(fontsize = 8), show_column_names = T, 
             show_row_names = T, row_names_gp = gpar(fontsize = 8), right_annotation = ha_barplot, #top_annotation = #column_ha, 
             cell_fun = function(j, i, x, y, width, height, fill) {
               grid.text(sprintf("%.0f", mat[i, j]), x, y, gp = gpar(fontsize = 6))})
hm

# Make a pdf
nb=paste(c(basename(nc),"_heatmap.pdf"),collapse='')
pdf(file = nb, width= 8.5 , height= 8.5)
hm
dev.off()