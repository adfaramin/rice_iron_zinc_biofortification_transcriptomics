######################
###Generate UpSet Plots for Genotype 2
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
up_GLV <- read.csv("STUDY10/tables/STUDY10_up_adjusted_p_0.05_FC_1.5.csv")
up_GRV <- read.csv("STUDY12/tables/STUDY12_up_adjusted_p_0.05_FC_1.5.csv")
up_GP  <- read.csv("STUDY11/tables/STUDY11_up_adjusted_p_0.05_FC_1.5.csv")
up_GPM <- read.csv("STUDY13/tables/STUDY13_up_adjusted_p_0.05_FC_1.5.csv")
up_GPD <- read.csv("STUDY14/tables/STUDY14_up_adjusted_p_0.05_FC_1.5.csv")
#Create a list of gene vectors; each vector is genes up in that tissue
genes_list <- list(
  up_GLV = up_GLV$gene_id,
  up_GRV = up_GRV$gene_id,
  up_GP  = up_GP$gene_id,
  up_GPM = up_GPM$gene_id,
  up_GPD = up_GPD$gene_id
)
#Take all genes from tissues, removing duplicates
all_up_genes <- unique(unlist(genes_list))
#Create binary matrix
up_matrix <- sapply(genes_list, function(x) {
  as.integer(all_up_genes %in% x)
})
#Add genenames as rownames
rownames(up_matrix) <- all_up_genes
up_df <- as.data.frame(up_matrix)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
pdf("results2/upsetplot_STUDY10to14_UPIV.pdf", width=12, height=8)
library(ggplot2)
library(UpSetR)

colnames(up_matrix)
colnames(up_matrix) <- names(genes_list)
colnames(up_matrix) <- gsub("up_", "", colnames(up_matrix))
head(up_GLV$gene_id)
up_matrix["Os03g0127950", ]
up_df <- as.data.frame(up_matrix)
upset(up_df,
      # Basic settings
      sets = c("GRV", "GLV", "GP", "GPM", "GPD"), 
      order.by = "freq",
      nintersects = 30,
      
      # COLORS - proper format
      main.bar.color = "#2C3E50",
      sets.bar.color = c("#E74C3C", "#3498DB", "#F39C12", "#E91E63", "#4CAF50"),
      matrix.color = "#34495E",
      matrix.dot.alpha = 0.7,
      shade.color = "#F0F0F0",
      shade.alpha = 0.3,
      
      # Labels
      mainbar.y.label = "Intersection Size (Number of Genes)",
      sets.x.label = "Total UP DEGs per Tissue",
      
      # Sizes
      point.size = 5,
      line.size = 1.5,
      
      # Text - single value or vector
      text.scale = 1.8,
      
      # Ratio
      mb.ratio = c(0.65, 0.35),
      
      # Show empty
      empty.intersections = "on")
dev.off()
cat("Enhanced plot saved!\n")
######Get common genes list UP in all five (STUDY 10-14)
getwd()
names(genes_list)
common_all5 <- Reduce(intersect, genes_list)
length(common_all5)
head(common_all5)
write.csv(common_all5,
          "results2/common_UP_genes_all5(10-14).csv",
          row.names = FALSE)
#######Generate plot for DOWN 
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
down_GLV <- read.csv("STUDY10/tables/STUDY10_down_adjusted_p_0.05_FC_1.5.csv")
down_GRV <- read.csv("STUDY12/tables/STUDY12_down_adjusted_p_0.05_FC_1.5.csv")
down_GP  <- read.csv("STUDY11/tables/STUDY11_down_adjusted_p_0.05_FC_1.5.csv")
down_GPM <- read.csv("STUDY13/tables/STUDY13_down_adjusted_p_0.05_FC_1.5.csv")
down_GPD <- read.csv("STUDY14/tables/STUDY14_down_adjusted_p_0.05_FC_1.5.csv")
#Create a list of gene vectors; each vector is genes up in that tissue
genes_list <- list(
  down_GLV = down_GLV$gene_id,
  down_GRV = down_GRV$gene_id,
  down_GP  = down_GP$gene_id,
  down_GPM = down_GPM$gene_id,
  down_GPD = down_GPD$gene_id
)
all_down_genes <- unique(unlist(genes_list))
down_matrix <- sapply(genes_list, function(x) {
  as.integer(all_down_genes %in% x)
})
rownames(down_matrix) <- all_down_genes
down_df <- as.data.frame(up_matrix)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
library(ggplot2)
library(UpSetR)

colnames(down_matrix)
colnames(down_matrix) <- names(genes_list)
colnames(down_matrix) <- gsub("down_", "", colnames(down_matrix))
head(down_GLV$gene_id)
down_matrix["Os10g0150400", ]
down_df <- as.data.frame(down_matrix)
pdf("results2/upsetplot_downgenes(10-14)I.pdf", width=14, height=10)
####Plot
colnames(down_df) <- c("GLV", "GRV", "GP", "GPM", "GPD")
upset(down_df,
      # Basic settings
      sets = c("GRV", "GLV", "GP", "GPM", "GPD"),
      order.by = "freq",
      nintersects = 30,
      
      # COLORS - proper format
      main.bar.color = "#2C3E50",
      sets.bar.color = c("#E74C3C", "#3498DB", "#F39C12", "#E91E63", "#4CAF50"),
      matrix.color = "#34495E",
      matrix.dot.alpha = 0.7,
      shade.color = "#F0F0F0",
      shade.alpha = 0.3,
      
      # Labels
      mainbar.y.label = "Intersection Size (Number of Genes)",
      sets.x.label = "Total DOWN DEGs per Tissue",
      
      # Sizes
      point.size = 5,
      line.size = 1.5,
      
      # Text - single value or vector
      text.scale = 1.8,
      
      # Ratio
      mb.ratio = c(0.65, 0.35),
      
      # Show empty
      empty.intersections = "on")

dev.off()

cat("Enhanced plot saved!\n")
######Get common genes list DOWN in all five (STUDY 10-14)
getwd()
names(genes_list)
common_all5 <- Reduce(intersect, genes_list)
length(common_all5)
head(common_all5)
write.csv(common_all5,
          "results2/common_DOWN_genes_all5(10-14).csv",
          row.names = FALSE)