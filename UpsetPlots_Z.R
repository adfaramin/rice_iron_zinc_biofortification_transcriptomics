######################
###Generate UpSet Plots
getwd()
up_ZLV <- read.csv("STUDY4/tables/STUDY4_up_adjusted_p_0.05_FC_1.5.csv")
up_ZRV <- read.csv("STUDY5/tables/STUDY5_up_adjusted_p_0.05_FC_1.5.csv")
up_ZP  <- read.csv("STUDY6/tables/STUDY6_up_adjusted_p_0.05_FC_1.5.csv")
up_ZPM <- read.csv("STUDY7/tables/STUDY7_up_adjusted_p_0.05_FC_1.5.csv")
up_ZPD <- read.csv("STUDY8/tables/STUDY8_up_adjusted_p_0.05_FC_1.5.csv")
genes_list <- list(
  up_ZLV = up_ZLV$gene_id,
  up_ZRV = up_ZRV$gene_id,
  up_ZP  = up_ZP$gene_id,
  up_ZPM = up_ZPM$gene_id,
  up_ZPD = up_ZPD$gene_id
)
all_up_genes <- unique(unlist(genes_list))
up_matrix <- sapply(genes_list, function(x) {
  as.integer(all_up_genes %in% x)
})
rownames(up_matrix) <- all_up_genes
up_df <- as.data.frame(up_matrix)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")

pdf("results/upset_plot_enhanced_STUDY4to8_UP.pdf", width=12, height=8)
library(ggplot2)
library(UpSetR)
colnames(up_df) <- c("ZLV", "ZRV", "ZP", "ZPM", "ZPD")

upset(up_df,
      # Basic settings
      sets = c("ZLV", "ZRV", "ZP", "ZPM", "ZPD"),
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
######Get common genes list UP in all five (STUDY 4-8)
getwd()
names(genes_list)
common_all5 <- Reduce(intersect, genes_list)
length(common_all5)
head(common_all5)
write.csv(common_all5,
          "results/common_UP_genes_all5(4to8).csv",
          row.names = FALSE)

#######Generate plot for DOWN 
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
down_ZLV <- read.csv("STUDY4/tables/STUDY4_down_adjusted_p_0.05_FC_1.5.csv")
down_ZRV <- read.csv("STUDY5/tables/STUDY5_down_adjusted_p_0.05_FC_1.5.csv")
down_ZP  <- read.csv("STUDY6/tables/STUDY6_down_adjusted_p_0.05_FC_1.5.csv")
down_ZPM <- read.csv("STUDY7/tables/STUDY7_down_adjusted_p_0.05_FC_1.5.csv")
down_ZPD <- read.csv("STUDY8/tables/STUDY8_down_adjusted_p_0.05_FC_1.5.csv")
genes_list <- list(
  down_ZLV = down_ZLV$gene_id,
  down_ZRV = down_ZRV$gene_id,
  down_ZP  = down_ZP$gene_id,
  down_ZPM = down_ZPM$gene_id,
  down_ZPD = down_ZPD$gene_id
)
all_down_genes <- unique(unlist(genes_list))
down_matrix <- sapply(genes_list, function(x) {
  as.integer(all_down_genes %in% x)
})

rownames(down_matrix) <- all_down_genes
down_df <- as.data.frame(up_matrix)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
pdf("results/upset_plot_downgenes(4to8).pdf", width=14, height=10)
####Plot
colnames(down_df) <- c("ZLV", "ZRV", "ZP", "ZPM", "ZPD")
upset(down_df,
      # Basic settings
      sets = c("ZLV", "ZRV", "ZP", "ZPM", "ZPD"),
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
######Get common genes list DOWN in all five (STUDY 4-8)
getwd()
names(genes_list)
common_all5 <- Reduce(intersect, genes_list)
length(common_all5)
head(common_all5)
write.csv(common_all5,
          "results/common_DOWN_genes_all5(4to8).csv",
          row.names = FALSE)
#####Tissue Specific (Panicle)
sapply(genes_list[c("down_ZP","down_ZPM","down_ZPD")], length)
unique_ZP  <- setdiff(genes_list$down_ZP,
                      union(genes_list$down_ZPM, genes_list$down_ZPD))

unique_ZPM <- setdiff(genes_list$down_ZPM,
                      union(genes_list$down_ZP, genes_list$down_ZPD))

unique_ZPD <- setdiff(genes_list$down_ZPD,
                      union(genes_list$down_ZP, genes_list$down_ZPM))
length(unique_ZP)
length(unique_ZPM)
length(unique_ZPD)


