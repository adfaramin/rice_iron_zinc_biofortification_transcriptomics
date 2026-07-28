######TF Analysis for DOWN genes (4 to 8)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
down_ZLV <- read.csv("STUDY4/tables/STUDY4_down_adjusted_p_0.05_FC_1.5.csv")
down_ZRV <- read.csv("STUDY5/tables/STUDY5_down_adjusted_p_0.05_FC_1.5.csv")
down_ZP  <- read.csv("STUDY6/tables/STUDY6_down_adjusted_p_0.05_FC_1.5.csv")
down_ZPM <- read.csv("STUDY7/tables/STUDY7_down_adjusted_p_0.05_FC_1.5.csv")
down_ZPD <- read.csv("STUDY8/tables/STUDY8_down_adjusted_p_0.05_FC_1.5.csv")
down_genes_list <- list(
  down_ZLV = down_ZLV$gene_id,
  down_ZRV = down_ZRV$gene_id,
  down_ZP  = down_ZP$gene_id,
  down_ZPM = down_ZPM$gene_id,
  down_ZPD = down_ZPD$gene_id
)
####Load tf_rap and tf_list_rap
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
list.files()
tf_rap <- readRDS("tf_rap_annotation.rds")
tf_list_rap <- readRDS("tf_list_rap_vector.rds")
####Intersection
###
TF_down_ZLV  <- intersect(down_genes_list$down_ZLV, tf_list_rap)
TF_down_ZRV  <- intersect(down_genes_list$down_ZRV, tf_list_rap)
TF_down_ZP   <- intersect(down_genes_list$down_ZP, tf_list_rap)
TF_down_ZPM  <- intersect(down_genes_list$down_ZPM, tf_list_rap)
TF_down_ZPD  <- intersect(down_genes_list$down_ZPD, tf_list_rap)
#Save TF_down tissue genes
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/results")
write.csv(data.frame(RAP_ID = TF_down_ZLV),
          "TF_down_ZLV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_ZRV),
          "TF_down_ZRV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_ZP),
          "TF_down_ZP.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_ZPM),
          "TF_down_ZPM.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_ZPD),
          "TF_down_ZPD.csv",
          row.names = FALSE)
###Create function
get_family_count <- function(tf_gene_vector, tf_annotation){
  
  tf_info <- tf_annotation[tf_annotation$RAP_ID %in% tf_gene_vector, ]
  
  fam_count <- table(tf_info$Family)
  
  fam_df <- as.data.frame(fam_count)
  colnames(fam_df) <- c("Family", "Count")
  
  return(fam_df)
}
fam_down_ZLV  <- get_family_count(TF_down_ZLV, tf_rap)
fam_down_ZRV  <- get_family_count(TF_down_ZRV, tf_rap)
fam_down_ZP   <- get_family_count(TF_down_ZP, tf_rap)
fam_down_ZPM  <- get_family_count(TF_down_ZPM, tf_rap)
fam_down_ZPD  <- get_family_count(TF_down_ZPD, tf_rap)
#Rename column names
colnames(fam_down_ZLV)[2]  <- "ZLV"
colnames(fam_down_ZRV)[2]  <- "ZRV"
colnames(fam_down_ZP)[2]   <- "ZP"
colnames(fam_down_ZPM)[2]  <- "ZPM"
colnames(fam_down_ZPD)[2]  <- "ZPD"

###
library(dplyr)

fam_down_all <- Reduce(function(x, y) full_join(x, y, by="Family"),
                     list(fam_down_ZLV,
                          fam_down_ZRV,
                          fam_down_ZP,
                          fam_down_ZPM,
                          fam_down_ZPD))

fam_down_all[is.na(fam_up_all)] <- 0
#Convert to matrix
fam_down_matrix <- as.matrix(fam_down_all[, -1])
rownames(fam_down_matrix) <- fam_down_all$Family
library(pheatmap)
# Remove rows with zero variance
fam_down_matrix_filtered <- fam_down_matrix[apply(fam_down_matrix, 1, sd) != 0, ]
sum(is.na(fam_down_matrix))
sum(is.nan(fam_down_matrix))
sum(is.infinite(fam_down_matrix))
scaled_matrix <- t(scale(t(fam_down_matrix)))
scaled_matrix <- scaled_matrix[complete.cases(scaled_matrix), ]
scaled_matrix[is.na(scaled_matrix)] <- 0
getwd()
pdf("TF_family_heatmapDOWN_scaled.pdf",
    width = 8,
    height = 12)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "TF Family Distribution Across Tissues\n(DOWN-regulated)",
         fontsize_row = 6)
dev.off()
png("TF_family_heatmapDOWN_scaled.png",
    width = 3000,
    height = 4000,
    res = 600)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "TF Family Distribution Across Tissues\n(DOWN-regulated)",
         fontsize_row = 6)
dev.off()
#####BarPlots
total_down_TF <- colSums(fam_down_matrix)
# Create the barplot

pdf("Total_DOWN_TF_barplot.pdf", width = 6, height = 5)

barplot(colSums(fam_down_matrix),
        col = "steelblue",
        main = "Total Downregulated TFs per Tissue",
        ylab = "Number of TF Genes")
dev.off()
colSums(fam_down_matrix, na.rm = TRUE)
pdf("Total_DOWN_TF_barplot.pdf", width = 6, height = 5)
barplot(colSums(fam_down_matrix, na.rm = TRUE),
        col = "steelblue",
        main = "Total Downregulated TFs per Tissue",
        ylab = "Number of TF Genes")
dev.off()

