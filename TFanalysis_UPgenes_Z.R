######TF Analysis for UP genes (4 to 8)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
up_ZLV <- read.csv("STUDY4/tables/STUDY4_up_adjusted_p_0.05_FC_1.5.csv")
up_ZRV <- read.csv("STUDY5/tables/STUDY5_up_adjusted_p_0.05_FC_1.5.csv")
up_ZP  <- read.csv("STUDY6/tables/STUDY6_up_adjusted_p_0.05_FC_1.5.csv")
up_ZPM <- read.csv("STUDY7/tables/STUDY7_up_adjusted_p_0.05_FC_1.5.csv")
up_ZPD <- read.csv("STUDY8/tables/STUDY8_up_adjusted_p_0.05_FC_1.5.csv")
up_genes_list <- list(
  up_ZLV = up_ZLV$gene_id,
  up_ZRV = up_ZRV$gene_id,
  up_ZP  = up_ZP$gene_id,
  up_ZPM = up_ZPM$gene_id,
  up_ZPD = up_ZPD$gene_id
)
####Load tf_rap and tf_list_rap
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
list.files()
tf_rap <- readRDS("tf_rap_annotation.rds")
tf_list_rap <- readRDS("tf_list_rap_vector.rds")
####Intersection
###
TF_up_ZLV  <- intersect(up_genes_list$up_ZLV, tf_list_rap)
TF_up_ZRV  <- intersect(up_genes_list$up_ZRV, tf_list_rap)
TF_up_ZP   <- intersect(up_genes_list$up_ZP, tf_list_rap)
TF_up_ZPM  <- intersect(up_genes_list$up_ZPM, tf_list_rap)
TF_up_ZPD  <- intersect(up_genes_list$up_ZPD, tf_list_rap)
#Get all
TF_up_all_Z <- unique(c(TF_up_ZLV,
                        TF_up_ZRV,
                        TF_up_ZP,
                        TF_up_ZPM,
                        TF_up_ZPD))

length(TF_up_all_Z)
#Save TF_up tissue genes
write.csv(data.frame(Gene = TF_up_all_Z),
          "TF_up_all_Z.csv",
          row.names = FALSE)
TF_presence_matrix <- data.frame(
  Gene = TF_up_all_Z,
  ZLV = TF_up_all_Z %in% TF_up_ZLV,
  ZRV = TF_up_all_Z %in% TF_up_ZRV,
  ZP  = TF_up_all_Z %in% TF_up_ZP,
  ZPM = TF_up_all_Z %in% TF_up_ZPM,
  ZPD = TF_up_all_Z %in% TF_up_ZPD
)
write.csv(TF_presence_matrix,
          "TF_up_presence_matrix_Z.csv",
          row.names = FALSE)


getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/resultsTF1")
write.csv(data.frame(RAP_ID = TF_up_ZLV),
          "TF_up_ZLV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_ZRV),
          "TF_up_ZRV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_ZP),
          "TF_up_ZP.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_ZPM),
          "TF_up_ZPM.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_ZPD),
          "TF_up_ZPD.csv",
          row.names = FALSE)
###Create function
get_family_count <- function(tf_gene_vector, tf_annotation){
  
  tf_info <- tf_annotation[tf_annotation$RAP_ID %in% tf_gene_vector, ]
  
  fam_count <- table(tf_info$Family)
  
  fam_df <- as.data.frame(fam_count)
  colnames(fam_df) <- c("Family", "Count")
  
  return(fam_df)
}
fam_up_ZLV  <- get_family_count(TF_up_ZLV, tf_rap)
fam_up_ZRV  <- get_family_count(TF_up_ZRV, tf_rap)
fam_up_ZP   <- get_family_count(TF_up_ZP, tf_rap)
fam_up_ZPM  <- get_family_count(TF_up_ZPM, tf_rap)
fam_up_ZPD  <- get_family_count(TF_up_ZPD, tf_rap)
#Rename column names
colnames(fam_up_ZLV)[2]  <- "ZLV"
colnames(fam_up_ZRV)[2]  <- "ZRV"
colnames(fam_up_ZP)[2]   <- "ZP"
colnames(fam_up_ZPM)[2]  <- "ZPM"
colnames(fam_up_ZPD)[2]  <- "ZPD"
library(dplyr)

fam_up_all <- Reduce(function(x, y) full_join(x, y, by="Family"),
                     list(fam_up_ZLV,
                          fam_up_ZRV,
                          fam_up_ZP,
                          fam_up_ZPM,
                          fam_up_ZPD))
#Replace NA
fam_up_all[is.na(fam_up_all)] <- 0
#save
write.csv(fam_up_all,
          "TF_family_counts_up_Z.csv",
          row.names = FALSE)
#Convert to matrix
fam_up_matrix <- as.matrix(fam_up_all[, -1])
rownames(fam_up_matrix) <- fam_up_all$Family
### Set correct tissue order
desired_order <- c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")
fam_up_matrix <- fam_up_matrix[, desired_order]
# Remove rows with zero variance
fam_up_matrix_filtered <- fam_up_matrix[apply(fam_up_matrix, 1, sd) != 0, ]
#Check
sum(is.na(fam_up_matrix))
sum(is.nan(fam_up_matrix))
sum(is.infinite(fam_up_matrix))
#Row-wise scaling
scaled_matrix <- t(scale(t(fam_up_matrix)))
#Remove any NA rows
scaled_matrix <- scaled_matrix[complete.cases(scaled_matrix), ]
scaled_matrix[is.na(scaled_matrix)] <- 0
#Plot
library(pheatmap)
getwd()
pdf("TFfamily_heatmapUP_G1_scaled.pdf",
    width = 8,
    height = 12)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         fontsize_row = 6)
dev.off()
png("TF_family_heatmapUP_G1_scaled.png",
    width = 3000,
    height = 4000,
    res = 600)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         fontsize_row = 6)
dev.off()
#2nd heatmap refined
pdf("TFfamily_heatmapUP_G1II.pdf", width=8, height=12)
pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("white", "red"))(100),
         display_numbers = TRUE,
         number_color = "black",
         fontsize_number = 8,
         main = "TF Family Distribution Across Tissues\n(UP-regulated)",
         angle_col = 45)

dev.off()

#####BarPlots
total_up_TF <- colSums(fam_up_matrix)
# Create the barplot
pdf("Total_TF_barplotUP.pdf", width = 6, height = 5)

barplot(colSums(fam_up_matrix),
        col = "steelblue",
        main = "Total Upregulated TFs per Tissue",
        ylab = "Number of TF Genes")

dev.off()
png("Total_TF_barplot.png", width = 2000, height = 1500, res = 300)

barplot(colSums(fam_up_matrix),
        col = "steelblue",
        main = "Total Upregulated TFs per Tissue",
        ylab = "Number of TF Genes")

dev.off()

#####TF analysis for DOWN genes in Z(4 to 8)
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
#Get all
TF_down_all_Z <- unique(c(TF_down_ZLV,
                        TF_down_ZRV,
                        TF_down_ZP,
                        TF_down_ZPM,
                        TF_down_ZPD))
length(TF_down_all_Z)
#Save TF_up tissue genes
write.csv(data.frame(Gene = TF_down_all_Z),
          "TF_down_all_Z.csv",
          row.names = FALSE)
TF_presence_matrix <- data.frame(
  Gene = TF_down_all_Z,
  ZLV = TF_down_all_Z %in% TF_down_ZLV,
  ZRV = TF_down_all_Z %in% TF_down_ZRV,
  ZP  = TF_down_all_Z %in% TF_down_ZP,
  ZPM = TF_down_all_Z %in% TF_down_ZPM,
  ZPD = TF_down_all_Z %in% TF_down_ZPD
)
getwd()
write.csv(TF_presence_matrix,
          "TF_down_presence_matrix_Z.csv",
          row.names = FALSE)
setwd("/Users/adfaramin/Desktop/PlantGenomics/resultsTF1")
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
          "TF_down _ZPM.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_ZPD),
          "TF_down_ZPD.csv",
          row.names = FALSE)
###Create function
get_family_countII <- function(tf_gene_vector, tf_annotation){
  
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
library(dplyr)

fam_down_all <- Reduce(function(x, y) full_join(x, y, by="Family"),
                     list(fam_down_ZLV,
                          fam_down_ZRV,
                          fam_down_ZP,
                          fam_down_ZPM,
                          fam_down_ZPD))
#Replace NA
fam_down_all[is.na(fam_down_all)] <- 0
#save
write.csv(fam_down_all,
          "TF_family_counts_down_Z.csv",
          row.names = FALSE)
#Convert to matrix
fam_down_matrix <- as.matrix(fam_down_all[, -1])
rownames(fam_down_matrix) <- fam_down_all$Family
### Set correct tissue order
desired_order <- c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")
fam_down_matrix <- fam_down_matrix[, desired_order]
# Remove rows with zero variance
fam_down_matrix_filtered <- fam_down_matrix[apply(fam_down_matrix, 1, sd) != 0, ]
#Check
sum(is.na(fam_down_matrix))
sum(is.nan(fam_down_matrix))
sum(is.infinite(fam_down_matrix))
#Row-wise scaling
scaled_matrix <- t(scale(t(fam_down_matrix)))
#Remove any NA rows
scaled_matrix <- scaled_matrix[complete.cases(scaled_matrix), ]
scaled_matrix[is.na(scaled_matrix)] <- 0
#Plot
library(pheatmap)
getwd()
pdf("TFfamily_heatmapDOWN_G1_scaled.pdf",
    width = 8,
    height = 12)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         fontsize_row = 6)
dev.off()
png("TF_family_heatmapDOWN_G1_scaled.png",
    width = 3000,
    height = 4000,
    res = 600)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         fontsize_row = 6)
dev.off()
#####BarPlots
total_down_TF <- colSums(fam_down_matrix)
# Create the barplot
pdf("Total_TF_barplotDOWN.pdf", width = 6, height = 5)

barplot(colSums(fam_down_matrix),
        col = "steelblue",
        main = "Total Downregulated TFs per Tissue in Z",
        ylab = "Number of TF Genes")

dev.off()
png("Total_TF_barplotDOWN.png", width = 2000, height = 1500, res = 300)

barplot(colSums(fam_down_matrix),
        col = "steelblue",
        main = "Total Downregulated TFs per Tissue in Z",
        ylab = "Number of TF Genes")

dev.off()