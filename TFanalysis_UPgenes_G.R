##############
#TF analysis for genotype G
###For UP genes (study 11-14)
###Dated 05 03 2026
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
list.files()
#Load files 
up_GLV <- read.csv("STUDY10/tables/STUDY10_up_adjusted_p_0.05_FC_1.5.csv")
up_GRV <- read.csv("STUDY12/tables/STUDY12_up_adjusted_p_0.05_FC_1.5.csv")
up_GP  <- read.csv("STUDY11/tables/STUDY11_up_adjusted_p_0.05_FC_1.5.csv")
up_GPM <- read.csv("STUDY13/tables/STUDY13_up_adjusted_p_0.05_FC_1.5.csv")
up_GPD <- read.csv("STUDY14/tables/STUDY14_up_adjusted_p_0.05_FC_1.5.csv")
#Create a list of gene vectors; each vector is genes up in that tissue
up_genes_list <- list(
  up_GLV = up_GLV$gene_id,
  up_GRV = up_GRV$gene_id,
  up_GP  = up_GP$gene_id,
  up_GPM = up_GPM$gene_id,
  up_GPD = up_GPD$gene_id
)
####Load tf_rap and tf_list_rap
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
list.files()
tf_rap <- readRDS("tf_rap_annotation.rds")
tf_list_rap <- readRDS("tf_list_rap_vector.rds")
####Intersection
###
TF_up_GLV  <- intersect(up_genes_list$up_GLV, tf_list_rap)
TF_up_GRV  <- intersect(up_genes_list$up_GRV, tf_list_rap)
TF_up_GP   <- intersect(up_genes_list$up_GP, tf_list_rap)
TF_up_GPM  <- intersect(up_genes_list$up_GPM, tf_list_rap)
TF_up_GPD  <- intersect(up_genes_list$up_GPD, tf_list_rap)
#Get all
TF_up_all_G <- unique(c(TF_up_GLV,
                        TF_up_GRV,
                        TF_up_GP,
                        TF_up_GPM,
                        TF_up_GPD))

length(TF_up_all_G)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/resultsTF2")
#Save TF_up tissue genes
write.csv(data.frame(Gene = TF_up_all_G),
          "TF_up_all_G.csv",
          row.names = FALSE)
TF_presence_matrix <- data.frame(
  Gene = TF_up_all_G,
  GLV = TF_up_all_G %in% TF_up_GLV,
  GRV = TF_up_all_G %in% TF_up_GRV,
  GP  = TF_up_all_G %in% TF_up_GP,
  GPM = TF_up_all_G %in% TF_up_GPM,
  GPD = TF_up_all_G %in% TF_up_GPD
)
write.csv(TF_presence_matrix,
          "TF_up_presence_matrix_G.csv",
          row.names = FALSE)
write.csv(data.frame(RAP_ID = TF_up_GLV),
          "TF_up_GLV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_GRV),
          "TF_up_GRV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_GP),
          "TF_up_GP.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_GPM),
          "TF_up_GPM.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_up_GPD),
          "TF_up_GPD.csv",
          row.names = FALSE)
###Create function
get_family_count <- function(tf_gene_vector, tf_annotation){
  
  tf_info <- tf_annotation[tf_annotation$RAP_ID %in% tf_gene_vector, ]
  
  fam_count <- table(tf_info$Family)
  
  fam_df <- as.data.frame(fam_count)
  colnames(fam_df) <- c("Family", "Count")
  
  return(fam_df)
}
fam_up_GLV  <- get_family_count(TF_up_GLV, tf_rap)
fam_up_GRV  <- get_family_count(TF_up_GRV, tf_rap)
fam_up_GP   <- get_family_count(TF_up_GP, tf_rap)
fam_up_GPM  <- get_family_count(TF_up_GPM, tf_rap)
fam_up_GPD  <- get_family_count(TF_up_GPD, tf_rap)
#Rename column names
colnames(fam_up_GLV)[2]  <- "GLV"
colnames(fam_up_GRV)[2]  <- "GRV"
colnames(fam_up_GP)[2]   <- "GP"
colnames(fam_up_GPM)[2]  <- "GPM"
colnames(fam_up_GPD)[2]  <- "GPD"
library(dplyr)

fam_up_all <- Reduce(function(x, y) full_join(x, y, by="Family"),
                     list(fam_up_GLV,
                          fam_up_GRV,
                          fam_up_GP,
                          fam_up_GPM,
                          fam_up_GPD))
#Replave NA
fam_up_all[is.na(fam_up_all)] <- 0
#Convert to matrix
fam_up_matrix <- as.matrix(fam_up_all[, -1])
rownames(fam_up_matrix) <- fam_up_all$Family
### Set correct tissue order
desired_order <- c("GRV", "GLV", "GP", "GPM", "GPD")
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
pdf("TFfamily_heatmapUP_G2_G_scaled.pdf",
    width = 8,
    height = 12)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         fontsize_row = 6)
dev.off()
png("TF_family_heatmapUP_G2_G_scaled.png",
    width = 3000,
    height = 4000,
    res = 600)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         fontsize_row = 6)
dev.off()
#2nd heatmap refined
pdf("TFfamily_heatmapUP_G.pdf", width=8, height=12)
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
        main = "Total Upregulated TFs per Tissue in G",
        ylab = "Number of TF Genes")

dev.off()
png("Total_TF_barplot.png", width = 2000, height = 1500, res = 300)

barplot(colSums(fam_up_matrix),
        col = "steelblue",
        main = "Total Upregulated TFs per Tissue in G",
        ylab = "Number of TF Genes")

dev.off()
######################################
#DOWN GENES
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
list.files()
#Load files 
down_GLV <- read.csv("STUDY10/tables/STUDY10_down_adjusted_p_0.05_FC_1.5.csv")
down_GRV <- read.csv("STUDY12/tables/STUDY12_down_adjusted_p_0.05_FC_1.5.csv")
down_GP  <- read.csv("STUDY11/tables/STUDY11_down_adjusted_p_0.05_FC_1.5.csv")
down_GPM <- read.csv("STUDY13/tables/STUDY13_down_adjusted_p_0.05_FC_1.5.csv")
down_GPD <- read.csv("STUDY14/tables/STUDY14_down_adjusted_p_0.05_FC_1.5.csv")
down_genes_list <- list(
  down_GLV = down_GLV$gene_id,
  down_GRV = down_GRV$gene_id,
  down_GP  = down_GP$gene_id,
  down_GPM = down_GPM$gene_id,
  down_GPD = down_GPD$gene_id
)
####Load tf_rap and tf_list_rap
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
list.files()
tf_rap <- readRDS("tf_rap_annotation.rds")
tf_list_rap <- readRDS("tf_list_rap_vector.rds")
####Intersection
###
TF_down_GLV  <- intersect(down_genes_list$down_GLV, tf_list_rap)
TF_down_GRV  <- intersect(down_genes_list$down_GRV, tf_list_rap)
TF_down_GP   <- intersect(down_genes_list$down_GP, tf_list_rap)
TF_down_GPM  <- intersect(down_genes_list$down_GPM, tf_list_rap)
TF_down_GPD  <- intersect(down_genes_list$down_GPD, tf_list_rap)
#Get all
TF_down_all_G <- unique(c(TF_down_GLV,
                          TF_down_GRV,
                          TF_down_GP,
                          TF_down_GPM,
                          TF_down_GPD))
length(TF_down_all_G)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/resultsTF2")
#Save TF_up tissue genes
write.csv(data.frame(Gene = TF_down_all_G),
          "TF_down_all_G.csv",
          row.names = FALSE)
TF_presence_matrix <- data.frame(
  Gene = TF_down_all_G,
  GLV = TF_down_all_G %in% TF_down_GLV,
  GRV = TF_down_all_G %in% TF_down_GRV,
  GP  = TF_down_all_G %in% TF_down_GP,
  GPM = TF_down_all_G %in% TF_down_GPM,
  GPD = TF_down_all_G %in% TF_down_GPD
)
write.csv(TF_presence_matrix,
          "TF_down_presence_matrix_G.csv",
          row.names = FALSE)
##########################
write.csv(data.frame(RAP_ID = TF_down_GLV),
          "TF_down_GLV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_GRV),
          "TF_down_GRV.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_GP),
          "TF_down_GP.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_GPM),
          "TF_down _GPM.csv",
          row.names = FALSE)

write.csv(data.frame(RAP_ID = TF_down_GPD),
          "TF_down_GPD.csv",
          row.names = FALSE)
###Create function
get_family_countII <- function(tf_gene_vector, tf_annotation){
  
  tf_info <- tf_annotation[tf_annotation$RAP_ID %in% tf_gene_vector, ]
  
  fam_count <- table(tf_info$Family)
  
  fam_df <- as.data.frame(fam_count)
  colnames(fam_df) <- c("Family", "Count")
  
  return(fam_df)
}
fam_down_GLV  <- get_family_count(TF_down_GLV, tf_rap)
fam_down_GRV  <- get_family_count(TF_down_GRV, tf_rap)
fam_down_GP   <- get_family_count(TF_down_GP, tf_rap)
fam_down_GPM  <- get_family_count(TF_down_GPM, tf_rap)
fam_down_GPD  <- get_family_count(TF_down_GPD, tf_rap)
#Rename column names
colnames(fam_down_GLV)[2]  <- "GLV"
colnames(fam_down_GRV)[2]  <- "GRV"
colnames(fam_down_GP)[2]   <- "GP"
colnames(fam_down_GPM)[2]  <- "GPM"
colnames(fam_down_GPD)[2]  <- "GPD"
library(dplyr)
fam_down_all <- Reduce(function(x, y) full_join(x, y, by="Family"),
                       list(fam_down_GLV,
                            fam_down_GRV,
                            fam_down_GP,
                            fam_down_GPM,
                            fam_down_GPD))
#Replace NA
fam_down_all[is.na(fam_down_all)] <- 0
#save
write.csv(fam_down_all,
          "TF_family_counts_down_G.csv",
          row.names = FALSE)
#Convert to matrix
fam_down_matrix <- as.matrix(fam_down_all[, -1])
rownames(fam_down_matrix) <- fam_down_all$Family
### Set correct tissue order
desired_order <- c("GRV", "GLV", "GP", "GPM", "GPD")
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
pdf("TFfamily_heatmapDOWNG2_G_scaled.pdf",
    width = 8,
    height = 12)

pheatmap(scaled_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         fontsize_row = 6)
dev.off()
png("TF_family_heatmapDOWNG2_G_scaled.png",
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
pdf("Total_TF_barplotDOWN_G.pdf", width = 6, height = 5)

barplot(colSums(fam_down_matrix),
        col = "steelblue",
        main = "Total Downregulated TFs per Tissue in G",
        ylab = "Number of TF Genes")

dev.off()
png("Total_TF_barplotDOWN_G.png", width = 2000, height = 1500, res = 300)

barplot(colSums(fam_down_matrix),
        col = "steelblue",
        main = "Total Downregulated TFs per Tissue in G",
        ylab = "Number of TF Genes")

dev.off()