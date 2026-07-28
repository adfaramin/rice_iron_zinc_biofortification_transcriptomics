####
####PCA and DEG barplots for genotype2
####Dated 22 02 2026
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
list.files()
##Load files study10 - 14
study10 <- read.delim("STUDY10/tables/Treated_vs_Control_logCPMCounts.tsv")
study11 <- read.delim("STUDY11/tables/Treated_vs_Control_logCPMCounts.tsv")
study12 <- read.delim("STUDY12/tables/Treated_vs_Control_logCPMCounts.tsv")
study13 <- read.delim("STUDY13/tables/Treated_vs_Control_logCPMCounts.tsv")
study14 <- read.delim("STUDY14/tables/Treated_vs_Control_logCPMCounts.tsv")
###Change the geneid column as rownames (row identifier)
#PCA expects genes as rownames
rownames(study10) <- study10$ID
study10 <- study10[, -1]

rownames(study11) <- study11$ID
study11 <- study11[, -1]

rownames(study12) <- study12$ID
study12 <- study12[, -1]

rownames(study13) <- study13$ID
study13 <- study13[, -1]

rownames(study14) <- study14$ID
study14 <- study14[, -1]
###Rename columns to avoid duplicates (GSV is in every study)
colnames(study10) <- c("GSV_10","GLV")
colnames(study11) <- c("GSV_11","GP")
colnames(study12) <- c("GSV_12","GRV")
colnames(study13) <- c("GSV_13","GPM")
colnames(study14) <- c("GSV_14","GPD")
#Check gene order
identical(rownames(study10), rownames(study11))
###FALSE because gene lists differ in studies
##So we will merge by geneid
##Add geneid back as column (temporarily)
study10$ID <- rownames(study10)
study11$ID <- rownames(study11)
study12$ID <- rownames(study12)
study13$ID <- rownames(study13)
study14$ID <- rownames(study14)
#Merge
merged12 <- merge(study10, study11, by="ID")
merged123 <- merge(merged12, study12, by="ID")
merged1234 <- merge(merged123, study13, by="ID")
all_logCPM <- merge(merged1234, study14, by="ID")
#Set rownames again
rownames(all_logCPM) <- all_logCPM$ID
all_logCPM <- all_logCPM[, -1]
#Sanity check
dim(all_logCPM)
###Now choose top 1000 variable genes (generalized for RNAseq)
vars <- apply(all_logCPM, 1, var)
topVarGenes <- names(sort(vars, decreasing = TRUE))[1:1000]

pca <- prcomp(t(all_logCPM[topVarGenes, ]))

pca_data <- as.data.frame(pca$x)
pca_data$Sample <- rownames(pca_data)
percentVar <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
library(ggplot2)

ggplot(pca_data, aes(PC1, PC2, label = Sample)) +
  geom_point(size = 5, color = "darkred") +
  geom_text(vjust = -1) +
  theme_classic(base_size = 15) +
  labs(title = "PCA Across Tissues",
       x = paste0("PC1 (", percentVar[1], "%)"),
       y = paste0("PC2 (", percentVar[2], "%)"))

percentVar <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
###Improve
pca_data$Group <- ifelse(grepl("GSV", pca_data$Sample),
                         "GSV",
                         pca_data$Sample)
library(ggplot2)

ggplot(pca_data, aes(PC1, PC2)) +
  geom_point(aes(fill = Group),
             size = 5,
             shape = 21,
             color = "black",
             stroke = 1.2) +
  theme_classic(base_size = 18) +
  labs(title = "Principal Component Analysis of Tissues",
       x = paste0("PC1 (", percentVar[1], "%)"),
       y = paste0("PC2 (", percentVar[2], "%)")) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text = element_text(color = "black"),
    legend.title = element_blank()
  )
##Highlight GSV and save it as object
p <- ggplot(pca_data, aes(PC1, PC2)) +
  geom_point(aes(fill = Group),
             size = 6,
             shape = 21,
             color = "black",
             stroke = 1.2) +
  scale_fill_manual(values = c(
    "GSV" = "red",
    "GLV" = "steelblue",
    "GP" = "orange",
    "GRV" = "purple",
    "GPM" = "green",
    "GPD" = "darkgreen"
  )) +
  theme_classic(base_size = 18) +
  labs(title = "PCA Across Tissues",
       x = paste0("PC1 (", percentVar[1], "%)"),
       y = paste0("PC2 (", percentVar[2], "%)")) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank()
  )
p
ggsave("PCA_Tissues.pdf",
       plot = p,
       width = 6,
       height = 5)
ggsave("PCA_Tissues.tiff",
       plot = p,
       width = 7,
       height = 6,
       dpi = 800,
       compression = "lzw")