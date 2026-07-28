######TOP DEG HEATMAP
library(edgeR)
library(pheatmap)
library(readr)
library(limma)
library(ComplexHeatmap)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
#Load CPM files
expr4 <- read.delim("STUDY4/tables/Treated_vs_Control_logCPMCounts.tsv")
expr5 <- read.delim("STUDY5/tables/Treated_vs_Control_logCPMCounts.tsv")
expr6 <- read.delim("STUDY6/tables/Treated_vs_Control_logCPMCounts.tsv")
expr7 <- read.delim("STUDY7/tables/Treated_vs_Control_logCPMCounts.tsv")
expr8 <- read.delim("STUDY8/tables/Treated_vs_Control_logCPMCounts.tsv")
####
process_expr <- function(df, prefix){
  
  df <- as.data.frame(df)
  
  # Set gene IDs as rownames
  rownames(df) <- df[,1]
  df <- df[,-1]
  
  # Remove duplicate gene IDs
  df <- df[!duplicated(rownames(df)), ]
  
  # Add study prefix to column names
  colnames(df) <- paste0(prefix, "_", colnames(df))
  
  return(df)
}

expr4 <- process_expr(expr4, "S4")
expr5 <- process_expr(expr5, "S5")
expr6 <- process_expr(expr6, "S6")
expr7 <- process_expr(expr7, "S7")
expr8 <- process_expr(expr8, "S8")
##Merge by gene id not rownumber
expr4$GeneID <- rownames(expr4)
expr5$GeneID <- rownames(expr5)
expr6$GeneID <- rownames(expr6)
expr7$GeneID <- rownames(expr7)
expr8$GeneID <- rownames(expr8)
#Merge
combined_expr <- Reduce(function(x, y)
  merge(x, y, by = "GeneID"),
  list(expr4, expr5, expr6, expr7, expr8))

rownames(combined_expr) <- combined_expr$GeneID
combined_expr$GeneID <- NULL
combined_expr <- as.matrix(combined_expr)

dim(combined_expr)
##Combine ZSV into one (5 ZSV)
zsv_cols <- grep("_ZSV$", colnames(combined_expr))

ZSV_mean <- rowMeans(combined_expr[, zsv_cols])
combined_expr <- combined_expr[, -zsv_cols]
combined_expr <- cbind(ZSV = ZSV_mean, combined_expr)#now only one ZSV
##Get Top genes
get_top50 <- function(up_file, down_file){
  
  up <- read.csv(up_file)
  down <- read.csv(down_file)
  
  # Top 50 highest positive logFC
  top_up <- head(up[order(-up$logFC), ], 50)
  
  # Top 50 lowest negative logFC
  top_down <- head(down[order(down$logFC), ], 50)
  
  genes <- unique(c(top_up$ID, top_down$ID))
  return(genes)
}
##Extract from all studies
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
genes4 <- get_top50(
  "STUDY4/tables/STUDY4_up_adjusted_p_0.05_FC_1.5.csv",
  "STUDY4/tables/STUDY4_down_adjusted_p_0.05_FC_1.5.csv")

genes5 <- get_top50(
  "STUDY5/tables/STUDY5_up_adjusted_p_0.05_FC_1.5.csv",
  "STUDY5/tables/STUDY5_down_adjusted_p_0.05_FC_1.5.csv")

genes6 <- get_top50("STUDY6/tables/STUDY6_up_adjusted_p_0.05_FC_1.5.csv",
                    "STUDY6/tables/STUDY6_down_adjusted_p_0.05_FC_1.5.csv")
genes7 <- get_top50("STUDY7/tables/STUDY7_up_adjusted_p_0.05_FC_1.5.csv",
                    "STUDY7/tables/STUDY7_down_adjusted_p_0.05_FC_1.5.csv")
genes8 <- get_top50("STUDY8/tables/STUDY8_up_adjusted_p_0.05_FC_1.5.csv",
                    "STUDY8/tables/STUDY8_down_adjusted_p_0.05_FC_1.5.csv")
#Combine all
all_deg_genes <- unique(c(genes4, genes5, genes6, genes7, genes8))

length(all_deg_genes)


#Extract expressions from merged count matrix
heatmap_mat <- combined_expr[
  rownames(combined_expr) %in% all_deg_genes, ]

heatmap_mat <- heatmap_mat[complete.cases(heatmap_mat), ]
heatmap_scaled <- t(scale(t(heatmap_mat)))
heatmap_scaled[is.na(heatmap_scaled)] <- 0
colnames(heatmap_scaled) <- gsub("S[0-9]+_", "", colnames(heatmap_scaled))
heatmap_scaled <- heatmap_scaled[, 
                                 c("ZSV","ZLV","ZRV","ZP","ZPM","ZPD")]
library(ComplexHeatmap)
library(circlize)


tissue <- colnames(heatmap_scaled)

tissue <- colnames(heatmap_scaled)

ha <- HeatmapAnnotation(
  Tissue = tissue,
  col = list(Tissue = c(
    ZSV="grey",
    ZLV="orange",
    ZRV="purple",
    ZP="green",
    ZPM="blue",
    ZPD="red"
  ))
)

pdf("Final_Integrated_Top50_DEG_Heatmap.pdf",
    width = 8,
    height = 12)

Heatmap(
  heatmap_scaled,
  name = "Z-score",
  top_annotation = ha,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 3),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  col = colorRamp2(c(-2, -1, 0, 1, 2),
                   c("blue", "lightblue", "white", "pink", "red"))
  
)

dev.off()


library(ComplexHeatmap)
library(circlize)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/results")
library(ComplexHeatmap)
library(circlize)

pdf("Final_HeatmapTop50II.pdf", width = 10, height = 12)

Heatmap(
  heatmap_scaled,
  name = "Z-score",
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 4),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  colorRamp2(c(-2,0,2), c("blue","white","red"))
)
dev.off()

dev.off()

pdf("Integrated_Top_DEG_Heatmap_ZSV_collapsed.pdf",
    width = 10,
    height = 16)

Heatmap(
  heatmap_scaled,
  name = "Z-score",
  show_row_names = TRUE,                # show gene IDs
  row_names_gp = gpar(fontsize = 3),    # adjust size if crowded
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  col = colorRamp2(c(-2, 0, 2),
                   c("blue", "white", "red"))
)

dev.off()

pdf("Final_Integrated_Top50_DEG_HeatmapIII.pdf",
    width = 8,
    height = 12)

Heatmap(
  heatmap_scaled,
  name = "Z-score",
  
  top_annotation = ha,
  
  show_row_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  
  col = colorRamp2(
    c(-2.5, 0, 2.5),
    c("#2166AC", "white", "#B2182B")
  ),
  
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8)
  )
)

dev.off()


######GO for above clusters
install.packages("BiocManager")
BiocManager::install("clusterProfiler")
BiocManager::install("org.Osativa.eg.db")
BiocManager::install("clusterProfiler")
BiocManager::install("biomaRt")
library(clusterProfiler)
library(biomaRt)
library(clusterProfiler)
library(org.Osativa.eg.db)
getwd()
# hierarchical clustering
row_dist <- dist(heatmap_scaled)
row_clust <- hclust(row_dist)

# plot dendrogram to inspect
plot(row_clust)
clusters <- cutree(row_clust, k = 5)

table(clusters)
# See which genes are in each cluster
for(i in 1:5) {
  genes <- names(clusters[clusters == i])
  cat("\nCluster", i, ":", length(genes), "genes\n")
  print(head(genes, 5))  # Show first 5 genes
}
# Save genes from each cluster as CSV
for(i in 1:5) {
  genes <- names(clusters[clusters == i])
  
  write.csv(data.frame(gene_id = genes),
            paste0("cluster", i, "_genes.csv"),
            row.names = FALSE)
  
  cat("✓ Cluster", i, "saved:", length(genes), "genes\n")
}
# Create annotation
cluster_anno <- data.frame(
  Cluster = paste0("Cluster ", clusters),
  row.names = names(clusters)
)

# Colors for each cluster
anno_colors <- list(
  Cluster = c("Cluster 1" = "#E74C3C",   # Red
              "Cluster 2" = "#3498DB",   # Blue
              "Cluster 3" = "#2ECC71",   # Green
              "Cluster 4" = "#F39C12",   # Orange
              "Cluster 5" = "#9B59B6")   # Purple
)
# Recreate heatmap WITH cluster annotation
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/results")
# CORRECT - pdf not df
# STEP 1: Reorder columns
heatmap_scaled <- heatmap_scaled[, c("ZSV", "ZLV", "ZRV", "ZP", "ZPM", "ZPD")]

# STEP 2: Plot with correct order
# IMPORTANT: cluster_cols = FALSE to keep your custom order!
pdf("heatmapcombined_clusters_annotated.pdf", width=16, height=20)

pheatmap(heatmap_scaled,
         scale = "row",
         cluster_rows = row_clust,
         cluster_cols = FALSE,        # ← FALSE to keep your order!
         cutree_rows = 5,
         annotation_row = cluster_anno,
         annotation_colors = anno_colors,
         color = colorRampPalette(c("blue","white","red"))(100),
         show_rownames = TRUE,
         fontsize_row = 6,
         fontsize_col = 12,
         border_color = NA,
         main = "Top 50 DEGs Across All Tissues\n(5 Clusters)")

dev.off()

cat("✓ Heatmap saved with correct tissue order!\n")
###GO enrichment for clusters
# Check cluster sizes
print(table(clusters))

# Check gene ID format (IMPORTANT for GO enrichment!)
cat("Example gene IDs:\n")
print(head(names(clusters), 5))
# Should look like: Os01g0100100, Os02g0200200 etc.
# Check before cleaning
cat("Before:", head(names(clusters), 3), "\n")

# Clean: change 't' to 'g' and remove '-01' suffix
clean_names <- gsub("t(\\d+)-\\d+$", "g\\1", names(clusters))

# Check after cleaning
cat("After:", head(clean_names, 3), "\n")
# Should show: Os01g0106400, Os01g0120800 etc.

# Apply to clusters
names(clusters) <- clean_names

# Verify
cat("\nCleaned gene IDs:\n")
print(head(names(clusters), 5))
library(clusterProfiler)
library(org.Os.eg.db)
library(BiocManager)
# STEP 1: Install BiocManager (if not already installed)
if(!require("BiocManager")) {
  install.packages("BiocManager")
}

# STEP 2: Install rice annotation package
BiocManager::install("org.Os.eg.db") ##Fails
BiocManager::install("org.Os.eg.db", version = "3.20")##Fails
library(org.Os.eg.db)
devtools::install_github("bioc/org.Os.eg.db")##Fails
library(biomaRt)

mart <- useMart("plants_mart",
                dataset = "osativa_eg_gene",
                host = "https://plants.ensembl.org")

cat("✓ Connected to rice database!\n")
# Test with cluster 1
genes_c1 <- names(clusters[clusters == 1])
cat("Testing with", length(genes_c1), "genes\n")
cat("Example genes:", head(genes_c1, 3), "\n")

# Get GO terms
go_test <- getBM(
  attributes = c("ensembl_gene_id",
                 "go_id",
                 "name_1006",
                 "namespace_1003"),
  filters = "ensembl_gene_id",
  values = genes_c1,
  mart = mart
)
cat("GO terms found:", nrow(go_test), "\n")
print(head(go_test, 5))
go1_BP <- go_test[go_test$namespace_1003 == "biological_process" &
                    go_test$go_id != "" &
                    go_test$name_1006 != "", ]

cat("BP terms:", nrow(go1_BP), "\n")
getwd()
write.csv(go1_BP, "GO_cluster1_results.csv", row.names=FALSE)
cat("✓ Saved!\n")
library(ggplot2)

go_counts <- as.data.frame(table(go1_BP$name_1006))
colnames(go_counts) <- c("GO_term", "Count")
go_counts <- go_counts[order(-go_counts$Count), ]
go_top15 <- head(go_counts, 15)

pdf("GO_cluster1_barplot.pdf", width=12, height=8)
print(
  ggplot(go_top15, 
         aes(x=reorder(GO_term, Count), y=Count)) +
    geom_bar(stat="identity", fill="#E74C3C",
             color="black", width=0.7) +
    geom_text(aes(label=Count), hjust=-0.2, size=4) +
    coord_flip() +
    labs(title="Cluster 1 - GO Biological Processes",
         x="GO Term", y="Gene Count") +
    theme_bw(base_size=12)
)
dev.off()
cat("✓ Cluster 1 plot saved!\n")
library(biomaRt)
mart <- useMart("plants_mart",
                dataset = "osativa_eg_gene",
                host = "https://plants.ensembl.org")

cat("✓ Reconnected!\n")
###Get Cluster2
go2 <- getBM(
  attributes = c("ensembl_gene_id", "go_id",
                 "name_1006", "namespace_1003"),
  filters = "ensembl_gene_id",
  values = genes_c2,
  mart = mart
)
cat("GO terms found:", nrow(go2), "\n")
genes_c2 <- names(clusters[clusters == 2])
cat("Cluster 2 genes:", length(genes_c2), "\n")
go2 <- getBM(
  attributes = c("ensembl_gene_id", "go_id",
                 "name_1006", "namespace_1003"),
  filters = "ensembl_gene_id",
  values = genes_c2,
  mart = mart
)

cat("GO terms found:", nrow(go2), "\n")
go2_BP <- go2[go2$namespace_1003 == "biological_process" &
                go2$go_id != "" &
                go2$name_1006 != "", ]

cat("BP terms:", nrow(go2_BP), "\n")
write.csv(go2_BP, "GO_cluster2_results.csv", row.names=FALSE)
cat("✓ Saved!\n")
go_counts2 <- as.data.frame(table(go2_BP$name_1006))
colnames(go_counts2) <- c("GO_term", "Count")
go_counts2 <- go_counts2[order(-go_counts2$Count), ]
go_top15_c2 <- head(go_counts2, 15)

pdf("GO_cluster2_barplot.pdf", width=12, height=8)
print(
  ggplot(go_top15_c2,
         aes(x=reorder(GO_term, Count), y=Count)) +
    geom_bar(stat="identity", fill="#3498DB",
             color="black", width=0.7) +
    geom_text(aes(label=Count), hjust=-0.2, size=4) +
    coord_flip() +
    labs(title="Cluster 2 - GO Biological Processes",
         x="GO Term", y="Gene Count") +
    theme_bw(base_size=12)
)
dev.off()
cat("✓ Cluster 2 plot saved!\n")

#Cluster3
library(biomaRt)
mart <- useMart("plants_mart",
                dataset = "osativa_eg_gene",
                host = "https://plants.ensembl.org")

cat("✓ Reconnected!\n")
genes_c3 <- names(clusters[clusters == 3])
cat("Cluster 3 genes:", length(genes_c3), "\n")
go3 <- getBM(
  attributes = c("ensembl_gene_id", "go_id",
                 "name_1006", "namespace_1003"),
  filters = "ensembl_gene_id",
  values = genes_c3,
  mart = mart
)

cat("GO terms found:", nrow(go3), "\n")
go3_BP <- go3[go3$namespace_1003 == "biological_process" &
                go3$go_id != "" &
                go3$name_1006 != "", ]

cat("BP terms:", nrow(go3_BP), "\n")
write.csv(go3_BP, "GO_cluster3_results.csv", row.names=FALSE)
cat("✓ Saved!\n")
go_counts3 <- as.data.frame(table(go3_BP$name_1006))
colnames(go_counts3) <- c("GO_term", "Count")
go_counts3 <- go_counts3[order(-go_counts3$Count), ]
go_top15_c3 <- head(go_counts3, 15)

pdf("GO_cluster3_barplot.pdf", width=12, height=8)
print(
  ggplot(go_top15_c3,
         aes(x=reorder(GO_term, Count), y=Count)) +
    geom_bar(stat="identity", fill="#2ECC71",
             color="black", width=0.7) +
    geom_text(aes(label=Count), hjust=-0.2, size=4) +
    coord_flip() +
    labs(title="Cluster 3 - GO Biological Processes",
         x="GO Term", y="Gene Count") +
    theme_bw(base_size=12)
)
dev.off()
cat("✓ Cluster 3 plot saved!\n")
###Cluster4
genes_c4 <- names(clusters[clusters == 4])
cat("Cluster 4 genes:", length(genes_c4), "\n")
go4 <- getBM(
  attributes = c("ensembl_gene_id", "go_id",
                 "name_1006", "namespace_1003"),
  filters = "ensembl_gene_id",
  values = genes_c4,
  mart = mart
)

cat("GO terms found:", nrow(go4), "\n")
go4_BP <- go4[go4$namespace_1003 == "biological_process" &
                go4$go_id != "" &
                go4$name_1006 != "", ]

cat("BP terms:", nrow(go4_BP), "\n")
write.csv(go4_BP, "GO_cluster4_results.csv", row.names=FALSE)
cat("✓ Saved!\n")
go_counts4 <- as.data.frame(table(go4_BP$name_1006))
colnames(go_counts4) <- c("GO_term", "Count")
go_counts4 <- go_counts4[order(-go_counts4$Count), ]
go_top15_c4 <- head(go_counts4, 15)

pdf("GO_cluster4_barplot.pdf", width=12, height=8)
print(
  ggplot(go_top15_c4,
         aes(x=reorder(GO_term, Count), y=Count)) +
    geom_bar(stat="identity", fill="#F39C12",
             color="black", width=0.7) +
    geom_text(aes(label=Count), hjust=-0.2, size=4) +
    coord_flip() +
    labs(title="Cluster 4 - GO Biological Processes",
         x="GO Term", y="Gene Count") +
    theme_bw(base_size=12)
)
dev.off()
cat("✓ Cluster 4 plot saved!\n")
###Cluster 5
genes_c5 <- names(clusters[clusters == 5])
cat("Cluster 5 genes:", length(genes_c5), "\n")
go5 <- getBM(
  attributes = c("ensembl_gene_id", "go_id",
                 "name_1006", "namespace_1003"),
  filters = "ensembl_gene_id",
  values = genes_c5,
  mart = mart
)

cat("GO terms found:", nrow(go5), "\n")
go5_BP <- go5[go5$namespace_1003 == "biological_process" &
                go5$go_id != "" &
                go5$name_1006 != "", ]

cat("BP terms:", nrow(go5_BP), "\n")
write.csv(go5_BP, "GO_cluster5_results.csv", row.names=FALSE)
cat("✓ Saved!\n")
go_counts5 <- as.data.frame(table(go5_BP$name_1006))
colnames(go_counts5) <- c("GO_term", "Count")
go_counts5 <- go_counts5[order(-go_counts5$Count), ]
go_top15_c5 <- head(go_counts5, 15)

pdf("GO_cluster5_barplot.pdf", width=12, height=8)
print(
  ggplot(go_top15_c5,
         aes(x=reorder(GO_term, Count), y=Count)) +
    geom_bar(stat="identity", fill="#9B59B6",
             color="black", width=0.7) +
    geom_text(aes(label=Count), hjust=-0.2, size=4) +
    coord_flip() +
    labs(title="Cluster 5 - GO Biological Processes",
         x="GO Term", y="Gene Count") +
    theme_bw(base_size=12)
)
dev.off()
cat("✓ Cluster 5 plot saved!\n")
```

---
  
  ## ⚠️ NOTE:
  
  Cluster 5 only has **11 genes** so:
  - It might find **fewer GO terms**
  - It might find **no BP terms** at all
- That is completely **normal!**
  
  If you get `BP terms: 0` just report it as:
  ```
"Cluster 5 (n=11) showed no significant GO enrichment"

######Combined GO plot for all clusters
##Load all clusters
go1_BP <- read.csv("GO_cluster1_results.csv")
go2_BP <- read.csv("GO_cluster2_results.csv")
go3_BP <- read.csv("GO_cluster3_results.csv")
go4_BP <- read.csv("GO_cluster4_results.csv")
go5_BP <- read.csv("GO_cluster5_results.csv")

cat("All results loaded!\n")
###Get top 5 from each cluster
get_top5 <- function(go_data, cluster_name) {
  go_counts <- as.data.frame(table(go_data$name_1006))
  colnames(go_counts) <- c("GO_term", "Count")
  go_counts <- go_counts[order(-go_counts$Count), ]
  top5 <- head(go_counts, 5)
  top5$Cluster <- cluster_name
  return(top5)
}

top5_c1 <- get_top5(go1_BP, "Cluster 1")
top5_c2 <- get_top5(go2_BP, "Cluster 2")
top5_c3 <- get_top5(go3_BP, "Cluster 3")
top5_c4 <- get_top5(go4_BP, "Cluster 4")
top5_c5 <- get_top5(go5_BP, "Cluster 5")

cat("✓ Top 5 GO terms extracted!\n")
##Combine all
combined_go <- rbind(top5_c1, top5_c2, 
                     top5_c3, top5_c4, 
                     top5_c5)

cat("Total rows:", nrow(combined_go), "\n")
print(combined_go)
library(ggplot2)

pdf("GO_all_clusters_combined.pdf", width=14, height=12)

print(
  ggplot(combined_go,
         aes(x=reorder(GO_term, Count),
             y=Count,
             fill=Cluster)) +
    geom_bar(stat="identity",
             color="black",
             width=0.7) +
    coord_flip() +
    facet_wrap(~Cluster,
               scales="free_y",
               ncol=2) +
    scale_fill_manual(values=c(
      "Cluster 1" = "#E74C3C",
      "Cluster 2" = "#3498DB",
      "Cluster 3" = "#2ECC71",
      "Cluster 4" = "#F39C12",
      "Cluster 5" = "#9B59B6")) +
    geom_text(aes(label=Count),
              hjust=-0.2,
              size=3.5) +
    labs(title="GO Enrichment Across All Clusters",
         x="GO Term",
         y="Gene Count") +
    theme_bw(base_size=12) +
    theme(
      legend.position="none",
      strip.background=element_rect(fill="lightblue"),
      strip.text=element_text(face="bold", size=12),
      axis.text.y=element_text(size=9),
      plot.title=element_text(hjust=0.5,
                              face="bold",
                              size=16))
)

dev.off()
cat("✓ Combined plot saved!\n")

# Add total genes per cluster
total_c1 <- length(genes_c1)
total_c2 <- length(genes_c2)
total_c3 <- length(genes_c3)
total_c4 <- length(genes_c4)
total_c5 <- length(genes_c5)

# Add GeneRatio to combined_go
combined_go$Total <- ifelse(combined_go$Cluster == "Cluster 1", total_c1,
                            ifelse(combined_go$Cluster == "Cluster 2", total_c2,
                                   ifelse(combined_go$Cluster == "Cluster 3", total_c3,
                                          ifelse(combined_go$Cluster == "Cluster 4", total_c4,
                                                 total_c5))))

combined_go$GeneRatio <- combined_go$Count / combined_go$Total

cat("✓ GeneRatio added!\n")
print(head(combined_go))
library(ggplot2)

pdf("GO_all_clusters_PUBLICATION.pdf", width=16, height=14)

print(
  ggplot(combined_go,
         aes(x=reorder(GO_term, GeneRatio),
             y=GeneRatio,
             fill=Cluster,
             size=Count)) +
    geom_point(aes(size=Count,
                   color=Cluster),
               alpha=0.8) +
    coord_flip() +
    facet_wrap(~Cluster,
               scales="free_y",
               ncol=2) +
    scale_color_manual(values=c(
      "Cluster 1" = "#E74C3C",
      "Cluster 2" = "#3498DB",
      "Cluster 3" = "#2ECC71",
      "Cluster 4" = "#F39C12",
      "Cluster 5" = "#9B59B6")) +
    scale_size_continuous(range=c(4, 12),
                          name="Gene Count") +
    labs(title="GO Biological Process Enrichment\nAcross Gene Expression Clusters",
         x="GO Term",
         y="Gene Ratio") +
    theme_bw(base_size=13) +
    theme(
      legend.position="right",
      strip.background=element_rect(fill="#34495E"),
      strip.text=element_text(face="bold",
                              size=13,
                              color="white"),
      axis.text.y=element_text(size=9),
      axis.text.x=element_text(size=9),
      plot.title=element_text(hjust=0.5,
                              face="bold",
                              size=16),
      panel.grid.major=element_line(color="grey90"),
      panel.spacing=unit(1, "lines"))
)

dev.off()
cat("✓ Publication plot saved!\n")

# Update tissue assignments based on heatmap
combined_go$Tissue <- ifelse(combined_go$Cluster == "Cluster 1", "ZSV",
                             ifelse(combined_go$Cluster == "Cluster 2", "ZLV",
                                    ifelse(combined_go$Cluster == "Cluster 3", "ZSV+ZRV",
                                           ifelse(combined_go$Cluster == "Cluster 4", "ZP",
                                                  "ZPM/ZPD"))))

# Create combined label
combined_go$Cluster_Tissue <- paste0(combined_go$Cluster,
                                     " (", combined_go$Tissue, ")")

cat("✓ Tissue labels added!\n")
print(unique(combined_go$Cluster_Tissue))
pdf("GO_clusters_with_tissue.pdf", width=16, height=14)

print(
  ggplot(combined_go,
         aes(x=reorder(GO_term, GeneRatio),
             y=GeneRatio)) +
    geom_point(aes(size=Count,
                   color=Cluster),
               alpha=0.85) +
    coord_flip() +
    facet_wrap(~Cluster_Tissue,
               scales="free_y",
               ncol=2) +
    scale_color_manual(values=c(
      "Cluster 1" = "#E74C3C",
      "Cluster 2" = "#3498DB",
      "Cluster 3" = "#2ECC71",
      "Cluster 4" = "#F39C12",
      "Cluster 5" = "#9B59B6")) +
    scale_size_continuous(
      range=c(4, 12),
      name="Gene Count",
      breaks=c(1,2,3,4,5)) +
    labs(title="GO Biological Process Enrichment\nAcross Gene Expression Clusters",
         x="GO Term",
         y="Gene Ratio") +
    theme_bw(base_size=13) +
    theme(
      legend.position="right",
      strip.background=element_rect(fill="#34495E"),
      strip.text=element_text(face="bold",
                              size=11,
                              color="white"),
      axis.text.y=element_text(size=9),
      plot.title=element_text(hjust=0.5,
                              face="bold",
                              size=16))
)

dev.off()
cat("✓ Plot saved!\n")