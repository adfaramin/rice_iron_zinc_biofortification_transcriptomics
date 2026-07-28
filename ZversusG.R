### G VERSUS Z (ALL TISSUES)
# Install if needed
# install.packages(c("tidyverse", "ComplexUpset"))

library(tidyverse)
library(ComplexUpset)
library(UpSetR)
###Load files
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
ZRV_up  <- read.csv("STUDY16/tables/STUDY16_up_adjusted_p_0.05_FC_1.5.csv")
ZRV_down<- read.csv("STUDY16/tables/STUDY16_down_adjusted_p_0.05_FC_1.5.csv")

ZLV_up  <- read.csv("STUDY17/tables/STUDY17_up_adjusted_p_0.05_FC_1.5.csv")
ZLV_down<- read.csv("STUDY17/tables/STUDY17_down_adjusted_p_0.05_FC_1.5.csv")

ZSV_up  <- read.csv("STUDY18/tables/STUDY18_up_adjusted_p_0.05_FC_1.5.csv")
ZSV_down<- read.csv("STUDY18/tables/STUDY18_down_adjusted_p_0.05_FC_1.5.csv")

ZP_up  <- read.csv("STUDY19/tables/STUDY19_up_adjusted_p_0.05_FC_1.5.csv")
ZP_down<- read.csv("STUDY19/tables/STUDY19_down_adjusted_p_0.05_FC_1.5.csv")

ZPM_up  <- read.csv("STUDY20/tables/STUDY20_up_adjusted_p_0.05_FC_1.5.csv")
ZPM_down<- read.csv("STUDY20/tables/STUDY20_down_adjusted_p_0.05_FC_1.5.csv")

ZPD_up  <- read.csv("STUDY21/tables/STUDY21_up_adjusted_p_0.05_FC_1.5.csv")
ZPD_down<- read.csv("STUDY21/tables/STUDY21_down_adjusted_p_0.05_FC_1.5.csv")
#Extract gene lists
ZRV_up_genes   <- unique(ZRV_up$gene_id)
ZRV_down_genes <- unique(ZRV_down$gene_id)

ZSV_up_genes   <- unique(ZSV_up$gene_id)
ZSV_down_genes <- unique(ZSV_down$gene_id)

ZLV_up_genes   <- unique(ZLV_up$gene_id)
ZLV_down_genes <- unique(ZLV_down$gene_id)

ZP_up_genes    <- unique(ZP_up$gene_id)
ZP_down_genes  <- unique(ZP_down$gene_id)

ZPM_up_genes   <- unique(ZPM_up$gene_id)
ZPM_down_genes <- unique(ZPM_down$gene_id)

ZPD_up_genes   <- unique(ZPD_up$gene_id)
ZPD_down_genes <- unique(ZPD_down$gene_id)
#Sanity check
cat("ZRV UP:", length(ZRV_up_genes), "\n")
cat("ZRV DOWN:", length(ZRV_down_genes), "\n")

cat("ZLV UP:", length(ZLV_up_genes), "\n")
cat("ZLV DOWN:", length(ZLV_down_genes), "\n")

cat("ZSV UP:", length(ZSV_up_genes), "\n")
cat("ZSV DOWN:", length(ZSV_down_genes), "\n")

cat("ZP UP:", length(ZP_up_genes), "\n")
cat("ZP DOWN:", length(ZP_down_genes), "\n")

cat("ZPM UP:", length(ZPM_up_genes), "\n")
cat("ZPM DOWN:", length(ZPM_down_genes), "\n")

cat("ZPD UP:", length(ZPD_up_genes), "\n")
cat("ZPD DOWN:", length(ZPD_down_genes), "\n")
##Common UP genes across all 6
common_up <- Reduce(intersect, list(
  ZRV_up_genes,
  ZSV_up_genes,
  ZLV_up_genes,
  ZP_up_genes,
  ZPM_up_genes,
  ZPD_up_genes
))

length(common_up)
####Common down genes across all 6
common_down <- Reduce(intersect, list(
  ZRV_down_genes,
  ZSV_down_genes,
  ZLV_down_genes,
  ZP_down_genes,
  ZPM_down_genes,
  ZPD_down_genes
))

length(common_down)
#Save
# Convert to dataframe
common_up_df   <- data.frame(gene_id = common_up)
common_down_df <- data.frame(gene_id = common_down)
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/Z versus G")
# Save
write.csv(common_up_df,
          "Common_UP_in_Z_across_all_6_tissues.csv",
          row.names = FALSE)

write.csv(common_down_df,
          "Common_UP_in_G_across_all_6_tissues.csv",
          row.names = FALSE)
library(UpSetR)

up_list <- list(
  ZRV = ZRV_up_genes,
  ZSV = ZSV_up_genes,
  ZLV = ZLV_up_genes,
  ZP  = ZP_up_genes,
  ZPM = ZPM_up_genes,
  ZPD = ZPD_up_genes
)
up_input <- fromList(up_list)
tissue_colors <- c(
  "ZRV" = "#1b9e77",
  "ZSV" = "#d95f02",
  "ZLV" = "#7570b3",
  "ZP"  = "#e7298a",
  "ZPM" = "#66a61e",
  "ZPD" = "#e6ab02"
)
pdf("UP_in_Z_UpSet_plot.pdf", width = 10, height = 6)
upset(
  up_input,
  sets = names(up_list),
  nsets = 6,
  nintersects = 30,
  order.by = "freq",
  sets.bar.color = tissue_colors,
  main.bar.color = "black",
  matrix.color = "black",
  text.scale = 1.3
)
dev.off()
#Down genes
down_list <- list(
  ZRV = ZRV_down_genes,
  ZSV = ZSV_down_genes,
  ZLV = ZLV_down_genes,
  ZP  = ZP_down_genes,
  ZPM = ZPM_down_genes,
  ZPD = ZPD_down_genes
)

down_input <- fromList(down_list)
#Plot
pdf("DOWN_in_Z_UpSet_plot.pdf", width = 10, height = 6)
upset(
  down_input,
  sets = names(down_list),
  nsets = 6,
  nintersects = 30,
  order.by = "freq",
  sets.bar.color = tissue_colors,
  main.bar.color = "black",
  matrix.color = "black",
  text.scale = 1.3
)
########
#######
#Barplot
deg_counts <- data.frame(
  Tissue = c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD"),
  Higher_in_Z = c(length(ZRV_up_genes),
                  length(ZSV_up_genes),
                  length(ZLV_up_genes),
                  length(ZP_up_genes),
                  length(ZPM_up_genes),
                  length(ZPD_up_genes)),
  Higher_in_G = c(length(ZRV_down_genes),
                  length(ZSV_down_genes),
                  length(ZLV_down_genes),
                  length(ZP_down_genes),
                  length(ZPM_down_genes),
                  length(ZPD_down_genes))
)

deg_counts
library(tidyverse)

deg_counts_long <- deg_counts %>%
  pivot_longer(cols = -Tissue,
               names_to = "Direction",
               values_to = "Count")
deg_counts_long$Tissue <- factor(deg_counts_long$Tissue,
                                 levels = c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD"))
library(ggplot2)
ggplot(deg_counts_long,
       aes(x = Tissue, y = Count, fill = Direction)) +
  geom_bar(stat = "identity",
           position = position_dodge(width = 0.8)) +
  
  geom_text(aes(label = Count),
            position = position_dodge(width = 0.8),
            vjust = -0.4,
            size = 4) +
  
  scale_fill_manual(values = c("Higher_in_Z" = "darkgreen",
                               "Higher_in_G" = "grey")) +
  theme_classic(base_size = 14) +
  labs(title = "Differentially Expressed Genes per Tissue",
       y = "Number of DEGs",
       x = "Tissue") +
  theme(plot.title = element_text(hjust = 0.5))
#Stack barplot
ggplot(deg_counts_long,
       aes(x = Tissue, y = Count, fill = Direction)) +
  
  geom_bar(stat = "identity") +
  
  geom_text(aes(label = Count),
            position = position_stack(vjust = 0.5),
            size = 4,
            color = "white") +
  
  scale_fill_manual(values = c("Higher_in_Z" = "darkgreen",
                               "Higher_in_G" = "grey")) +
  
  theme_classic(base_size = 14) +
  labs(title = "Differentially Expressed Genes per Tissue",
       y = "Number of DEGs",
       x = "Tissue")
ggsave("DEG_stacked_barplot_with_counts.pdf",
       width = 8,
       height = 5,
       dpi = 300)
#Code from claude
library(ggplot2)

# Your data
deg_counts$Net <- deg_counts$Higher_in_Z - deg_counts$Higher_in_G

# Order
deg_counts$Tissue <- factor(deg_counts$Tissue,
                            levels = c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD"))

# Plot
pdf("Genotype_Z_vs_G_dynamics.pdf", width=12, height=8)

ggplot(deg_counts, aes(x = Tissue, y = Net)) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 1) +
  geom_line(group = 1, size = 2, color = "#E74C3C") +
  geom_point(size = 8, aes(color = Net > 0)) +
  geom_text(aes(label = sprintf("%+d", Net)),
            vjust = -1.5, size = 5, fontface = "bold") +
  scale_color_manual(values = c("TRUE" = "#E74C3C", 
                                "FALSE" = "#3498DB"),
                     guide = "none") +
  labs(title = "Genotype Z vs G: Genome-wide Expression Dynamics",
       subtitle = "Positive = Z advantage | Negative = G advantage",
       x = "Developmental Stage",
       y = "Net DEGs (Higher in Z - Higher in G)") +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12)
  ) +
  annotate("text", x = "ZPM", y = 3922,
           label = "Peak activation\nin Z at grain filling",
           vjust = -1, size = 5, color = "#E74C3C", fontface = "bold") +
  annotate("text", x = "ZP", y = -9240,
           label = "G dominates\nat booting",
           vjust = 1.5, size = 5, color = "#3498DB", fontface = "bold")

dev.off()

cat("✓ Dynamics plot saved!\n")

###Check directionality pattern
up_list
down_list
# Get all unique genes across all tissues
all_genes <- unique(c(
  unlist(up_list),
  unlist(down_list)
))

# Create empty matrix
direction_matrix <- matrix(0,
                           nrow = length(all_genes),
                           ncol = length(up_list))

rownames(direction_matrix) <- all_genes
colnames(direction_matrix) <- names(up_list)

# Fill matrix
for (tissue in names(up_list)) {
  direction_matrix[up_list[[tissue]], tissue] <- 1
  direction_matrix[down_list[[tissue]], tissue] <- -1
}
#UP genes
consistent_up <- rownames(direction_matrix)[
  rowSums(direction_matrix == 1) == ncol(direction_matrix)
]
#Down genes
consistent_down <- rownames(direction_matrix)[
  rowSums(direction_matrix == -1) == ncol(direction_matrix)
]
#Genes with both +1 and -1
mixed_pattern <- rownames(direction_matrix)[
  apply(direction_matrix, 1, function(x)
    any(x == 1) & any(x == -1))
]
#Plot
pattern_counts <- c(
  Consistent_Up = length(consistent_up),
  Consistent_Down = length(consistent_down),
  Mixed = length(mixed_pattern)
)

barplot(pattern_counts,
        col = c("red", "blue", "purple"),
        las = 2,
        main = "Directionality Pattern Analysis",
        ylab = "Number of Genes")
###Show percentage instead
pattern_counts_df <- data.frame(
  Pattern = names(pattern_counts),
  Count = pattern_counts
)

pattern_counts_df$Percent <- 
  pattern_counts_df$Count / sum(pattern_counts_df$Count) * 100
pattern_counts_df$Pattern <- factor(pattern_counts_df$Pattern,
                                    levels = c("Consistent_Up",
                                               "Consistent_Down",
                                               "Mixed"))
library(ggplot2)

ggplot(pattern_counts_df,
       aes(x = Pattern, y = Percent, fill = Pattern)) +
  
  geom_bar(stat = "identity", width = 0.7) +
  
  geom_text(aes(label = paste0(round(Percent,1), "%")),
            vjust = -0.4,
            size = 5) +
  
  scale_fill_manual(values = c("Consistent_Up" = "#d73027",
                               "Consistent_Down" = "#4575b4",
                               "Mixed" = "#7b3294")) +
  
  theme_classic(base_size = 15) +
  
  labs(title = "Directionality Pattern Distribution",
       y = "Percentage of Genes",
       x = "") +
  
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))
heatmap(direction_matrix,
        scale = "none",
        Colv = NA,
        Rowv = NA)
ggsave("Directionality_pattern_percentage.pdf",
       width = 7,
       height = 5,
       dpi = 300)
heatmap(direction_matrix,
        scale = "none")
length(rownames(direction_matrix))
head(rownames(direction_matrix))
length(unlist(up_list))
length(unlist(down_list))
