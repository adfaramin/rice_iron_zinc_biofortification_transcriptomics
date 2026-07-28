setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
#######DEG BARPLOTS
#Make a vector of STUDIES
studies <- c("STUDY4","STUDY5","STUDY6","STUDY7","STUDY8")
#Make a dataframe
deg_counts <- data.frame()


for (s in studies) {
  
  up_file <- paste0(s, "/tables/", s, "_up_adjusted_p_0.05_FC_1.5.csv")
  down_file <- paste0(s, "/tables/", s, "_down_adjusted_p_0.05_FC_1.5.csv")
  
  up_genes <- read.csv(up_file)
  down_genes <- read.csv(down_file)
  
  deg_counts <- rbind(deg_counts,
                      data.frame(
                        Study = s,
                        Up = nrow(up_genes),
                        Down = nrow(down_genes)
                      ))
}

deg_counts
#Convert to long format
library(tidyr)

deg_long <- pivot_longer(deg_counts,
                         cols = c("Up","Down"),
                         names_to = "Direction",
                         values_to = "Count")
#Label my studies 
deg_long$Study <- factor(deg_long$Study,
                         levels = c("STUDY4","STUDY5","STUDY6","STUDY7","STUDY8"),
                         labels = c("ZLV","ZRV","ZP","ZPM","ZPD"))
library(ggplot2)
#Make a plot for publication
ggplot(deg_long,
       aes(x = Study,
           y = Count,
           fill = Direction)) +
  
  geom_bar(stat = "identity",
           position = position_dodge(width = 0.8),
           width = 0.7) +
  
  geom_text(aes(label = Count),
            position = position_dodge(width = 0.8),
            vjust = -0.3,
            size = 4) +
  
  scale_fill_manual(values = c("Up" = "#D55E00",
                               "Down" = "#0072B2")) +
  
  labs(x = "",
       y = "Number of DEGs",
       fill = "",
       title = "Differentially Expressed Genes (vs ZSV)") +
  
  theme_classic(base_size = 14) +
  
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "top"
  )
#Save this plot
p <- ggplot(deg_long,
            aes(x = Study,
                y = Count,
                fill = Direction)) +
  geom_bar(stat = "identity",
           position = position_dodge(width = 0.8),
           width = 0.7) +
  geom_text(aes(label = Count),
            position = position_dodge(width = 0.8),
            vjust = -0.3,
            size = 4) +
  scale_fill_manual(values = c("Up" = "#D55E00",
                               "Down" = "#0072B2")) +
  labs(x = "",
       y = "Number of DEGs",
       fill = "",
       title = "Differentially Expressed Genes (vs ZSV)") +
  theme_classic(base_size = 14) +
  theme(axis.text = element_text(color = "black"),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        legend.position = "top")
ggsave("results/DEG_barplot_ZSV_vs_tissues.pdf",
       plot = p,
       width = 8,
       height = 6)

getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
ggsave("results/DEG_barplot_ZSV_vs_tissues.png",
       plot = p,
       width = 8,
       height = 6,
       dpi = 600)
#######################################
#########################################
####Make a UPSET plot
install.packages("UpSetR")
library(UpSetR)
# UpSet for up genes
studies <- c("STUDY4","STUDY5","STUDY6","STUDY7","STUDY8")

up_lists <- list()
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
studies <- c("STUDY4","STUDY5","STUDY6","STUDY7","STUDY8")
for (s in studies) {
  
  file_path <- paste0(s, "/tables/", s, "_up_adjusted_p_0.05_FC_1.5.csv")
  
  data <- read.csv(file_path)
  
  q()
  library(dplyr)
  library(readr)
  library(ComplexUpset)
  library(ggplot2)
  getwd()
  setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
  # Read UP files
  ZLV  <- read_csv("STUDY4/tables/STUDY4_up_adjusted_p_0.05_FC_1.5.csv")
  ZRV  <- read_csv("STUDY5/tables/STUDY5_up_adjusted_p_0.05_FC_1.5.csv")
  ZP   <- read_csv("STUDY6/tables/STUDY6_up_adjusted_p_0.05_FC_1.5.csv")
  ZPM  <- read_csv("STUDY7/tables/STUDY7_up_adjusted_p_0.05_FC_1.5.csv")
  ZPD  <- read_csv("STUDY8/tables/STUDY8_up_adjusted_p_0.05_FC_1.5.csv")
  genes_list <- list(
    ZLV = ZLV$gene_id,
    ZRV = ZRV$gene_id,
    ZP  = ZP$gene_id,
    ZPM = ZPM$gene_id,
    ZPD = ZPD$gene_id
  )
  all_genes <- unique(unlist(genes_list))
  
  up_matrix <- sapply(genes_list, function(x) {
    as.integer(all_genes %in% x)
  })
  
  rownames(up_matrix) <- all_genes
  
  up_df <- as.data.frame(up_matrix)
  library(ComplexUpset)
  library(ggplot2)
  
  p_up <- upset(
    up_df,
    intersect = c("ZLV","ZRV","ZP","ZPM","ZPD"),
    min_size = 50,
    name = "Number of UP genes"
    detach("package:ComplexUpset", unload = TRUE, character.only = TRUE)
    detach("package:ggplot2", unload = TRUE, character.only = TRUE)
    packageVersion("ggplot2")
    packageVersion("ComplexUpset")
    find.package("ggplot2")
    .libPaths()
    dir.create("~/Library/R/4.5/library", recursive = TRUE)
    .libPaths()
    .libPaths(c("~/Library/R/4.5/library",
                .libPaths()))
    .libPaths()
    remove.packages("ggplot2")
    remove.packages("ComplexUpset")
    install.packages("ggplot2", type = "source")
    install.packages("ComplexUpset", type = "source")
    .libPaths()
    file.edit("~/.Renviron")
    
    .libPaths()
    install.packages("ggplot2", type = "source")
    install.packages("ComplexUpset", type = "source")
    library(ggplot2)
    library(ComplexUpset)
    getwd()
    setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
    ZLV <- read.csv("STUDY4/tables/STUDY4_up_adjusted_p_0.05_FC_1.5.csv")
    ZRV <- read.csv("STUDY5/tables/STUDY5_up_adjusted_p_0.05_FC_1.5.csv")
    ZP  <- read.csv("STUDY6/tables/STUDY6_up_adjusted_p_0.05_FC_1.5.csv")
    ZPM <- read.csv("STUDY7/tables/STUDY7_up_adjusted_p_0.05_FC_1.5.csv")
    PD <- read.csv("STUDY8/tables/STUDY8_up_adjusted_p_0.05_FC_1.5.csv")
    genes_list <- list(
      ZLV = ZLV$gene_id,
      ZRV = ZRV$gene_id,
      ZP  = ZP$gene_id,
      ZPM = ZPM$gene_id,
      ZPD = ZPD$gene_id
    )
    all_genes <- unique(unlist(genes_list))
    up_matrix <- sapply(genes_list, function(x) {
      as.integer(all_genes %in% x)
    })
    
    rownames(up_matrix) <- all_genes
    
    up_df <- as.data.frame(up_matrix)
    pdf("upset_plot_enhanced_v1.pdf", width=12, height=8)
    library(UpSetR)
    
    # Your data preparation (keep as is)
    # ...
    
    # CORRECT function call
    library(UpSetR)

p_up <- upset(
  up_df,
  
  # Main settings
  sets = c("ZLV", "ZRV", "ZP", "ZPM", "ZPD"),
  order.by = "freq",
  
  # Appearance
  mb.ratio = c(0.6, 0.4),
  mainbar.y.label = "Intersection Size",
  sets.x.label = "Total UP DEGs per Tissue",
  
  # Colors
  main.bar.color = "#2C3E50",
  sets.bar.color = c("#E74C3C", "#3498DB", "#F39C12", "#E91E63", "#4CAF50"),
  matrix.color = "#34495E",
  
  # Text
  text.scale = c(1.5, 1.5, 1.3, 1.3, 1.8, 1.5),
  point.size = 4,
  line.size = 1,
  
  # Display top intersections
  nintersects = 30,
  
  # Show empty intersections
  empty.intersections = "on"
  
  # NO sets.order - it doesn't exist!
)

p_up
dev.off()
getwd()
library(ComplexUpSet)

pdf("upset_plot_COLORED.pdf", width=14, height=10)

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

########
####Make UpSeT for DOWN DEGs
getwd()
ZLV <- read.csv("STUDY4/tables/STUDY4_down_adjusted_p_0.05_FC_1.5.csv")
ZRV <- read.csv("STUDY5/tables/STUDY5_down_adjusted_p_0.05_FC_1.5.csv")
ZP  <- read.csv("STUDY6/tables/STUDY6_down_adjusted_p_0.05_FC_1.5.csv")
ZPM <- read.csv("STUDY7/tables/STUDY7_down_adjusted_p_0.05_FC_1.5.csv")
PD <- read.csv("STUDY8/tables/STUDY8_down_adjusted_p_0.05_FC_1.5.csv")
genes_list <- list(
  ZLV = ZLV$gene_id,
  ZRV = ZRV$gene_id,
  ZP  = ZP$gene_id,
  ZPM = ZPM$gene_id,
  ZPD = ZPD$gene_id
)
all_genes <- unique(unlist(genes_list))
up_matrix <- sapply(genes_list, function(x) {
  as.integer(all_genes %in% x)
})

rownames(up_matrix) <- all_genes

up_df <- as.data.frame(up_matrix)
library(ComplexUpSet)

pdf("upset_plot_COLORED.pdf", width=14, height=10)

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
getwd()
