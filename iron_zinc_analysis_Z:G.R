#############
####Iron/zinc analysis in Z vs G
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
cat("=== STEP 1: COMBINING ALL GENOTYPE COMPARISON DEGs ===\n\n")

library(dplyr)

# Add tissue and direction labels
ZRV_up$Tissue <- "ZRV"
ZRV_up$Direction <- "UP_in_Z"
ZRV_down$Tissue <- "ZRV"
ZRV_down$Direction <- "DOWN_in_Z"

ZLV_up$Tissue <- "ZLV"
ZLV_up$Direction <- "UP_in_Z"
ZLV_down$Tissue <- "ZLV"
ZLV_down$Direction <- "DOWN_in_Z"

ZSV_up$Tissue <- "ZSV"
ZSV_up$Direction <- "UP_in_Z"
ZSV_down$Tissue <- "ZSV"
ZSV_down$Direction <- "DOWN_in_Z"

ZP_up$Tissue <- "ZP"
ZP_up$Direction <- "UP_in_Z"
ZP_down$Tissue <- "ZP"
ZP_down$Direction <- "DOWN_in_Z"

ZPM_up$Tissue <- "ZPM"
ZPM_up$Direction <- "UP_in_Z"
ZPM_down$Tissue <- "ZPM"
ZPM_down$Direction <- "DOWN_in_Z"

ZPD_up$Tissue <- "ZPD"
ZPD_up$Direction <- "UP_in_Z"
ZPD_down$Tissue <- "ZPD"
ZPD_down$Direction <- "DOWN_in_Z"

# Combine all
all_genotype_DEGs <- rbind(
  ZRV_up, ZRV_down,
  ZLV_up, ZLV_down,
  ZSV_up, ZSV_down,
  ZP_up, ZP_down,
  ZPM_up, ZPM_down,
  ZPD_up, ZPD_down
)
#Keep only common columns
# These are the columns you need
keep_cols <- c("gene_id", "gene_name", "logFC", 
               "logCPM", "PValue", "FDR", 
               "Tissue", "Direction")
library(dplyr)

ZRV_up   <- select(ZRV_up,   all_of(keep_cols))
ZRV_down <- select(ZRV_down, all_of(keep_cols))

ZLV_up   <- select(ZLV_up,   all_of(keep_cols))
ZLV_down <- select(ZLV_down, all_of(keep_cols))

ZSV_up   <- select(ZSV_up,   all_of(keep_cols))
ZSV_down <- select(ZSV_down, all_of(keep_cols))

ZP_up    <- select(ZP_up,    all_of(keep_cols))
ZP_down  <- select(ZP_down,  all_of(keep_cols))

ZPM_up   <- select(ZPM_up,   all_of(keep_cols))
ZPM_down <- select(ZPM_down, all_of(keep_cols))

ZPD_up   <- select(ZPD_up,   all_of(keep_cols))
ZPD_down <- select(ZPD_down, all_of(keep_cols))

#Now combine
# Combine all
all_genotype_DEGs <- rbind(
  ZRV_up, ZRV_down,
  ZLV_up, ZLV_down,
  ZSV_up, ZSV_down,
  ZP_up, ZP_down,
  ZPM_up, ZPM_down,
  ZPD_up, ZPD_down
)
cat("Total DEG instances:", nrow(all_genotype_DEGs), "\n")
cat("Unique genes:", length(unique(all_genotype_DEGs$gene_id)), "\n")
cat("Tissues:", length(unique(all_genotype_DEGs$Tissue)), "\n")

# Summary per tissue
cat("\nDEGs per tissue:\n")
print(table(all_genotype_DEGs$Tissue, all_genotype_DEGs$Direction))
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/Z versus G")
# Save
write.csv(all_genotype_DEGs,
          "ALL_genotype_DEGs_combined.csv",
          row.names = FALSE)

cat("\n✓ Step 1 complete: All DEGs combined\n")
###Get GO annotations
cat("\n=== STEP 2: RETRIEVING GO ANNOTATIONS ===\n\n")

library(biomaRt)

# Connect to Ensembl Plants
cat("Connecting to Ensembl...\n")
mart <- useMart("plants_mart",
                dataset = "osativa_eg_gene",
                host = "https://plants.ensembl.org")

# Get all unique gene IDs
all_genes <- unique(all_genotype_DEGs$gene_id)
cat("Total unique genes to annotate:", length(all_genes), "\n")

# Retrieve GO annotations
cat("Retrieving GO annotations (this may take 3-5 minutes)...\n")
go_all <- getBM(
  attributes = c("ensembl_gene_id", 
                 "go_id", 
                 "name_1006",
                 "namespace_1003"),
  filters = "ensembl_gene_id",
  values = all_genes,
  mart = mart
)

cat("GO annotations retrieved:", nrow(go_annotations), "\n")



# Save
write.csv(go_all,
          "GO_annotations_all_genotype_genes.csv",
          row.names = FALSE)

cat("\n✓ Step 2 complete: GO annotations retrieved\n")
print(head(go_all, 5))
###Search iron zinc genes
keywords <- c("iron", "zinc", "metal",
              "ferritin", "ferric",
              "iron-sulfur", "metallothionein",
              "nicotianamine", "phytosiderophore",
              "siderophore", "chelate")
iron_zinc_go <- go_all[
  grepl(paste(keywords, collapse="|"),
        go_all$name_1006,
        ignore.case=TRUE), ]

cat("Iron/zinc GO terms found:", nrow(iron_zinc_go), "\n")
cat("Unique GO terms:\n")
print(unique(iron_zinc_go$name_1006))
# Get iron/zinc genes
iron_zinc_genes <- unique(iron_zinc_go$ensembl_gene_id)
cat("Iron/zinc genes:", length(iron_zinc_genes), "\n")
# Extract iron/zinc DEGs from genotype comparisons
iron_zinc_DEGs <- all_genotype_DEGs[
  all_genotype_DEGs$gene_id %in% iron_zinc_genes, ]
cat("Iron/zinc DEG instances:", nrow(iron_zinc_DEGs), "\n")

# Distribution
cat("\nDistribution per tissue:\n")
iron_zinc_summary <- iron_zinc_DEGs %>%
  group_by(Tissue, Direction) %>%
  summarise(Count = n(), .groups = "drop")
print(iron_zinc_summary)

# Save
write.csv(iron_zinc_DEGs,
          "iron_zinc_genotype_DEGs.csv",
          row.names = FALSE)
write.csv(iron_zinc_go,
          "iron_zinc_GO_terms.csv",
          row.names = FALSE)

cat("\n✓ Step 3 complete: Iron/zinc genes identified\n")
cat("\n=== STEP 4: PATHWAY CATEGORIZATION ===\n\n")

# Define pathway keywords
pathway_keywords <- list(
  "Metal Binding" = c("metal ion binding", "transition metal ion binding"),
  "Iron Transport" = c("iron ion transport", "ferric iron", "ferrous iron"),
  "Zinc Transport" = c("zinc ion transport", "zinc ion transmembrane"),
  "Iron-Sulfur Cluster" = c("iron-sulfur cluster", "iron-sulphur cluster"),
  "Iron Storage/Binding" = c("ferritin", "iron storage"),
  "Metal Homeostasis" = c("iron ion homeostasis", "zinc ion homeostasis", 
                          "metal ion homeostasis"),
  "Nicotianamine Synthesis" = c("nicotianamine"),
  "General Metal Transport" = c("metal ion transport")
)

# Assign pathways to genes
iron_zinc_pathways <- data.frame()

for(gene in unique(iron_zinc_DEGs$gene_id)) {
  
  # Get GO terms for this gene
  gene_go <- iron_zinc_go[iron_zinc_go$ensembl_gene_id == gene, ]
  
  # Check each pathway
  for(pathway in names(pathway_keywords)) {
    keywords <- pathway_keywords[[pathway]]
    
    # Does this gene have GO terms matching this pathway?
    if(any(grepl(paste(keywords, collapse="|"),
                 gene_go$name_1006, 
                 ignore.case = TRUE))) {
      
      iron_zinc_pathways <- rbind(iron_zinc_pathways,
                                  data.frame(
                                    Gene_ID = gene,
                                    Pathway = pathway
                                  ))
    }
  }
}

cat("Pathway assignments created:", nrow(iron_zinc_pathways), "\n")
cat("Genes assigned to pathways:", 
    length(unique(iron_zinc_pathways$Gene_ID)), "\n")

cat("\nGenes per pathway:\n")
print(table(iron_zinc_pathways$Pathway))

# Merge with DEGs
iron_zinc_DEGs_with_pathway <- merge(
  iron_zinc_DEGs,
  iron_zinc_pathways,
  by.x = "gene_id",
  by.y = "Gene_ID",
  all.x = TRUE
)

# Save
write.csv(iron_zinc_DEGs_with_pathway,
          "iron_zinc_genotype_DEGs_with_pathways.csv",
          row.names = FALSE)

cat("\n✓ Step 4 complete: Pathways assigned\n")
cat("\n=== STEP 5: SUMMARY STATISTICS ===\n\n")

library(tidyr)

# Count per tissue and direction
summary_counts <- iron_zinc_DEGs %>%
  group_by(Tissue, Direction) %>%
  summarise(Count = n(), .groups = "drop")

# Pivot wider
summary_wide <- summary_counts %>%
  pivot_wider(names_from = Direction,
              values_from = Count,
              values_fill = 0)

# Calculate net
summary_wide$Net <- summary_wide$UP_in_Z - summary_wide$DOWN_in_Z

# Order tissues
summary_wide$Tissue <- factor(summary_wide$Tissue,
                              levels = c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD"))

summary_wide <- summary_wide[order(summary_wide$Tissue), ]

cat("Iron/zinc gene counts per tissue:\n")
print(summary_wide)

# Pathway summary
if(nrow(iron_zinc_pathways) > 0) {
  pathway_counts <- iron_zinc_DEGs_with_pathway %>%
    filter(!is.na(Pathway)) %>%
    group_by(Tissue, Pathway, Direction) %>%
    summarise(Count = n(), .groups = "drop")
  
  # Save
  write.csv(pathway_counts,
            "iron_zinc_pathway_summary.csv",
            row.names = FALSE)
  
  cat("\nPathway distribution saved\n")
}

# Save summary
write.csv(summary_wide,
          "iron_zinc_summary_per_tissue.csv",
          row.names = FALSE)

cat("\n✓ Step 5 complete: Summary statistics calculated\n")
cat("\n=== STEP 6: CREATING PLOTS ===\n\n")

library(ggplot2)

# Prepare data for plotting
plot_data <- summary_counts %>%
  mutate(Direction = factor(Direction,
                            levels = c("DOWN_in_Z", "UP_in_Z"),
                            labels = c("Higher in G", "Higher in Z")))

plot_data$Tissue <- factor(plot_data$Tissue,
                           levels = c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD"))

# Plot 1: Bar chart
pdf("PLOT1_iron_zinc_genotype_barplot.pdf", width=12, height=8)

ggplot(plot_data, aes(x = Tissue, y = Count, fill = Direction)) +
  geom_bar(stat = "identity",
           position = "dodge",
           color = "black",
           width = 0.7) +
  geom_text(aes(label = Count),
            position = position_dodge(width = 0.7),
            vjust = -0.5,
            size = 4,
            fontface = "bold") +
  scale_fill_manual(values = c("Higher in G" = "#3498DB",
                               "Higher in Z" = "#E74C3C")) +
  labs(title = "Iron/Zinc Gene Expression Differences Between Genotypes",
       subtitle = "Z = High biofortification | G = Low biofortification",
       x = "Developmental Stage",
       y = "Number of Iron/Zinc DEGs",
       fill = "Expression") +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "top",
    axis.text.x = element_text(face = "bold", size = 12)
  )

dev.off()

cat("✓ Plot 1 saved: PLOT1_iron_zinc_genotype_barplot.pdf\n")
library(ggplot2)

# Calculate net
plot_net <- data.frame(
  Tissue = c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD"),
  Higher_in_Z = c(274, 266, 193, 290, 312, 76),
  Higher_in_G = c(129, 832, 203, 898, 67, 230)
)

plot_net$Net <- plot_net$Higher_in_Z - plot_net$Higher_in_G

plot_net$Tissue <- factor(plot_net$Tissue,
                          levels = c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD"))

# Plot NET difference
pdf("PLOT_iron_zinc_NET_difference.pdf", width=12, height=8)

ggplot(plot_net, aes(x = Tissue, y = Net)) +
  geom_hline(yintercept = 0, linetype = "dashed", size = 1.2) +
  geom_bar(stat = "identity", 
           aes(fill = Net > 0),
           color = "black",
           width = 0.7) +
  geom_text(aes(label = sprintf("%+d", Net)),
            vjust = ifelse(plot_net$Net > 0, -0.5, 1.5),
            size = 5,
            fontface = "bold") +
  scale_fill_manual(values = c("TRUE" = "#E74C3C",   # Z advantage
                               "FALSE" = "#3498DB"),  # G advantage
                    labels = c("G advantage", "Z advantage"),
                    name = "") +
  labs(title = "Net Iron/Zinc Gene Advantage: Z vs G",
       subtitle = "Positive = More genes UP in Z (good variety) | Negative = More genes UP in G",
       x = "Developmental Stage",
       y = "Net Difference (Higher in Z - Higher in G)") +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top",
    axis.text.x = element_text(face = "bold", size = 13)
  ) +
  annotate("text", x = "ZPM", y = 245,
           label = "Z peak activation\nat grain filling",
           size = 5, color = "#E74C3C", fontface = "bold") +
  annotate("text", x = "ZP", y = -608,
           label = "G dominates\nat booting",
           size = 5, color = "#3498DB", fontface = "bold")

dev.off()

cat("✓ Net difference plot saved!\n")

  
 
###Net regulation dynamics
cat("\nCreating dynamics plot...\n")

pdf("PLOT2_iron_zinc_net_dynamics.pdf", width=12, height=8)

ggplot(summary_wide, aes(x = Tissue, y = Net)) +
  geom_hline(yintercept = 0, 
             linetype = "dashed", 
             color = "grey50", 
             size = 1) +
  geom_line(group = 1, color = "#E74C3C", size = 2.5) +
  geom_point(size = 8, color = "#E74C3C", alpha = 0.8) +
  geom_text(aes(label = sprintf("%+d", Net)),
            vjust = ifelse(summary_wide$Net > 0, -1.5, 1.5),
            size = 5,
            fontface = "bold",
            color = ifelse(summary_wide$Net > 0, "#E74C3C", "#3498DB")) +
  labs(title = "Iron/Zinc Gene Regulation Dynamics: Z vs G",
       subtitle = "Net difference = (UP in Z) - (DOWN in Z) | Positive = Z advantage",
       x = "Developmental Stage",
       y = "Net Iron/Zinc Gene Difference") +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    axis.text.x = element_text(face = "bold", size = 13)
  ) +
  scale_y_continuous(breaks = seq(-150, 150, 25))

dev.off()

cat("✓ Plot 2 saved: PLOT2_iron_zinc_net_dynamics.pdf\n")
###ZPM Pathway comparison
cat("\nCreating ZPM pathway comparison...\n")

if(exists("pathway_counts")) {
  
  # Focus on ZPM
  ZPM_pathways <- pathway_counts[pathway_counts$Tissue == "ZPM", ]
  
  cat("ZPM pathway data found:", nrow(ZPM_pathways), "rows\n")
  
  if(nrow(ZPM_pathways) > 0) {
    
    # Check data structure
    cat("Checking data:\n")
    print(head(ZPM_pathways))
    
    # Ensure proper factors
    ZPM_pathways$Direction <- factor(
      ZPM_pathways$Direction,
      levels = c("DOWN_in_Z", "UP_in_Z"),
      labels = c("Higher in G", "Higher in Z")
    )
    
    ZPM_pathways$Pathway <- as.character(ZPM_pathways$Pathway)
    ZPM_pathways$Count <- as.numeric(ZPM_pathways$Count)
    
    # Remove any NA values
    ZPM_pathways <- ZPM_pathways[!is.na(ZPM_pathways$Count), ]
    
    cat("Data cleaned:", nrow(ZPM_pathways), "rows\n")
    
    # Create plot with error handling
    tryCatch({
      
      pdf("PLOT3_ZPM_pathway_comparison.pdf", width=12, height=8)
      
      p <- ggplot(ZPM_pathways, 
                  aes(x = reorder(Pathway, Count), 
                      y = Count, 
                      fill = Direction)) +
        geom_bar(stat = "identity",
                 position = "dodge",
                 color = "black",
                 width = 0.7) +
        geom_text(aes(label = Count),
                  position = position_dodge(width = 0.7),
                  hjust = -0.2,
                  size = 4,
                  fontface = "bold") +
        coord_flip() +
        scale_fill_manual(values = c("Higher in G" = "#3498DB",
                                     "Higher in Z" = "#E74C3C")) +
        labs(title = "Iron/Zinc Pathways at Grain Filling (ZPM)",
             subtitle = "Critical stage for biofortification",
             x = "Pathway",
             y = "Number of Genes",
             fill = "Expression") +
        theme_bw(base_size = 13) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          plot.subtitle = element_text(hjust = 0.5, size = 12),
          legend.position = "top"
        )
      
      print(p)
      dev.off()
      
      cat("✓ Plot 3 saved successfully: PLOT3_ZPM_pathway_comparison.pdf\n")
      
    }, error = function(e) {
      dev.off()  # Close PDF device if error
      cat("ERROR creating plot:", e$message, "\n")
      cat("Trying PNG instead...\n")
      
      # Try PNG as backup
      png("PLOT3_ZPM_pathway_comparison.png", 
          width=1800, height=1200, res=150)
      
      print(p)
      dev.off()
      
      cat("✓ PNG saved instead: PLOT3_ZPM_pathway_comparison.png\n")
    })
    
  } else {
    cat("No ZPM pathway data found!\n")
  }
  
} else {
  cat("pathway_counts object does not exist!\n")
  cat("Make sure Step 4 (pathway categorization) completed successfully.\n")
}
cat("\nCreating ZPM top genes table...\n")

library(gridExtra)
library(grid)


# Get ZPM genes
ZPM_iron_zinc <- iron_zinc_DEGs[iron_zinc_DEGs$Tissue == "ZPM", ]

# Sort by logFC
ZPM_iron_zinc <- ZPM_iron_zinc[order(-ZPM_iron_zinc$logFC), ]

# Top 20
ZPM_top20 <- head(ZPM_iron_zinc, 20)

# Create display table
display_table <- ZPM_top20[, c("gene_id", "gene_name", "logFC", "FDR")]
display_table$gene_name[is.na(display_table$gene_name)] <- "Unknown"
display_table$gene_name[display_table$gene_name == ""] <- "Unknown"
display_table$logFC <- round(display_table$logFC, 2)
display_table$FDR <- format(display_table$FDR, scientific = TRUE, digits = 2)

colnames(display_table) <- c("Gene ID", "Gene Name", "log2FC", "FDR")

# Load required packages
library(gridExtra)
library(grid)

# Now create the table
png("PLOT5_ZPM_top20_iron_zinc_genes.png", 
    width=2200, height=1800, res=150)

grid.table(display_table,
           rows = NULL,
           theme = ttheme_default(
             base_size = 11,
             core = list(
               fg_params = list(hjust = 0, x = 0.05),
               bg_params = list(fill = c("white", "grey95"))
             ),
             colhead = list(
               fg_params = list(fontface = "bold", col = "white"),
               bg_params = list(fill = "#34495E")
             )
           ))

grid.text("Top 20 Iron/Zinc Genes Higher in Z at Grain Filling",
          y = 0.97,
          gp = gpar(fontsize = 16, fontface = "bold"))

grid.text("These genes explain superior biofortification capacity",
          y = 0.94,
          gp = gpar(fontsize = 12, col = "grey40"))

dev.off()

cat("✓ Plot 5 saved: PLOT5_ZPM_top20_iron_zinc_genes.png\n")
##Save all iron/zinc genes in ZPM
cat("Saving ZPM iron/zinc genes...\n")

# Get ZPM genes
ZPM_iron_zinc <- iron_zinc_DEGs[iron_zinc_DEGs$Tissue == "ZPM", ]

cat("Total ZPM iron/zinc genes:", nrow(ZPM_iron_zinc), "\n")
cat("  Higher in Z:", sum(ZPM_iron_zinc$Direction == "UP_in_Z"), "\n")
cat("  Higher in G:", sum(ZPM_iron_zinc$Direction == "DOWN_in_Z"), "\n\n")

# Sort by logFC (highest first)
ZPM_iron_zinc <- ZPM_iron_zinc[order(-ZPM_iron_zinc$logFC), ]

# Save complete list
write.csv(ZPM_iron_zinc,
          "All_ZPM_iron_zinc_genes.csv",
          row.names = FALSE)

cat("✓ All ZPM genes saved: ZPM_iron_zinc_genes_ALL.csv\n")

# Also save separate lists
ZPM_higher_in_Z <- ZPM_iron_zinc[ZPM_iron_zinc$Direction == "UP_in_Z", ]
ZPM_higher_in_G <- ZPM_iron_zinc[ZPM_iron_zinc$Direction == "DOWN_in_Z", ]

write.csv(ZPM_higher_in_Z,
          "ZPM_iron_zinc_HIGHER_in_Z.csv",
          row.names = FALSE)

write.csv(ZPM_higher_in_G,
          "ZPM_iron_zinc_HIGHER_in_G.csv",
          row.names = FALSE)

cat("✓ Genes higher in Z saved: ZPM_iron_zinc_HIGHER_in_Z.csv\n")
cat("✓ Genes higher in G saved: ZPM_iron_zinc_HIGHER_in_G.csv\n\n")

# Show top 10 from each direction
cat("=== TOP 10 GENES HIGHER IN Z (Biofortification candidates) ===\n")
print(ZPM_higher_in_Z[1:min(10, nrow(ZPM_higher_in_Z)), 
                      c("gene_id", "gene_name", "logFC", "FDR")])

cat("\n=== TOP 10 GENES HIGHER IN G ===\n")
print(head(ZPM_higher_in_G[, c("gene_id", "gene_name", "logFC", "FDR")], 10))

cat("\n✓ ZPM iron/zinc genes saved in 3 files!\n")
###Heatmap of top iron/zinc genes across tissues
cat("\nCreating heatmap of top genes...\n")

library(pheatmap)

# Get top 50 iron/zinc genes by absolute logFC
top_genes <- iron_zinc_DEGs %>%
  group_by(gene_id) %>%
  summarise(max_abs_logFC = max(abs(logFC)),
            gene_name = first(gene_name),
            .groups = "drop") %>%
  arrange(desc(max_abs_logFC)) %>%
  head(50)

# Create matrix
heatmap_matrix <- matrix(0,
                         nrow = nrow(top_genes),
                         ncol = 6)

rownames(heatmap_matrix) <- ifelse(
  !is.na(top_genes$gene_name) & top_genes$gene_name != "",
  paste0(top_genes$gene_name, " (", top_genes$gene_id, ")"),
  top_genes$gene_id
)

colnames(heatmap_matrix) <- c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD")

# Fill matrix
for(i in 1:nrow(top_genes)) {
  gene <- top_genes$gene_id[i]
  gene_data <- iron_zinc_DEGs[iron_zinc_DEGs$gene_id == gene, ]
  
  for(tissue in c("ZRV","ZSV","ZLV","ZP","ZPM","ZPD")) {
    tissue_data <- gene_data[gene_data$Tissue == tissue, ]
    if(nrow(tissue_data) > 0) {
      heatmap_matrix[i, tissue] <- tissue_data$logFC[1]
    }
  }
}

# Plot
pdf("PLOT4_top50_iron_zinc_heatmap.pdf", width=10, height=16)

pheatmap(heatmap_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("#3498DB", "white", "#E74C3C"))(100),
         breaks = seq(-5, 5, length.out = 101),
         show_rownames = TRUE,
         fontsize_row = 7,
         fontsize_col = 12,
         cellheight = 10,
         main = "Top 50 Iron/Zinc Genes: Z vs G\n(Positive = Higher in Z)",
         angle_col = 0)

dev.off()

cat("✓ Plot 4 saved: PLOT4_top50_iron_zinc_heatmap.pdf\n")
####
# Redraw with ZPM emphasis
pdf("PLOT4_top50_IMPROVED.pdf", width=11, height=16)

pheatmap(heatmap_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         color = colorRampPalette(c("#3498DB", "white", "#E74C3C"))(100),
         breaks = seq(-5, 5, length.out = 101),
         show_rownames = TRUE,
         fontsize_row = 7,
         fontsize_col = 12,
         cellheight = 10,
         main = "Top 50 Iron/Zinc Genes: Z vs G\n(Positive = Higher in Z)",
         angle_col = 0,
         # Emphasize ZPM with annotation
         annotation_col = data.frame(
           Stage = c("Vegetative", "Vegetative", "Vegetative", 
                     "Reproductive", "Grain_Filling", "Grain_Filling"),
           row.names = c("ZRV", "ZSV", "ZLV", "ZP", "ZPM", "ZPD")
         ),
         annotation_colors = list(
           Stage = c(Vegetative = "lightgray",
                     Reproductive = "lightyellow",
                     Grain_Filling = "lightgreen")
         ))

dev.off()
# Using base graphics after pheatmap
pdf("PLOT4_top50_WITH_ARROW.pdf", width=11, height=16)

p <- pheatmap(heatmap_matrix,
              cluster_rows = TRUE,
              cluster_cols = FALSE,
              color = colorRampPalette(c("#3498DB", "white", "#E74C3C"))(100),
              breaks = seq(-5, 5, length.out = 101),
              show_rownames = TRUE,
              fontsize_row = 7,
              fontsize_col = 12,
              cellheight = 10,
              main = "Top 50 Iron/Zinc Genes: Z vs G",
              angle_col = 0,
              silent = TRUE)

# Add text annotation
grid::grid.text("← Key stage", 
                x = 0.75, y = 0.95,
                gp = grid::gpar(fontsize = 12, fontface = "bold", col = "red"))

dev.off()

  
  

  
cat("=== EXTRACTING IRON TRANSPORTER GENES FROM ZPM ===\n\n")

# Get ZPM genes with pathway annotation
ZPM_with_pathways <- iron_zinc_DEGs_with_pathway[
  iron_zinc_DEGs_with_pathway$Tissue == "ZPM", ]

# Filter for Iron Transport pathway
iron_transporters_ZPM <- ZPM_with_pathways[
  ZPM_with_pathways$Pathway == "Iron Transport", ]

# Sort by logFC (highest first)
iron_transporters_ZPM <- iron_transporters_ZPM[
  order(-iron_transporters_ZPM$logFC), ]

cat("Iron transporter genes at ZPM:", nrow(iron_transporters_ZPM), "\n\n")

# Display with gene names and logFC
cat("=== IRON TRANSPORTER GENES (Higher in Z) ===\n")
higher_in_Z <- iron_transporters_ZPM[
  iron_transporters_ZPM$Direction == "UP_in_Z", ]

if(nrow(higher_in_Z) > 0) {
  for(i in 1:nrow(higher_in_Z)) {
    cat(sprintf("%d. %s\n",
                i,
                higher_in_Z$gene_id[i]))
    cat(sprintf("   Gene Name: %s\n",
                ifelse(is.na(higher_in_Z$gene_name[i]) | 
                         higher_in_Z$gene_name[i] == "",
                       "Unknown", 
                       higher_in_Z$gene_name[i])))
    cat(sprintf("   log2FC: %.3f\n", higher_in_Z$logFC[i]))
    cat(sprintf("   FDR: %.2e\n", higher_in_Z$FDR[i]))
    cat(sprintf("   logCPM: %.2f\n\n", higher_in_Z$logCPM[i]))
  }
} else {
  cat("No iron transporters higher in Z\n")
}

cat("\n=== IRON TRANSPORTER GENES (Higher in G) ===\n")
higher_in_G <- iron_transporters_ZPM[
  iron_transporters_ZPM$Direction == "DOWN_in_Z", ]

if(nrow(higher_in_G) > 0) {
  for(i in 1:nrow(higher_in_G)) {
    cat(sprintf("%d. %s\n",
                i,
                higher_in_G$gene_id[i]))
    cat(sprintf("   Gene Name: %s\n",
                ifelse(is.na(higher_in_G$gene_name[i]) | 
                         higher_in_G$gene_name[i] == "",
                       "Unknown", 
                       higher_in_G$gene_name[i])))
    cat(sprintf("   log2FC: %.3f\n", higher_in_G$logFC[i]))
    cat(sprintf("   FDR: %.2e\n\n", higher_in_G$FDR[i]))
  }
} else {
  cat("No iron transporters higher in G\n")
}

# Save to file
write.csv(iron_transporters_ZPM,
          "ZPM_IRON_TRANSPORTERS_complete.csv",
          row.names = FALSE)

cat("\n✓ Iron transporter genes saved: ZPM_IRON_TRANSPORTERS_complete.csv\n")

####Create table of all pathway genes with logfc
cat("\n=== CREATING COMPLETE PATHWAY GENE TABLE ===\n\n")

# Get all ZPM pathway genes
all_pathways <- c("Iron Transport", "Zinc Transport", "Iron-Sulfur Cluster",
                  "Metal Binding", "Iron Storage/Binding", 
                  "Metal Homeostasis", "Nicotianamine Synthesis",
                  "General Metal Transport")

pathway_gene_list <- data.frame()

for(pathway in all_pathways) {
  
  pathway_genes <- ZPM_with_pathways[
    ZPM_with_pathways$Pathway == pathway, ]
  
  if(nrow(pathway_genes) > 0) {
    
    # Sort by logFC
    pathway_genes <- pathway_genes[order(-pathway_genes$logFC), ]
    
    # Select key columns
    pathway_subset <- pathway_genes[, c("gene_id", "gene_name", 
                                        "logFC", "FDR", 
                                        "Direction", "Pathway")]
    
    pathway_gene_list <- rbind(pathway_gene_list, pathway_subset)
  }
}

# Save complete list
write.csv(pathway_gene_list,
          "ZPM_ALL_PATHWAY_GENES_with_logFC.csv",
          row.names = FALSE)

cat("✓ Complete pathway gene list saved\n")
cat("  Total genes:", nrow(pathway_gene_list), "\n")

# Print summary
cat("\n=== SUMMARY BY PATHWAY ===\n")
for(pathway in all_pathways) {
  pathway_data <- pathway_gene_list[pathway_gene_list$Pathway == pathway, ]
  if(nrow(pathway_data) > 0) {
    cat(sprintf("\n%s (%d genes):\n", pathway, nrow(pathway_data)))
    cat("  Higher in Z:", 
        sum(pathway_data$Direction == "UP_in_Z"), "\n")
    cat("  Higher in G:", 
        sum(pathway_data$Direction == "DOWN_in_Z"), "\n")
  }
}
library(gridExtra)
library(grid)

cat("\n=== CREATING IRON TRANSPORTER TABLE ===\n")

# Prepare display table
if(nrow(iron_transporters_ZPM) > 0) {
  
  display_iron <- iron_transporters_ZPM[, c("gene_id", "gene_name", 
                                            "logFC", "FDR", "Direction")]
  
  # Clean up
  display_iron$gene_name[is.na(display_iron$gene_name)] <- "Unknown"
  display_iron$gene_name[display_iron$gene_name == ""] <- "Unknown"
  display_iron$logFC <- round(display_iron$logFC, 2)
  display_iron$FDR <- format(display_iron$FDR, scientific = TRUE, digits = 2)
  
  # Rename columns
  colnames(display_iron) <- c("Gene ID", "Gene Name", "log2FC", 
                              "FDR", "Expression")
  
  # Create table
  png("TABLE_ZPM_iron_transporters.png", 
      width=2000, height=800, res=150)
  
  table_grob <- tableGrob(
    display_iron,
    rows = NULL,
    theme = ttheme_default(
      base_size = 11,
      core = list(
        fg_params = list(hjust = 0, x = 0.05),
        bg_params = list(fill = c("white", "grey95"))
      ),
      colhead = list(
        fg_params = list(fontface = "bold", col = "white"),
        bg_params = list(fill = "#34495E")
      )
    )
  )
  
  grid.newpage()
  grid.draw(table_grob)
  
  grid.text("Iron Transporter Genes at ZPM (Grain Filling)",
            x = 0.5, y = 0.95,
            gp = gpar(fontsize = 16, fontface = "bold"))
  
  grid.text(paste0("Total: ", nrow(display_iron), " genes | ",
                   "Higher in Z: ", sum(display_iron$Expression == "UP_in_Z")),
            x = 0.5, y = 0.90,
            gp = gpar(fontsize = 12, col = "grey40"))
  
  dev.off()
  
  cat("✓ Iron transporter table saved: TABLE_ZPM_iron_transporters.png\n")
}
