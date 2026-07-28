######
######
#load all deg file of G
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
all_degs_G <- read.csv("results2/ALL_DEGs_combinedG2.csv", stringsAsFactors = FALSE)
# STEP 2: LOAD TIER 1 CORE TRANSPORTERS
# ============================================================================

cat("=== STEP 2: LOADING CORE Fe/Zn TRANSPORTERS ===\n\n")

# Define Tier 1 core transporters (from your uploaded list)
tier1_transporters <- data.frame(
  gene_id = c(
    # YSL family (18 genes)
    "Os01g0238700", "Os02g0649900", "Os05g0251900", "Os05g0252000",
    "Os04g0390600", "Os04g0390500", "Os02g0116300", "Os02g0116400",
    "Os04g0542200", "Os04g0674600", "Os04g0524900", "Os04g0524600",
    "Os04g0524500", "Os02g0633300", "Os02g0650300", "Os04g0542800",
    "Os08g0280300", "Os01g0829900",
    
    # ZIP/IRT family (16 genes)
    "Os01g0972200", "Os03g0411800", "Os04g0613000", "Os08g0207500",
    "Os05g0472700", "Os05g0164800", "Os05g0198400", "Os07g0232800",
    "Os05g0472400", "Os06g0566300", "Os05g0316100", "Os02g0196000",
    "Os08g0467400", "Os08g0100200", "Os03g0667500", "Os03g0667300",
    
    # NRAMP family (7 genes)
    "Os07g0257200", "Os03g0208500", "Os01g0733001", "Os02g0131800",
    "Os03g0290900", "Os01g0503400", "Os12g0581600",
    
    # HMA family (9 genes)
    "Os06g0690700", "Os06g0700700", "Os07g0232900", "Os02g0196600",
    "Os04g0556000", "Os02g0172600", "Os07g0232400", "Os06g0701100",
    "Os03g0178100",
    
    # VIT family (2 genes)
    "Os04g0463400", "Os09g0396900",
    
    # NAS family (3 genes)
    "Os03g0307300", "Os03g0307200", "Os07g0689700",
    
    # ZIFL family (13 genes)
    "Os01g0268100", "Os01g0279400", "Os07g0180700", "Os11g0134900",
    "Os11g0135000", "Os11g0135300", "Os11g0135900", "Os11g0136400",
    "Os12g0132500", "Os12g0132800", "Os12g0133000", "Os12g0133100",
    "Os12g0133300",
    
    # FRO family (8 genes)
    "Os12g0160100", "Os03g0241301", "Os08g0157500", "Os02g0189900",
    "Os03g0158500", "Os10g0493100", "Os12g0177500", "Os07g0409900",
    
    # FRDL family (4 genes)
    "Os03g0216700", "Os10g0206800", "Os02g0833100", "Os01g0919100",
    
    # MTP/CDF family (4 genes)
    "Os01g0974100", "Os02g0832700", "Os05g0118300", "Os01g0130000",
    
    # TOM/NAAT (4 genes)
    "Os02g0306401", "Os02g0302700", "Os06g0345200", "Os11g0552000",
    
    # DMAS (1 gene)
    "Os03g0307400",
    
    # IREG/FPN (2 genes)
    "Os03g0327900", "Os05g0427400",
    
    # OPT (2 genes)
    "Os04g0659100", "Os01g0166600",
    
    # ABC (1 gene)
    "Os06g0128300",
    
    # Ferritin (2 genes)
    "Os11g0106900", "Os11g0107100"
  ),
  
  Family = c(
    rep("YSL", 18),
    rep("ZIP/IRT", 16),
    rep("NRAMP", 7),
    rep("HMA", 9),
    rep("VIT", 2),
    rep("NAS", 3),
    rep("ZIFL", 13),
    rep("FRO", 8),
    rep("FRDL", 4),
    rep("MTP/CDF", 4),
    rep("TOM/NAAT", 4),
    rep("DMAS", 1),
    rep("IREG/FPN", 2),
    rep("OPT", 2),
    rep("ABC", 1),
    rep("Ferritin", 2)
  ),
  
  stringsAsFactors = FALSE
)

cat("Core Fe/Zn transporters defined:", nrow(tier1_transporters), "genes\n")
cat("Families:", length(unique(tier1_transporters$Family)), "\n\n")
getwd()
# Save
write.csv(tier1_transporters,
          "main3/Core_FeZn_Transporters_Reference.csv",
          row.names = FALSE)
# STEP 3: EXTRACT TRANSPORTERS FROM DEG DATA
# ============================================================================

cat("=== STEP 3: EXTRACTING TRANSPORTERS FROM DEG DATA ===\n\n")

# Find transporters in DEG data
transporters_degs <- all_degs_G %>%
  dplyr::filter(gene_id %in% tier1_transporters$gene_id) %>%
  dplyr::left_join(tier1_transporters, by = "gene_id")

cat("Transporters found in DEGs:\n")
cat("  Total entries:", nrow(transporters_degs), "\n")
cat("  Unique genes:", length(unique(transporters_degs$gene_id)), "\n")
cat("  Coverage:", round(length(unique(transporters_degs$gene_id))/nrow(tier1_transporters)*100, 1), "%\n\n")

# Save
write.csv(transporters_degs,
          "main3/FeZn_Transporters_in_G_DEGs_AllTissues.csv",
          row.names = FALSE)

cat("✓ Saved: FeZn_Transporters_in_g_DEGs_AllTissues.csv\n\n")
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/main3")
  
# STEP 4: TISSUE-WISE SUMMARY
# ============================================================================

cat("=== STEP 4: TISSUE-WISE SUMMARY ===\n\n")

tissue_summary <- transporters_degs %>%
  dplyr::group_by(Tissue, Direction) %>%
  dplyr::summarise(
    Count = n(),
    Unique_genes = n_distinct(gene_id),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Tissue, Direction)

print(tissue_summary)
cat("\n")

write.csv(tissue_summary,
          "Transporter_Tissue_Summary.csv",
          row.names = FALSE)
# ============================================================================
# STEP 5: FAMILY-WISE ANALYSIS
# ============================================================================

cat("=== STEP 5: FAMILY-WISE ANALYSIS ===\n\n")

family_summary <- transporters_degs %>%
  dplyr::group_by(Family, Tissue, Direction) %>%
  dplyr::summarise(
    Count = n(),
    Unique_genes = n_distinct(gene_id),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(Unique_genes))

cat("Top 20 family-tissue combinations:\n")
print(head(family_summary, 20))
cat("\n")

write.csv(family_summary,
          "Transporter_Family_Tissue_Summary.csv",
          row.names = FALSE)
# ============================================================================
# STEP 6: CREATE HEATMAP DATA
# ============================================================================

cat("=== STEP 6: CREATING HEATMAP DATA ===\n\n")

# Get average logFC for each gene in each tissue
heatmap_data <- transporters_degs %>%
  dplyr::group_by(gene_id, Tissue) %>%
  dplyr::summarise(
    logFC = mean(logFC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(names_from = Tissue, 
                     values_from = logFC,
                     values_fill = 0)

# Convert to matrix
heatmap_matrix <- as.matrix(heatmap_data[, -1])
rownames(heatmap_matrix) <- heatmap_data$gene_id

# Order tissues
tissue_order <- c("GRV", "GLV", "GP", "GPM", "GPD")
heatmap_matrix <- heatmap_matrix[, tissue_order]

cat("Heatmap matrix created:\n")
cat("  Genes:", nrow(heatmap_matrix), "\n")
cat("  Tissues:", ncol(heatmap_matrix), "\n\n")

# Add family annotation
gene_annotation <- tier1_transporters %>%
  dplyr::filter(gene_id %in% rownames(heatmap_matrix)) %>%
  dplyr::select(gene_id, Family)

# Match order
gene_annotation <- gene_annotation[match(rownames(heatmap_matrix), 
                                         gene_annotation$gene_id), ]

annot_row <- data.frame(
  Family = gene_annotation$Family,
  row.names = rownames(heatmap_matrix)
)

# ============================================================================
# STEP 7: GENERATE HEATMAP
# ============================================================================

cat("=== STEP 7: GENERATING HEATMAP ===\n\n")

pdf("HEATMAP_FeZn_Transporters_AllTissues_inG.pdf", width = 10, height = 16)

pheatmap(heatmap_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         annotation_row = annot_row,
         color = colorRampPalette(c("#0D47A1", "white", "#C62828"))(100),
         breaks = seq(-12, 12, length.out = 101),
         border_color = NA,
         fontsize = 8,
         fontsize_row = 6,
         main = "Fe/Zn Transporters Across Development (Genotype G)",
         angle_col = "0")

dev.off()

cat("✓ Saved: HEATMAP_FeZn_Transporters_AllTissues.pdf\n\n")
# STEP 8: BAR PLOT - TISSUE COMPARISON
# ============================================================================

cat("=== STEP 8: CREATING BAR PLOTS ===\n\n")

# Prepare data
plot_data <- tissue_summary %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Direction = factor(Direction, levels = c("Up", "Down"))
  )

pdf("BARPLOT_Transporters_Across_Tissues_inG.pdf", width = 10, height = 6)

p <- ggplot(plot_data, 
            aes(x = Tissue, y = Unique_genes, fill = Direction)) +
  
  geom_bar(stat = "identity", position = "dodge",
           color = "black", linewidth = 0.4, width = 0.7) +
  
  geom_text(aes(label = Unique_genes),
            position = position_dodge(width = 0.7),
            vjust = -0.3, size = 4, fontface = "bold") +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#757575"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_x_discrete(labels = c("ZRV" = "Root", "ZLV" = "Leaf",
                              "ZP" = "Booting", "ZPM" = "Grain Filling",
                              "ZPD" = "Dough")) +
  
  labs(
    title = "Fe/Zn Transporters Across Development (Genotype G)",
    subtitle = paste0(length(unique(transporters_degs$gene_id)), 
                      " unique transporter genes identified"),
    x = "Developmental Stage",
    y = "Number of Unique Transporter Genes",
    fill = "Regulation"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    axis.text.x = element_text(face = "bold", size = 11),
    legend.position = "top",
    panel.grid.major.x = element_blank()
  )

print(p)
dev.off()

cat("✓ Saved: BARPLOT_Transporters_Across_Tissues.pdf\n\n")
# ============================================================================
# STEP 9: CRITICAL GENES ANALYSIS
# ============================================================================

cat("=== STEP 9: CRITICAL GENES FOR GRAIN LOADING ===\n\n")

critical_genes <- c(
  "Os02g0650300",  # YSL15 - GRAIN LOADING
  "Os04g0542800",  # YSL16 - GRAIN LOADING
  "Os03g0290900",  # NRAMP5 - Fe UPTAKE
  "Os06g0700700",  # HMA2 - Zn TRANSLOCATION
  "Os03g0307300",  # NAS1 - NA SYNTHESIS
  "Os04g0463400",  # VIT1 - Fe STORAGE
  "Os09g0396900"   # VIT2 - Fe STORAGE
)

critical_data <- transporters_degs %>%
  dplyr::filter(gene_id %in% critical_genes)

cat("Critical genes found:", length(unique(critical_data$gene_id)), "/ 7\n\n")

if(nrow(critical_data) > 0) {
  cat("Critical gene expression:\n")
  print(critical_data[, c("gene_id", "Tissue", "Direction", "logFC", "PValue", "Family")])
  cat("\n")
  
  write.csv(critical_data,
            "Critical_Genes_GrainLoading_inG.csv",
            row.names = FALSE)
  
  cat("✓ Saved: Critical_Genes_GrainLoading.csv\n\n")
}
# ============================================================================
# STEP 10: GRAIN FILLING SPECIFIC ANALYSIS
# ============================================================================

cat("=== STEP 10: GRAIN FILLING (GPM) SPECIFIC ANALYSIS ===\n\n")

gpm_transporters <- transporters_degs %>%
  dplyr::filter(Tissue == "GPM") %>%
  dplyr::arrange(Family, desc(abs(logFC)))

cat("Transporters at grain filling (GPM):\n")
cat("  Total:", nrow(gpm_transporters), "\n")
cat("  Unique genes:", length(unique(gpm_transporters$gene_id)), "\n")
cat("  UP:", sum(gpm_transporters$Direction == "Up"), "\n")
cat("  DOWN:", sum(gpm_transporters$Direction == "Down"), "\n\n")

cat("Top 20 transporters at GPM:\n")
print(head(gpm_transporters[, c("gene_id", "Family", "Direction", "logFC", "PValue")], 20))
cat("\n")

write.csv(gpm_transporters,
          "Transporters_GPM_GrainFilling.csv",
          row.names = FALSE)

cat("✓ Saved: Transporters_GPM_GrainFilling.csv\n\n")


# ============================================================================
# PUBLICATION-QUALITY PLOTS FOR GENOTYPE G
# Creating all 5 figures for manuscript
# ============================================================================

cat("=================================================================\n")
cat("CREATING PUBLICATION-QUALITY PLOTS - GENOTYPE G\n")
cat("=================================================================\n\n")

library(dplyr)
library(ggplot2)
library(tidyr)
library(pheatmap)
library(RColorBrewer)
library(scales)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main3")

# Load data
transporters_G <- read.csv("FeZn_Transporters_in_G_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

tier1_transporters <- read.csv("Core_FeZn_Transporters_Reference.csv",
                               stringsAsFactors = FALSE)

cat("Data loaded successfully\n")
cat("Total transporter entries:", nrow(transporters_G), "\n")
cat("Unique genes:", length(unique(transporters_G$gene_id)), "\n\n")

# ============================================================================
# COLORS
# ============================================================================

family_colors <- c(
  "YSL" = "#E41A1C", "ZIP/IRT" = "#377EB8", "NRAMP" = "#4DAF4A",
  "HMA" = "#FF7F00", "VIT" = "#984EA3", "NAS" = "#A65628",
  "ZIFL" = "#F781BF", "FRO" = "#999999", "FRDL" = "#66C2A5",
  "MTP/CDF" = "#FC8D62", "TOM/NAAT" = "#8DA0CB", "DMAS" = "#E78AC3",
  "IREG/FPN" = "#A6D854", "OPT" = "#FFD92F", "ABC" = "#E5C494",
  "Ferritin" = "#B3B3B3"
)

# ============================================================================
# PLOT G1: FAMILY TRAJECTORIES
# ============================================================================

cat("Creating PLOT G1: Family Trajectories...\n")

top_families <- c("YSL", "ZIP/IRT", "NRAMP", "HMA", "NAS", "VIT")

plotG1_data <- transporters_G %>%
  dplyr::filter(Family %in% top_families) %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Family = factor(Family, levels = top_families),
    Stage_num = as.numeric(Tissue)
  )

pdf("PLOT_G1_Family_Trajectories.pdf", width = 10, height = 6)

pg1 <- ggplot(plotG1_data, 
              aes(x = Stage_num, y = Mean_logFC, color = Family, group = Family)) +
  
  geom_line(linewidth = 2, alpha = 0.9) +
  geom_point(size = 5.5, shape = 21, fill = "white", stroke = 2.2) +
  
  geom_hline(yintercept = 0, linetype = "dashed", 
             color = "gray20", linewidth = 0.7) +
  
  scale_color_manual(values = family_colors[top_families],
                     name = "Transporter\nfamily") +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Booting", "Grain\nfilling", "Dough"),
    expand = c(0.03, 0.03)
  ) +
  
  scale_y_continuous(breaks = seq(-10, 15, 5), limits = c(-11, 16)) +
  
  labs(
    x = NULL,
    y = expression(bold("Mean log"[2]*" fold change"))
  ) +
  
  theme_classic(base_size = 16) +
  theme(
    axis.text = element_text(color = "black", size = 15, face = "bold"),
    axis.text.x = element_text(margin = margin(t = 5)),
    axis.title.y = element_text(face = "bold", size = 17, margin = margin(r = 12)),
    axis.line = element_line(linewidth = 1.1, color = "black"),
    axis.ticks = element_line(linewidth = 1, color = "black"),
    axis.ticks.length = unit(0.25, "cm"),
    
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 1.1),
    legend.title = element_text(face = "bold", size = 15),
    legend.text = element_text(size = 14, face = "bold"),
    legend.key.size = unit(1, "cm"),
    legend.spacing.y = unit(0.35, "cm"),
    legend.margin = margin(8, 8, 8, 12),
    
    panel.grid.major.y = element_line(color = "gray87", linewidth = 0.5),
    panel.grid.major.x = element_blank(),
    plot.margin = margin(15, 20, 10, 15)
  ) +
  
  guides(color = guide_legend(override.aes = list(size = 6.5, stroke = 2.5)))

print(pg1)
dev.off()
# ============================================================================


# ============================================================================
# PUBLICATION-QUALITY FIGURES - GENOTYPE G (LOW BIOFORTIFICATION)
# Complete set of publication-ready plots
# ============================================================================

cat("=================================================================\n")
cat("CREATING PUBLICATION-QUALITY FIGURES - GENOTYPE G\n")
cat("=================================================================\n\n")

library(dplyr)
library(ggplot2)
library(tidyr)
library(pheatmap)
library(RColorBrewer)
library(scales)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main3")

# Load data
transporters_G <- read.csv("FeZn_Transporters_in_G_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

cat("Data loaded successfully\n")
cat("Total transporter entries:", nrow(transporters_G), "\n")
cat("Unique genes:", length(unique(transporters_G$gene_id)), "\n\n")

# Professional color palette
family_colors <- c(
  "YSL" = "#E41A1C",
  "ZIP/IRT" = "#377EB8",
  "NRAMP" = "#4DAF4A",
  "HMA" = "#FF7F00",
  "NAS" = "#A65628",
  "VIT" = "#984EA3"
)

all_family_colors <- c(
  "YSL" = "#E41A1C", "ZIP/IRT" = "#377EB8", "NRAMP" = "#4DAF4A",
  "HMA" = "#FF7F00", "VIT" = "#984EA3", "NAS" = "#A65628",
  "ZIFL" = "#F781BF", "FRO" = "#999999", "FRDL" = "#66C2A5",
  "MTP/CDF" = "#FC8D62", "TOM/NAAT" = "#8DA0CB", "DMAS" = "#E78AC3",
  "IREG/FPN" = "#A6D854", "OPT" = "#FFD92F", "ABC" = "#E5C494",
  "Ferritin" = "#B3B3B3"
)

# ============================================================================
# FIGURE G1: MAIN TEXT - FAMILY TRAJECTORIES
# ============================================================================

cat("Creating FIGURE G1: Main Text Trajectories...\n")

top_families <- c("YSL", "ZIP/IRT", "NRAMP", "HMA", "NAS", "VIT")

figG1_data <- transporters_G %>%
  dplyr::filter(Family %in% top_families) %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    SE = sd(logFC, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Family = factor(Family, levels = top_families),
    Stage_num = as.numeric(Tissue)
  )

pdf("FIGURE_G1_MainText_Trajectories.pdf", width = 10, height = 6)

figG1 <- ggplot(figG1_data,
                aes(x = Stage_num, y = Mean_logFC, color = Family, group = Family)) +
  
  # Lines and points
  geom_line(linewidth = 2, alpha = 0.9) +
  geom_point(size = 5.5, shape = 21, fill = "white", stroke = 2.2) +
  
  # Reference line
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "gray20", linewidth = 0.7) +
  
  # Colors
  scale_color_manual(values = family_colors,
                     name = "Transporter family:") +
  
  # X axis
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Booting", "Grain\nfilling", "Dough"),
    expand = c(0.03, 0.03)
  ) +
  
  # Y axis
  scale_y_continuous(
    breaks = seq(-10, 15, 5),
    limits = c(-11, 16)
  ) +
  
  # Labels
  labs(
    x = NULL,
    y = expression(bold("Mean log"[2]*" fold change"))
  ) +
  
  # Theme
  theme_classic(base_size = 16) +
  theme(
    # Axes
    axis.text = element_text(color = "black", size = 15, face = "bold"),
    axis.text.x = element_text(margin = margin(t = 5)),
    axis.title.y = element_text(face = "bold", size = 17, margin = margin(r = 12)),
    axis.line = element_line(linewidth = 1.1, color = "black"),
    axis.ticks = element_line(linewidth = 1, color = "black"),
    axis.ticks.length = unit(0.25, "cm"),
    
    # Legend - TOP CENTER, horizontal
    legend.position = c(0.50, 0.99),
    legend.justification = c(0.5, 1),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = "white", color = "black", linewidth = 1.1),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13, face = "bold"),
    legend.key.size = unit(0.9, "cm"),
    legend.spacing.x = unit(0.3, "cm"),
    legend.margin = margin(5, 8, 5, 8),
    
    # Panel
    panel.grid.major.y = element_line(color = "gray87", linewidth = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    
    # Margins
    plot.margin = margin(30, 20, 10, 15)
  ) +
  
  # Legend formatting
  guides(color = guide_legend(
    nrow = 1,
    override.aes = list(size = 6.5, stroke = 2.5)
  ))

print(figG1)
dev.off()

cat("✓ Saved: FIGURE_G1_MainText_Trajectories.pdf\n\n")

# ============================================================================
# FIGURE G2: DOT PLOT - COMPREHENSIVE VIEW
# ============================================================================

cat("Creating FIGURE G2: Comprehensive Dot Plot...\n")

figG2_data <- transporters_G %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Family = factor(Family, levels = c("YSL", "ZIP/IRT", "NRAMP", "HMA",
                                       "VIT", "NAS", "ZIFL", "FRO", "FRDL",
                                       "MTP/CDF", "TOM/NAAT", "DMAS",
                                       "IREG/FPN", "OPT", "ABC", "Ferritin"))
  )

pdf("FIGURE_G2_DotPlot_Comprehensive.pdf", width = 11, height = 8)

figG2 <- ggplot(figG2_data,
                aes(x = Tissue, y = Family, size = Count, color = Mean_logFC)) +
  
  geom_point(alpha = 0.9) +
  
  scale_size_continuous(
    range = c(3, 15),
    name = "Gene\ncount",
    breaks = c(2, 5, 10, 15)
  ) +
  
  scale_color_gradientn(
    colors = c("#0571b0", "#92c5de", "white", "#f4a582", "#ca0020"),
    values = rescale(c(-10, -5, 0, 5, 10)),
    limits = c(-10, 10),
    breaks = c(-10, -5, 0, 5, 10),
    name = expression(bold("Mean log"[2]*"FC")),
    guide = guide_colorbar(
      barwidth = 1.2,
      barheight = 15,
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  
  scale_x_discrete(
    labels = c("Root", "Leaf", "Booting", "Grain\nfilling", "Dough"),
    expand = c(0.05, 0.05)
  ) +
  
  scale_y_discrete(limits = rev) +
  
  labs(x = NULL, y = NULL) +
  
  theme_classic(base_size = 15) +
  theme(
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold", hjust = 1),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    axis.ticks.length = unit(0.15, "cm"),
    
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    legend.box = "vertical",
    legend.spacing.y = unit(0.5, "cm"),
    
    panel.grid.major = element_line(color = "gray90", linewidth = 0.4),
    panel.background = element_rect(fill = "white"),
    
    plot.margin = margin(15, 15, 10, 15)
  )

print(figG2)
dev.off()

cat("✓ Saved: FIGURE_G2_DotPlot_Comprehensive.pdf\n\n")

# ============================================================================
# # ============================================================================
# FIGURE G3: CRITICAL GENES PANEL - FIXED
# ============================================================================

cat("Creating FIGURE G3: Critical Genes Panel...\n")

critical_list <- c("Os02g0650300", "Os04g0542800", "Os03g0290900",
                   "Os06g0700700", "Os03g0307300", "Os04g0463400")

# FIXED: Average logFC per tissue per gene to remove duplicates
figG3_data <- transporters_G %>%
  dplyr::filter(gene_id %in% critical_list) %>%
  dplyr::group_by(gene_id, Tissue, Family) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Gene_Name = case_when(
      gene_id == "Os02g0650300" ~ "YSL15",
      gene_id == "Os04g0542800" ~ "YSL16",
      gene_id == "Os03g0290900" ~ "NRAMP5",
      gene_id == "Os06g0700700" ~ "HMA2",
      gene_id == "Os03g0307300" ~ "NAS1",
      gene_id == "Os04g0463400" ~ "VIT1"
    ),
    Function = case_when(
      gene_id %in% c("Os02g0650300", "Os04g0542800") ~ "Grain loading",
      gene_id == "Os03g0290900" ~ "Fe uptake",
      gene_id == "Os06g0700700" ~ "Zn translocation",
      gene_id == "Os03g0307300" ~ "Chelator synthesis",
      gene_id == "Os04g0463400" ~ "Fe storage"
    ),
    Gene_Name = factor(Gene_Name, levels = c("YSL15", "YSL16", "NRAMP5",
                                             "HMA2", "NAS1", "VIT1")),
    Stage_num = as.numeric(Tissue)
  )

func_colors <- c("Grain loading" = "#E41A1C", "Fe uptake" = "#4DAF4A",
                 "Zn translocation" = "#FF7F00", "Chelator synthesis" = "#A65628",
                 "Fe storage" = "#984EA3")

pdf("FIGURE_G3_CriticalGenes_Panel.pdf", width = 13, height = 8)

figG3 <- ggplot(figG3_data, aes(x = Stage_num, y = logFC)) +
  
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "gray30", linewidth = 0.5) +
  
  geom_line(aes(color = Function), linewidth = 1.5) +
  geom_point(aes(fill = Function), size = 4.5,
             shape = 21, color = "black", stroke = 0.8) +
  
  scale_color_manual(values = func_colors) +
  scale_fill_manual(values = func_colors) +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Boot", "Grain", "Dough")
  ) +
  
  facet_wrap(~ Gene_Name, ncol = 3, scales = "free_y") +
  
  labs(
    x = NULL,
    y = expression(bold("log"[2]*" fold change")),
    color = "Function",
    fill = "Function"
  ) +
  
  theme_bw(base_size = 14) +
  theme(
    strip.text = element_text(face = "bold", size = 15,
                              margin = margin(5, 5, 5, 5)),
    strip.background = element_rect(fill = "gray90", color = "black",
                                    linewidth = 0.8),
    
    axis.text = element_text(color = "black", size = 12),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.title.y = element_text(face = "bold", size = 14,
                                margin = margin(r = 10)),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8),
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    legend.key.size = unit(0.7, "cm"),
    legend.box.background = element_rect(color = "black", linewidth = 0.5),
    legend.box.margin = margin(5, 5, 5, 5),
    
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray88", linewidth = 0.3),
    panel.border = element_rect(color = "black", linewidth = 0.8),
    
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  guides(
    color = guide_legend(nrow = 1, override.aes = list(size = 5, stroke = 0.8)),
    fill = guide_legend(nrow = 1, override.aes = list(size = 5, stroke = 0.8))
  )

print(figG3)
dev.off()

cat("✓ Saved: FIGURE_G3_CriticalGenes_Panel.pdf\n\n")
# ============================================================================
# FIGURE GS1: HEATMAP - SUPPLEMENTARY
# ============================================================================

cat("Creating FIGURE GS1: Supplementary Heatmap...\n")

# Prepare data
heatmap_data_G <- transporters_G %>%
  dplyr::group_by(gene_id, Tissue, Family) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Tissue, values_from = logFC, values_fill = 0)

family_info_G <- transporters_G %>%
  dplyr::select(gene_id, Family) %>%
  dplyr::distinct()

heatmap_matrix_G <- as.matrix(heatmap_data_G[, c("GRV", "GLV", "GP", "GPM", "GPD")])
rownames(heatmap_matrix_G) <- heatmap_data_G$gene_id

family_annot_G <- data.frame(
  Family = family_info_G$Family,
  row.names = family_info_G$gene_id,
  stringsAsFactors = FALSE
)

annot_colors_G <- list(Family = all_family_colors)

pdf("FIGURE_GS1_Heatmap_Supplementary.pdf", width = 9, height = 16)

pheatmap::pheatmap(
  heatmap_matrix_G,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_row = family_annot_G,
  annotation_colors = annot_colors_G,
  color = colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(100),
  breaks = seq(-15, 15, length.out = 101),
  border_color = "gray80",
  fontsize = 8,
  fontsize_row = 4,
  fontsize_col = 13,
  labels_col = c("Root", "Leaf", "Booting", "Grain\nfilling", "Dough"),
  main = "",
  cellwidth = 30,
  cellheight = 6,
  treeheight_row = 40,
  show_rownames = FALSE,
  annotation_legend = TRUE,
  legend = TRUE,
  legend_breaks = seq(-15, 15, 5),
  legend_labels = seq(-15, 15, 5),
  annotation_names_row = TRUE,
  fontsize_legend = 11
)

dev.off()

cat("✓ Saved: FIGURE_GS1_Heatmap_Supplementary.pdf\n\n")

# ============================================================================
# FIGURE GS2: BAR CHART - GRAIN FILLING
# ============================================================================

cat("Creating FIGURE GS2: Grain Filling Bar Chart...\n")

figGS2_data <- transporters_G %>%
  dplyr::filter(Tissue == "GPM") %>%
  dplyr::group_by(Family, Direction) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::mutate(
    Count_plot = ifelse(Direction == "Down", -Count, Count),
    Family = factor(Family, levels = c("YSL", "ZIP/IRT", "NRAMP", "HMA",
                                       "VIT", "NAS", "ZIFL", "FRO", "FRDL",
                                       "MTP/CDF", "TOM/NAAT", "DMAS",
                                       "IREG/FPN", "OPT", "ABC", "Ferritin"))
  )

pdf("FIGURE_GS2_GrainFilling_BarChart.pdf", width = 9, height = 10)

figGS2 <- ggplot(figGS2_data, aes(x = Family, y = Count_plot, fill = Direction)) +
  
  geom_bar(stat = "identity", color = "black", linewidth = 0.5, width = 0.75) +
  
  geom_hline(yintercept = 0, linewidth = 1, color = "black") +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#C62828"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_y_continuous(
    breaks = seq(-15, 20, 5),
    labels = abs(seq(-15, 20, 5)),
    expand = c(0.02, 0)
  ) +
  
  coord_flip() +
  
  labs(
    x = NULL,
    y = "Number of genes",
    fill = "Regulation"
  ) +
  
  theme_classic(base_size = 15) +
  theme(
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold", size = 15,
                                margin = margin(t = 10)),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 0.8),
    axis.ticks.length = unit(0.15, "cm"),
    
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    legend.key.size = unit(0.8, "cm"),
    legend.background = element_rect(color = "black", linewidth = 0.5),
    legend.margin = margin(5, 5, 5, 5),
    
    panel.grid.major.x = element_line(color = "gray88", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    
    plot.margin = margin(15, 15, 10, 15)
  )

print(figGS2)
dev.off()

cat("✓ Saved: FIGURE_GS2_GrainFilling_BarChart.pdf\n\n")

# ============================================================================
# FINAL SUMMARY
# ============================================================================

cat("=================================================================\n")
cat("GENOTYPE G - ALL PUBLICATION FIGURES CREATED!\n")
cat("=================================================================\n\n")

cat("MAIN TEXT FIGURES:\n")
cat("  FIGURE_G1_MainText_Trajectories.pdf\n")
cat("  FIGURE_G2_DotPlot_Comprehensive.pdf\n")
cat("  FIGURE_G3_CriticalGenes_Panel.pdf\n\n")

cat("SUPPLEMENTARY FIGURES:\n")
cat("  FIGURE_GS1_Heatmap_Supplementary.pdf\n")
cat("  FIGURE_GS2_GrainFilling_BarChart.pdf\n\n")

cat("=================================================================\n")
cat("✓ READY FOR MANUSCRIPT!\n")
cat("=================================================================\n\n")


# ============================================================================
# COMPARATIVE FIGURE: Z vs G GENOTYPES - SIDE-BY-SIDE DOT PLOT
# ============================================================================

cat("=================================================================\n")
cat("CREATING COMPARATIVE Z vs G DOT PLOT\n")
cat("=================================================================\n\n")

library(dplyr)
library(ggplot2)
library(scales)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main3")

# Load both datasets
transporters_Z <- read.csv("../main2/FeZn_Transporters_in_Z_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

transporters_G <- read.csv("FeZn_Transporters_in_G_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

cat("Data loaded:\n")
cat("  Genotype Z:", nrow(transporters_Z), "entries,", 
    length(unique(transporters_Z$gene_id)), "genes\n")
cat("  Genotype G:", nrow(transporters_G), "entries,", 
    length(unique(transporters_G$gene_id)), "genes\n\n")

# ============================================================================
# PREPARE COMPARATIVE DATA
# ============================================================================

cat("Preparing comparative data...\n")

# Genotype Z data
dotZ_data <- transporters_Z %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Genotype = "Z (High)",
    Tissue_clean = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD"),
                          labels = c("Root", "Leaf", "Booting", "Grain filling", "Dough"))
  )

# Genotype G data
dotG_data <- transporters_G %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Genotype = "G (Low)",
    Tissue_clean = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD"),
                          labels = c("Root", "Leaf", "Booting", "Grain filling", "Dough"))
  )

# Combine
combined_data <- rbind(dotZ_data, dotG_data) %>%
  dplyr::mutate(
    Family = factor(Family, levels = c("YSL", "ZIP/IRT", "NRAMP", "HMA",
                                       "VIT", "NAS", "ZIFL", "FRO", "FRDL",
                                       "MTP/CDF", "TOM/NAAT", "DMAS",
                                       "IREG/FPN", "OPT", "ABC", "Ferritin")),
    Genotype = factor(Genotype, levels = c("Z (High)", "G (Low)"))
  )

cat("✓ Data prepared\n\n")

# ============================================================================
# CREATE COMPARATIVE DOT PLOT
# ============================================================================

cat("Creating comparative dot plot...\n")

pdf("FIGURE_COMPARATIVE_Z_vs_G_DotPlot.pdf", width = 14, height = 8)

fig_comp <- ggplot(combined_data,
                   aes(x = Tissue_clean, y = Family, size = Count, color = Mean_logFC)) +
  
  geom_point(alpha = 0.9) +
  
  # Facet by genotype
  facet_wrap(~ Genotype, ncol = 2) +
  
  # Size scale
  scale_size_continuous(
    range = c(3, 15),
    name = "Gene\ncount",
    breaks = c(2, 5, 10, 15)
  ) +
  
  # Color scale
  scale_color_gradientn(
    colors = c("#0571b0", "#92c5de", "white", "#f4a582", "#ca0020"),
    values = rescale(c(-10, -5, 0, 5, 10)),
    limits = c(-10, 10),
    breaks = c(-10, -5, 0, 5, 10),
    name = expression(bold("Mean log"[2]*"FC")),
    guide = guide_colorbar(
      barwidth = 1.5,
      barheight = 18,
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  
  # Axes
  scale_y_discrete(limits = rev) +
  
  labs(x = NULL, y = NULL) +
  
  theme_classic(base_size = 15) +
  theme(
    # Facet strips
    strip.text = element_text(face = "bold", size = 16,
                              margin = margin(8, 8, 8, 8)),
    strip.background = element_rect(fill = "gray85", color = "black",
                                    linewidth = 1),
    
    # Axes
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold", hjust = 1),
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, face = "bold"),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    axis.ticks.length = unit(0.15, "cm"),
    
    # Legend
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    legend.box = "vertical",
    legend.spacing.y = unit(0.5, "cm"),
    
    # Panel
    panel.grid.major = element_line(color = "gray90", linewidth = 0.4),
    panel.background = element_rect(fill = "white"),
    panel.border = element_rect(color = "black", linewidth = 1, fill = NA),
    
    # Margins
    plot.margin = margin(15, 15, 10, 15)
  )

print(fig_comp)
dev.off()

cat("✓ Saved: FIGURE_COMPARATIVE_Z_vs_G_DotPlot.pdf\n\n")

# ============================================================================
# ALTERNATIVE: SINGLE PANEL WITH COLOR-CODED GENOTYPES
# ============================================================================

cat("Creating alternative single-panel comparison...\n")

# Calculate difference: Z - G
diff_data <- dotZ_data %>%
  dplyr::select(Family, Tissue_clean, Mean_logFC_Z = Mean_logFC, Count_Z = Count) %>%
  dplyr::full_join(
    dotG_data %>% 
      dplyr::select(Family, Tissue_clean, Mean_logFC_G = Mean_logFC, Count_G = Count),
    by = c("Family", "Tissue_clean")
  ) %>%
  dplyr::mutate(
    Mean_logFC_Z = ifelse(is.na(Mean_logFC_Z), 0, Mean_logFC_Z),
    Mean_logFC_G = ifelse(is.na(Mean_logFC_G), 0, Mean_logFC_G),
    Count_Z = ifelse(is.na(Count_Z), 0, Count_Z),
    Count_G = ifelse(is.na(Count_G), 0, Count_G),
    Difference = Mean_logFC_Z - Mean_logFC_G,
    Total_count = Count_Z + Count_G,
    Family = factor(Family, levels = c("YSL", "ZIP/IRT", "NRAMP", "HMA",
                                       "VIT", "NAS", "ZIFL", "FRO", "FRDL",
                                       "MTP/CDF", "TOM/NAAT", "DMAS",
                                       "IREG/FPN", "OPT", "ABC", "Ferritin"))
  )

pdf("FIGURE_COMPARATIVE_Z_vs_G_Difference.pdf", width = 12, height = 8)

fig_diff <- ggplot(diff_data,
                   aes(x = Tissue_clean, y = Family, size = Total_count, color = Difference)) +
  
  geom_point(alpha = 0.9) +
  
  scale_size_continuous(
    range = c(3, 18),
    name = "Total gene\ncount (Z+G)",
    breaks = c(5, 10, 20, 30)
  ) +
  
  scale_color_gradientn(
    colors = c("#0571b0", "#92c5de", "white", "#f4a582", "#ca0020"),
    values = rescale(c(-15, -7.5, 0, 7.5, 15)),
    limits = c(-15, 15),
    breaks = seq(-15, 15, 5),
    name = expression(bold("Difference (Z - G)")),
    guide = guide_colorbar(
      barwidth = 1.5,
      barheight = 18,
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  
  scale_y_discrete(limits = rev) +
  
  labs(
    x = NULL,
    y = NULL,
    title = "Fe/Zn Transporter Expression: High vs Low Biofortification",
    subtitle = "Positive values (red) = Higher in Z genotype | Negative values (blue) = Higher in G genotype"
  ) +
  
  theme_classic(base_size = 15) +
  theme(
    # Title
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray30"),
    
    # Axes
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold", hjust = 1),
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, face = "bold"),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    
    # Legend
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    legend.box = "vertical",
    
    # Panel
    panel.grid.major = element_line(color = "gray90", linewidth = 0.4),
    panel.background = element_rect(fill = "white"),
    
    plot.margin = margin(20, 15, 10, 15)
  )

print(fig_diff)
dev.off()

cat("✓ Saved: FIGURE_COMPARATIVE_Z_vs_G_Difference.pdf\n\n")

# ============================================================================
# SUMMARY STATISTICS
# ============================================================================

cat("=================================================================\n")
cat("COMPARATIVE ANALYSIS SUMMARY\n")
cat("=================================================================\n\n")

# Overall differences at grain filling
gpm_comparison <- diff_data %>%
  dplyr::filter(Tissue_clean == "Grain filling") %>%
  dplyr::arrange(desc(abs(Difference)))

cat("Top 10 differences at GRAIN FILLING:\n")
print(gpm_comparison[1:10, c("Family", "Mean_logFC_Z", "Mean_logFC_G", "Difference")])
cat("\n")

cat("FIGURES CREATED:\n")
cat("  1. FIGURE_COMPARATIVE_Z_vs_G_DotPlot.pdf\n")
cat("     → Side-by-side comparison (2 panels)\n\n")
cat("  2. FIGURE_COMPARATIVE_Z_vs_G_Difference.pdf\n")
cat("     → Single panel showing Z - G difference\n")
cat("     → RED = Higher in Z (high biofortification)\n")
cat("     → BLUE = Higher in G (low biofortification)\n\n")

cat("=================================================================\n")
cat("✓ COMPARATIVE ANALYSIS COMPLETE!\n")
cat("=================================================================\n\n")
  
 


# ============================================================================
# COMPREHENSIVE Z vs G COMPARATIVE PLOTS FOR PUBLICATION
# Multiple visualization strategies
# ============================================================================

cat("=================================================================\n")
cat("CREATING COMPREHENSIVE Z vs G COMPARATIVE PLOTS\n")
cat("=================================================================\n\n")

library(dplyr)
library(ggplot2)
library(tidyr)
library(scales)
library(patchwork)
library(ggpubr)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main3")

# Load data
transporters_Z <- read.csv("../main2/FeZn_Transporters_in_Z_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)
transporters_G <- read.csv("FeZn_Transporters_in_G_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

# Color palettes
family_colors <- c(
  "YSL" = "#E41A1C", "ZIP/IRT" = "#377EB8", "NRAMP" = "#4DAF4A",
  "HMA" = "#FF7F00", "NAS" = "#A65628", "VIT" = "#984EA3"
)

# ============================================================================
# PLOT 1: OVERLAPPING TRAJECTORIES (PUBLICATION MAIN FIGURE)
# ============================================================================

cat("Creating PLOT 1: Overlapping Trajectories...\n")

top_families <- c("YSL", "ZIP/IRT", "NRAMP", "HMA", "NAS", "VIT")

# Prepare data
traj_Z <- transporters_Z %>%
  dplyr::filter(Family %in% top_families) %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(Mean_logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "Z (High)",
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Stage = as.numeric(Tissue)
  )

traj_G <- transporters_G %>%
  dplyr::filter(Family %in% top_families) %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(Mean_logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "G (Low)",
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Stage = as.numeric(Tissue)
  )

traj_combined <- rbind(traj_Z, traj_G) %>%
  dplyr::mutate(
    Family = factor(Family, levels = top_families),
    Genotype = factor(Genotype, levels = c("Z (High)", "G (Low)"))
  )

pdf("COMP_PLOT1_Overlapping_Trajectories.pdf", width = 14, height = 8)

p1 <- ggplot(traj_combined, 
             aes(x = Stage, y = Mean_logFC, color = Family, 
                 linetype = Genotype, group = interaction(Family, Genotype))) +
  
  geom_line(linewidth = 1.8, alpha = 0.85) +
  geom_point(size = 4.5, alpha = 0.9) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray30", linewidth = 0.6) +
  
  scale_color_manual(values = family_colors, name = "Transporter\nfamily") +
  
  scale_linetype_manual(
    values = c("Z (High)" = "solid", "G (Low)" = "dashed"),
    name = "Genotype"
  ) +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Booting", "Grain\nfilling", "Dough")
  ) +
  
  scale_y_continuous(breaks = seq(-10, 15, 5), limits = c(-11, 16)) +
  
  labs(
    x = NULL,
    y = expression(bold("Mean log"[2]*" fold change")),
    title = "Fe/Zn Transporter Expression: High vs Low Biofortification"
  ) +
  
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 17),
    axis.text = element_text(color = "black", size = 14, face = "bold"),
    axis.title.y = element_text(face = "bold", size = 16, margin = margin(r = 12)),
    axis.line = element_line(linewidth = 1.1, color = "black"),
    axis.ticks = element_line(linewidth = 1, color = "black"),
    
    legend.position = "right",
    legend.background = element_rect(fill = "white", color = "black", linewidth = 1),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    legend.key.size = unit(1, "cm"),
    legend.margin = margin(8, 8, 8, 8),
    
    panel.grid.major.y = element_line(color = "gray87", linewidth = 0.5),
    plot.margin = margin(15, 20, 10, 15)
  )

print(p1)
dev.off()

cat("✓ Saved: COMP_PLOT1_Overlapping_Trajectories.pdf\n\n")

# ============================================================================
# PLOT 2: GRAIN FILLING FOCUS - COMPARATIVE BAR CHART
# ============================================================================

cat("Creating PLOT 2: Grain Filling Comparison...\n")

# Z grain filling
zpm_data <- transporters_Z %>%
  dplyr::filter(Tissue == "ZPM") %>%
  dplyr::group_by(Family, Direction) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "Z (High)",
    Count_plot = ifelse(Direction == "Down", -Count, Count)
  )

# G grain filling
gpm_data <- transporters_G %>%
  dplyr::filter(Tissue == "GPM") %>%
  dplyr::group_by(Family, Direction) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "G (Low)",
    Count_plot = ifelse(Direction == "Down", -Count, Count)
  )

gf_combined <- rbind(zpm_data, gpm_data) %>%
  dplyr::mutate(
    Family = factor(Family, levels = rev(c("YSL", "ZIP/IRT", "NRAMP", "HMA",
                                           "VIT", "NAS", "ZIFL", "FRO", "FRDL",
                                           "MTP/CDF", "TOM/NAAT", "DMAS",
                                           "IREG/FPN", "OPT", "ABC", "Ferritin"))),
    Genotype = factor(Genotype, levels = c("Z (High)", "G (Low)"))
  )

pdf("COMP_PLOT2_GrainFilling_Comparison.pdf", width = 12, height = 10)

p2 <- ggplot(gf_combined, aes(x = Family, y = Count_plot, fill = Direction)) +
  
  geom_bar(stat = "identity", color = "black", linewidth = 0.4, width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 1, color = "black") +
  
  facet_wrap(~ Genotype, ncol = 2) +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#C62828"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_y_continuous(
    breaks = seq(-20, 20, 5),
    labels = abs(seq(-20, 20, 5))
  ) +
  
  coord_flip() +
  
  labs(
    x = NULL,
    y = "Number of genes at grain filling",
    fill = "Regulation",
    title = "Transporter Regulation at Grain Filling: Z vs G"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    
    strip.text = element_text(face = "bold", size = 15, margin = margin(8, 8, 8, 8)),
    strip.background = element_rect(fill = "gray85", color = "black", linewidth = 1),
    
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 10)),
    axis.line = element_line(linewidth = 1, color = "black"),
    
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 13),
    
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.4),
    panel.border = element_rect(color = "black", linewidth = 1, fill = NA),
    plot.margin = margin(15, 15, 10, 15)
  )

print(p2)
dev.off()

cat("✓ Saved: COMP_PLOT2_GrainFilling_Comparison.pdf\n\n")

# ============================================================================
# PLOT 3: CRITICAL GENES - SIDE BY SIDE COMPARISON
# ============================================================================

cat("Creating PLOT 3: Critical Genes Comparison...\n")

critical_genes <- c("Os02g0650300", "Os04g0542800", "Os03g0290900",
                    "Os06g0700700", "Os03g0307300", "Os04g0463400")

# Z critical
crit_Z <- transporters_Z %>%
  dplyr::filter(gene_id %in% critical_genes) %>%
  dplyr::group_by(gene_id, Tissue) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "Z (High)",
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Stage = as.numeric(Tissue)
  )

# G critical
crit_G <- transporters_G %>%
  dplyr::filter(gene_id %in% critical_genes) %>%
  dplyr::group_by(gene_id, Tissue) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "G (Low)",
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Stage = as.numeric(Tissue)
  )

crit_combined <- rbind(crit_Z, crit_G) %>%
  dplyr::mutate(
    Gene_Name = case_when(
      gene_id == "Os02g0650300" ~ "YSL15",
      gene_id == "Os04g0542800" ~ "YSL16",
      gene_id == "Os03g0290900" ~ "NRAMP5",
      gene_id == "Os06g0700700" ~ "HMA2",
      gene_id == "Os03g0307300" ~ "NAS1",
      gene_id == "Os04g0463400" ~ "VIT1"
    ),
    Gene_Name = factor(Gene_Name, levels = c("YSL15", "YSL16", "NRAMP5",
                                             "HMA2", "NAS1", "VIT1")),
    Genotype = factor(Genotype, levels = c("Z (High)", "G (Low)"))
  )

pdf("COMP_PLOT3_CriticalGenes_Comparison.pdf", width = 14, height = 9)

p3 <- ggplot(crit_combined, aes(x = Stage, y = logFC, color = Genotype, group = Genotype)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray30", linewidth = 0.5) +
  
  geom_line(linewidth = 1.8) +
  geom_point(size = 5, shape = 16) +
  
  scale_color_manual(
    values = c("Z (High)" = "#2E7D32", "G (Low)" = "#757575"),
    name = "Genotype"
  ) +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Boot", "Grain", "Dough")
  ) +
  
  facet_wrap(~ Gene_Name, ncol = 3, scales = "free_y") +
  
  labs(
    x = NULL,
    y = expression(bold("log"[2]*" fold change")),
    title = "Critical Gene Expression: High vs Low Biofortification"
  ) +
  
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    
    strip.text = element_text(face = "bold", size = 15, margin = margin(5, 5, 5, 5)),
    strip.background = element_rect(fill = "gray90", color = "black", linewidth = 0.8),
    
    axis.text = element_text(color = "black", size = 12),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.title.y = element_text(face = "bold", size = 14, margin = margin(r = 10)),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    legend.key.size = unit(1, "cm"),
    legend.box.background = element_rect(color = "black", linewidth = 0.8),
    legend.margin = margin(8, 8, 8, 8),
    
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray88", linewidth = 0.3),
    panel.border = element_rect(color = "black", linewidth = 0.8),
    plot.margin = margin(15, 15, 10, 15)
  )

print(p3)
dev.off()

cat("✓ Saved: COMP_PLOT3_CriticalGenes_Comparison.pdf\n\n")

# ============================================================================
# PLOT 4: HEATMAP - SIDE BY SIDE
# ============================================================================

cat("Creating PLOT 4: Side-by-Side Heatmaps...\n")

library(pheatmap)
library(grid)
library(gridExtra)

# Prepare Z heatmap data
heat_Z <- transporters_Z %>%
  dplyr::group_by(gene_id, Tissue, Family) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  dplyr::filter(Family %in% top_families) %>%
  tidyr::pivot_wider(names_from = Tissue, values_from = logFC, values_fill = 0)

mat_Z <- as.matrix(heat_Z[, c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")])
rownames(mat_Z) <- heat_Z$gene_id

# Prepare G heatmap data
heat_G <- transporters_G %>%
  dplyr::group_by(gene_id, Tissue, Family) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  dplyr::filter(Family %in% top_families) %>%
  tidyr::pivot_wider(names_from = Tissue, values_from = logFC, values_fill = 0)

mat_G <- as.matrix(heat_G[, c("GRV", "GLV", "GP", "GPM", "GPD")])
rownames(mat_G) <- heat_G$gene_id

# Create combined heatmap
pdf("COMP_PLOT4_Heatmap_Comparison.pdf", width = 14, height = 12)

# Z heatmap
p_Z <- pheatmap::pheatmap(
  mat_Z,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
  breaks = seq(-12, 12, length.out = 101),
  border_color = "gray70",
  fontsize = 10,
  fontsize_row = 7,
  fontsize_col = 12,
  labels_col = c("Root", "Leaf", "Boot", "Grain", "Dough"),
  main = "Genotype Z (High)",
  cellwidth = 35,
  cellheight = 10,
  show_rownames = FALSE,
  legend = TRUE,
  silent = TRUE
)

# G heatmap
p_G <- pheatmap::pheatmap(
  mat_G,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
  breaks = seq(-12, 12, length.out = 101),
  border_color = "gray70",
  fontsize = 10,
  fontsize_row = 7,
  fontsize_col = 12,
  labels_col = c("Root", "Leaf", "Boot", "Grain", "Dough"),
  main = "Genotype G (Low)",
  cellwidth = 35,
  cellheight = 10,
  show_rownames = FALSE,
  legend = TRUE,
  silent = TRUE
)

# Arrange side by side
grid.arrange(p_Z$gtable, p_G$gtable, ncol = 2)

dev.off()

cat("✓ Saved: COMP_PLOT4_Heatmap_Comparison.pdf\n\n")

# ============================================================================
# PLOT 5: STACKED AREA - REGULATION DYNAMICS
# ============================================================================

cat("Creating PLOT 5: Regulation Dynamics...\n")

# Z regulation
area_Z <- transporters_Z %>%
  dplyr::group_by(Tissue, Direction) %>%
  dplyr::summarise(Count = n_distinct(gene_id), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "Z (High)",
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Stage = as.numeric(Tissue)
  )

# G regulation
area_G <- transporters_G %>%
  dplyr::group_by(Tissue, Direction) %>%
  dplyr::summarise(Count = n_distinct(gene_id), .groups = "drop") %>%
  dplyr::mutate(
    Genotype = "G (Low)",
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Stage = as.numeric(Tissue)
  )

area_combined <- rbind(area_Z, area_G) %>%
  dplyr::mutate(
    Direction = factor(Direction, levels = c("Up", "Down")),
    Genotype = factor(Genotype, levels = c("Z (High)", "G (Low)"))
  )

pdf("COMP_PLOT5_Regulation_Dynamics.pdf", width = 12, height = 6)

p5 <- ggplot(area_combined, aes(x = Stage, y = Count, fill = Direction)) +
  
  geom_area(alpha = 0.7, position = "stack", color = "black", linewidth = 0.5) +
  
  facet_wrap(~ Genotype, ncol = 2) +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#C62828"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Booting", "Grain\nfilling", "Dough")
  ) +
  
  labs(
    x = NULL,
    y = "Number of unique transporter genes",
    fill = "Regulation",
    title = "Transporter Regulation Dynamics Across Development"
  ) +
  
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    
    strip.text = element_text(face = "bold", size = 15, margin = margin(8, 8, 8, 8)),
    strip.background = element_rect(fill = "gray85", color = "black", linewidth = 1),
    
    axis.text = element_text(color = "black", size = 13, face = "bold"),
    axis.title.y = element_text(face = "bold", size = 14, margin = margin(r = 10)),
    axis.line = element_line(linewidth = 1, color = "black"),
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.4),
    panel.border = element_rect(color = "black", linewidth = 1, fill = NA),
    plot.margin = margin(15, 15, 10, 15)
  )

print(p5)
dev.off()

cat("✓ Saved: COMP_PLOT5_Regulation_Dynamics.pdf\n\n")

# ============================================================================
# PLOT 6: SUMMARY BARPLOT - COVERAGE AND PATTERNS
# ============================================================================

cat("Creating PLOT 6: Summary Statistics...\n")

# Calculate summary stats
summary_Z <- transporters_Z %>%
  dplyr::group_by(Tissue) %>%
  dplyr::summarise(
    Total = n_distinct(gene_id),
    UP = sum(Direction == "Up"),
    DOWN = sum(Direction == "Down"),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Genotype = "Z (High)",
    Tissue_num = 1:5
  )

summary_G <- transporters_G %>%
  dplyr::group_by(Tissue) %>%
  dplyr::summarise(
    Total = n_distinct(gene_id),
    UP = sum(Direction == "Up"),
    DOWN = sum(Direction == "Down"),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Genotype = "G (Low)",
    Tissue_num = 1:5
  )

summary_combined <- rbind(summary_Z, summary_G) %>%
  tidyr::pivot_longer(cols = c(UP, DOWN), names_to = "Direction", values_to = "Count") %>%
  dplyr::mutate(
    Genotype = factor(Genotype, levels = c("Z (High)", "G (Low)")),
    Direction = factor(Direction, levels = c("UP", "DOWN"))
  )

pdf("COMP_PLOT6_Summary_Statistics.pdf", width = 12, height = 7)

p6 <- ggplot(summary_combined, 
             aes(x = Tissue_num, y = Count, fill = Direction)) +
  
  geom_bar(stat = "identity", position = "dodge", 
           color = "black", linewidth = 0.5, width = 0.7) +
  
  geom_text(aes(label = Count), 
            position = position_dodge(width = 0.7),
            vjust = -0.3, size = 4, fontface = "bold") +
  
  facet_wrap(~ Genotype, ncol = 2) +
  
  scale_fill_manual(
    values = c("UP" = "#2E7D32", "DOWN" = "#C62828"),
    labels = c("UP" = "UP-regulated", "DOWN" = "DOWN-regulated")
  ) +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Booting", "Grain\nfilling", "Dough")
  ) +
  
  labs(
    x = NULL,
    y = "Number of transporter genes",
    fill = "Regulation",
    title = "Transporter Gene Counts Across Development: Z vs G"
  ) +
  
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    
    strip.text = element_text(face = "bold", size = 15, margin = margin(8, 8, 8, 8)),
    strip.background = element_rect(fill = "gray85", color = "black", linewidth = 1),
    
    axis.text = element_text(color = "black", size = 13, face = "bold"),
    axis.title.y = element_text(face = "bold", size = 14, margin = margin(r = 10)),
    axis.line = element_line(linewidth = 1, color = "black"),
    
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 14),
    
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.4),
    panel.border = element_rect(color = "black", linewidth = 1, fill = NA),
    plot.margin = margin(15, 15, 10, 15)
  )

print(p6)
dev.off()

cat("✓ Saved: COMP_PLOT6_Summary_Statistics.pdf\n\n")

# ============================================================================
# FINAL SUMMARY
# ============================================================================

cat("=================================================================\n")
cat("ALL COMPARATIVE PLOTS CREATED!\n")
cat("=================================================================\n\n")

cat("PUBLICATION-READY COMPARATIVE FIGURES:\n\n")

cat("MAIN TEXT RECOMMENDATIONS:\n")
cat("  1. COMP_PLOT1_Overlapping_Trajectories.pdf\n")
cat("     → Best for showing overall expression patterns\n")
cat("     → Solid (Z) vs Dashed (G) lines\n\n")

cat("  2. COMP_PLOT3_CriticalGenes_Comparison.pdf\n")
cat("     → Shows key biofortification genes side-by-side\n")
cat("     → Green (Z) vs Gray (G)\n\n")

cat("SUPPLEMENTARY RECOMMENDATIONS:\n")
cat("  3. COMP_PLOT2_GrainFilling_Comparison.pdf\n")
cat("     → Focus on grain filling stage\n\n")

cat("  4. COMP_PLOT4_Heatmap_Comparison.pdf\n")
cat("     → Complete expression patterns\n\n")

cat("  5. COMP_PLOT5_Regulation_Dynamics.pdf\n")
cat("     → UP vs DOWN dynamics\n\n")

cat("  6. COMP_PLOT6_Summary_Statistics.pdf\n")
cat("     → Gene counts across stages\n\n")

cat("=================================================================\n")
cat("✓ COMPLETE COMPARATIVE ANALYSIS READY!\n")
cat("=================================================================\n\n") 
  
  