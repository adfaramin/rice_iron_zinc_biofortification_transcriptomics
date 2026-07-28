library(dplyr)

all_degs <- data.frame()

for(i in 1:nrow(study_info)) {
  
  study <- study_info$Study[i]
  tissue <- study_info$Tissue[i]
  
  cat("Loading", study, "(", tissue, ")...\n")
  
  # UP file
  up_file <- file.path(study, "tables",
                       paste0(study, "_up_adjusted_p_0.05_FC_1.5.csv"))
  
  if(file.exists(up_file)) {
    
    up_data <- read.csv(up_file, stringsAsFactors = FALSE)
    
    up_data$Direction <- "Up"
    up_data$Tissue <- tissue
    up_data$Study <- study
    
  } else {
    
    cat("Warning: UP file not found:", up_file, "\n")
    up_data <- data.frame()
    
  }
  
  
  # DOWN file
  down_file <- file.path(study, "tables",
                         paste0(study, "_down_adjusted_p_0.05_FC_1.5.csv"))
  
  if(file.exists(down_file)) {
    
    down_data <- read.csv(down_file, stringsAsFactors = FALSE)
    
    down_data$Direction <- "Down"
    down_data$Tissue <- tissue
    down_data$Study <- study
    
  } else {
    
    cat("Warning: DOWN file not found:", down_file, "\n")
    down_data <- data.frame()
    
  }
  
  
  combined <- bind_rows(up_data, down_data)
  
  all_degs <- bind_rows(all_degs, combined)
}
dim(all_degs)
table(all_degs$Study)
# Rename gene column
colnames(all_degs)[1] <- "gene_id"
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/main2")
# ============================================================================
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

# Save
write.csv(tier1_transporters,
          "Core_FeZn_Transporters_Reference.csv",
          row.names = FALSE)
# remove transcript isoform
all_degs$gene_id <- sub("-[0-9]+$", "", all_degs$gene_id)

# convert transcript ID to gene ID
all_degs$gene_id <- sub("t", "g", all_degs$gene_id)
# ============================================================================
# STEP 3: EXTRACT TRANSPORTERS FROM DEG DATA
# ============================================================================

cat("=== STEP 3: EXTRACTING TRANSPORTERS FROM DEG DATA ===\n\n")

# Find transporters in DEG data
transporters_degs <- all_degs %>%
  dplyr::filter(gene_id %in% tier1_transporters$gene_id) %>%
  dplyr::left_join(tier1_transporters, by = "gene_id")

cat("Transporters found in DEGs:\n")
cat("  Total entries:", nrow(transporters_degs), "\n")
cat("  Unique genes:", length(unique(transporters_degs$gene_id)), "\n")
cat("  Coverage:", round(length(unique(transporters_degs$gene_id))/nrow(tier1_transporters)*100, 1), "%\n\n")

# Save
write.csv(transporters_degs,
          "FeZn_Transporters_in_Z_DEGs_AllTissues.csv",
          row.names = FALSE)

cat("✓ Saved: FeZn_Transporters_in_Z_DEGs_AllTissues.csv\n\n")

# ============================================================================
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
tissue_order <- c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")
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

pdf("HEATMAP_FeZn_Transporters_AllTissues.pdf", width = 10, height = 16)

pheatmap(heatmap_matrix,
         cluster_rows = TRUE,
         cluster_cols = FALSE,
         annotation_row = annot_row,
         color = colorRampPalette(c("#0D47A1", "white", "#C62828"))(100),
         breaks = seq(-12, 12, length.out = 101),
         border_color = NA,
         fontsize = 8,
         fontsize_row = 6,
         main = "Fe/Zn Transporters Across Development (Genotype Z)",
         angle_col = 0)

dev.off()

cat("✓ Saved: HEATMAP_FeZn_Transporters_AllTissues.pdf\n\n")

# ============================================================================
# STEP 8: BAR PLOT - TISSUE COMPARISON
# ============================================================================

cat("=== STEP 8: CREATING BAR PLOTS ===\n\n")

# Prepare data
plot_data <- tissue_summary %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Direction = factor(Direction, levels = c("Up", "Down"))
  )

pdf("BARPLOT_Transporters_Across_Tissues.pdf", width = 10, height = 6)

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
    title = "Fe/Zn Transporters Across Development (Genotype Z)",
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
            "Critical_Genes_GrainLoading.csv",
            row.names = FALSE)
  
  cat("✓ Saved: Critical_Genes_GrainLoading.csv\n\n")
}

# ============================================================================
# STEP 10: GRAIN FILLING SPECIFIC ANALYSIS
# ============================================================================

cat("=== STEP 10: GRAIN FILLING (ZPM) SPECIFIC ANALYSIS ===\n\n")

zpm_transporters <- transporters_degs %>%
  dplyr::filter(Tissue == "ZPM") %>%
  dplyr::arrange(Family, desc(abs(logFC)))

cat("Transporters at grain filling (ZPM):\n")
cat("  Total:", nrow(zpm_transporters), "\n")
cat("  Unique genes:", length(unique(zpm_transporters$gene_id)), "\n")
cat("  UP:", sum(zpm_transporters$Direction == "Up"), "\n")
cat("  DOWN:", sum(zpm_transporters$Direction == "Down"), "\n\n")

cat("Top 20 transporters at ZPM:\n")
print(head(zpm_transporters[, c("gene_id", "Family", "Direction", "logFC", "PValue")], 20))
cat("\n")

write.csv(zpm_transporters,
          "Transporters_ZPM_GrainFilling.csv",
          row.names = FALSE)

cat("✓ Saved: Transporters_ZPM_GrainFilling.csv\n\n")


cat("FILES CREATED:\n")
cat("  1. Core_FeZn_Transporters_Reference.csv\n")
cat("  2. FeZn_Transporters_in_Z_DEGs_AllTissues.csv\n")
cat("  3. Transporter_Tissue_Summary.csv\n")
cat("  4. Transporter_Family_Tissue_Summary.csv\n")
cat("  5. HEATMAP_FeZn_Transporters_AllTissues.pdf\n")
cat("  6. BARPLOT_Transporters_Across_Tissues.pdf\n")
cat("  7. Critical_Genes_GrainLoading.csv\n")
cat("  8. Transporters_ZPM_GrainFilling.csv\n\n")

cat("=================================================================\n")
cat("✓ READY FOR PUBLICATION!\n")
cat("=================================================================\n\n")




# ============================================================================
# DYNAMIC PATHWAY VISUALIZATION - Fe/Zn TRANSPORTERS ACROSS DEVELOPMENT
# Creating publication-quality trajectory plots
# ============================================================================

cat("=================================================================\n")
cat("CREATING DYNAMIC PATHWAY PLOTS - GENOTYPE Z\n")
cat("=================================================================\n\n")

library(dplyr)
library(ggplot2)
library(tidyr)
library(ggrepel)
library(patchwork)
library(scales)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main2")

# ============================================================================
# LOAD DATA
# ============================================================================

transporters_data <- read.csv("FeZn_Transporters_in_Z_DEGs_AllTissues.csv",
                              stringsAsFactors = FALSE)

# ============================================================================
# PLOT 1: LINE PLOT - EXPRESSION TRAJECTORY BY FAMILY
# ============================================================================

cat("=== PLOT 1: FAMILY TRAJECTORIES ===\n\n")

# Calculate mean logFC per family per tissue
trajectory_data <- transporters_data %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD"))
  )

# Create color palette for families
family_colors <- c(
  "YSL" = "#E91E63",       # Pink - grain loading
  "ZIP/IRT" = "#2196F3",   # Blue - uptake
  "NRAMP" = "#4CAF50",     # Green - uptake
  "HMA" = "#FF9800",       # Orange - translocation
  "VIT" = "#9C27B0",       # Purple - storage
  "NAS" = "#F44336",       # Red - chelation
  "ZIFL" = "#00BCD4",      # Cyan - Zn specific
  "FRO" = "#795548",       # Brown - reduction
  "FRDL" = "#607D8B",      # Gray - citrate
  "MTP/CDF" = "#FF5722",   # Deep orange
  "TOM/NAAT" = "#8BC34A",  # Light green
  "DMAS" = "#CDDC39",      # Lime
  "IREG/FPN" = "#FFC107",  # Amber
  "OPT" = "#009688",       # Teal
  "ABC" = "#673AB7",       # Deep purple
  "Ferritin" = "#3F51B5"   # Indigo
)

pdf("PLOT1_Family_Expression_Trajectories.pdf", width = 14, height = 8)

p1 <- ggplot(trajectory_data, 
             aes(x = Tissue, y = Mean_logFC, group = Family, color = Family)) +
  
  geom_line(linewidth = 1.2, alpha = 0.8) +
  geom_point(aes(size = Count), alpha = 0.7) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  
  scale_color_manual(values = family_colors) +
  scale_size_continuous(range = c(2, 8), name = "Gene Count") +
  
  scale_x_discrete(labels = c("ZRV" = "Root", "ZLV" = "Leaf",
                              "ZP" = "Booting", "ZPM" = "Grain\nFilling",
                              "ZPD" = "Dough")) +
  
  labs(
    title = "Fe/Zn Transporter Family Expression Trajectories",
    subtitle = "Developmental dynamics from root to grain maturation (Genotype Z)",
    x = "Developmental Stage",
    y = "Mean Log2 Fold Change",
    color = "Transporter Family"
  ) +
  
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "right",
    axis.text.x = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  ) +
  
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 4)))

print(p1)
dev.off()

cat("✓ Saved: PLOT1_Family_Expression_Trajectories.pdf\n\n")

# ============================================================================
# PLOT 2: SANKEY-STYLE FLOW DIAGRAM - UP vs DOWN TRANSITIONS
# ============================================================================

cat("=== PLOT 2: REGULATION FLOW ACROSS STAGES ===\n\n")

# Calculate regulation pattern
regulation_flow <- transporters_data %>%
  dplyr::select(gene_id, Tissue, Direction) %>%
  dplyr::distinct() %>%
  dplyr::group_by(Tissue, Direction) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Direction = factor(Direction, levels = c("Up", "Down"))
  )

pdf("PLOT2_Regulation_Flow_Diagram.pdf", width = 12, height = 7)

p2 <- ggplot(regulation_flow, 
             aes(x = Tissue, y = Count, fill = Direction)) +
  
  geom_bar(stat = "identity", position = "stack", 
           color = "black", linewidth = 0.3, width = 0.7) +
  
  geom_text(aes(label = Count), 
            position = position_stack(vjust = 0.5),
            color = "white", fontface = "bold", size = 5) +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#757575"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_x_discrete(labels = c("ZRV" = "Root", "ZLV" = "Leaf",
                              "ZP" = "Booting", "ZPM" = "Grain\nFilling",
                              "ZPD" = "Dough")) +
  
  labs(
    title = "Fe/Zn Transporter Regulation Across Development",
    subtitle = "Stacked counts showing UP vs DOWN regulation patterns",
    x = "Developmental Stage",
    y = "Number of Transporter Entries",
    fill = "Regulation"
  ) +
  
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "top",
    axis.text.x = element_text(face = "bold", size = 11),
    panel.grid.major.x = element_blank()
  )

print(p2)
dev.off()

cat("✓ Saved: PLOT2_Regulation_Flow_Diagram.pdf\n\n")

# ============================================================================
# PLOT 3: CRITICAL GENES - INDIVIDUAL TRAJECTORIES
# ============================================================================

cat("=== PLOT 3: CRITICAL GENE TRAJECTORIES ===\n\n")

critical_genes <- c(
  "Os02g0650300",  # YSL15 - GRAIN LOADING
  "Os04g0542800",  # YSL16 - GRAIN LOADING
  "Os07g0257200",  # NRAMP5 - Fe UPTAKE
  "Os03g0208500",  # NRAMP2 - Fe UPTAKE
  "Os06g0700700",  # HMA2 - Zn TRANSLOCATION
  "Os03g0307300",  # NAS1 - NA SYNTHESIS
  "Os04g0463400",  # VIT1 - Fe STORAGE
  "Os06g0128300"   # ABCB23 - Fe TRANSPORT
)

critical_data <- transporters_data %>%
  dplyr::filter(gene_id %in% critical_genes) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Gene_Label = case_when(
      gene_id == "Os02g0650300" ~ "YSL15 (Grain Loading)",
      gene_id == "Os04g0542800" ~ "YSL16 (Grain Loading)",
      gene_id == "Os07g0257200" ~ "NRAMP5 (Fe Uptake)",
      gene_id == "Os03g0208500" ~ "NRAMP2 (Fe Uptake)",
      gene_id == "Os06g0700700" ~ "HMA2 (Zn Translocation)",
      gene_id == "Os03g0307300" ~ "NAS1 (NA Synthesis)",
      gene_id == "Os04g0463400" ~ "VIT1 (Fe Storage)",
      gene_id == "Os06g0128300" ~ "ABCB23 (Fe Transport)",
      TRUE ~ gene_id
    )
  )

pdf("PLOT3_Critical_Gene_Trajectories.pdf", width = 14, height = 9)

p3 <- ggplot(critical_data, 
             aes(x = Tissue, y = logFC, group = Gene_Label, color = Gene_Label)) +
  
  geom_line(linewidth = 1.3, alpha = 0.8) +
  geom_point(size = 4, alpha = 0.8) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  
  scale_color_brewer(palette = "Set1") +
  
  scale_x_discrete(labels = c("ZRV" = "Root", "ZLV" = "Leaf",
                              "ZP" = "Booting", "ZPM" = "Grain\nFilling",
                              "ZPD" = "Dough")) +
  
  labs(
    title = "Critical Fe/Zn Genes - Expression Trajectories",
    subtitle = "Key genes for grain loading, uptake, and storage",
    x = "Developmental Stage",
    y = "Log2 Fold Change",
    color = "Gene Function"
  ) +
  
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "right",
    axis.text.x = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  ) +
  
  guides(color = guide_legend(ncol = 1))

print(p3)
dev.off()

cat("✓ Saved: PLOT3_Critical_Gene_Trajectories.pdf\n\n")

# ============================================================================
# PLOT 4: FACETED BY FAMILY - DETAILED VIEW
# ============================================================================

cat("=== PLOT 4: FAMILY-SPECIFIC DETAILED PLOTS ===\n\n")

# Focus on major families
major_families <- c("YSL", "ZIP/IRT", "NRAMP", "HMA", "NAS", "VIT")

family_detail_data <- transporters_data %>%
  dplyr::filter(Family %in% major_families) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Family = factor(Family, levels = major_families)
  )

pdf("PLOT4_Family_Faceted_Trajectories.pdf", width = 16, height = 10)

p4 <- ggplot(family_detail_data, 
             aes(x = Tissue, y = logFC, group = gene_id, color = Direction)) +
  
  geom_line(alpha = 0.6, linewidth = 0.8) +
  geom_point(alpha = 0.7, size = 2) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  
  scale_color_manual(
    values = c("Up" = "#2E7D32", "Down" = "#D32F2F")
  ) +
  
  scale_x_discrete(labels = c("ZRV" = "Root", "ZLV" = "Leaf",
                              "ZP" = "Boot", "ZPM" = "Grain",
                              "ZPD" = "Dough")) +
  
  facet_wrap(~ Family, ncol = 3, scales = "free_y") +
  
  labs(
    title = "Major Fe/Zn Transporter Families - Detailed Expression Patterns",
    subtitle = "Individual gene trajectories across development (Genotype Z)",
    x = "Developmental Stage",
    y = "Log2 Fold Change",
    color = "Regulation"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    strip.text = element_text(face = "bold", size = 13),
    strip.background = element_rect(fill = "gray90"),
    panel.grid.minor = element_blank()
  )

print(p4)
dev.off()

cat("✓ Saved: PLOT4_Family_Faceted_Trajectories.pdf\n\n")

# ============================================================================
# PLOT 5: BUBBLE PLOT - EXPRESSION MAGNITUDE
# ============================================================================

cat("=== PLOT 5: EXPRESSION MAGNITUDE BUBBLE PLOT ===\n\n")

bubble_data <- transporters_data %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    abs_logFC = abs(logFC)
  )

pdf("PLOT5_Expression_Magnitude_Bubble.pdf", width = 14, height = 10)

p5 <- ggplot(bubble_data, 
             aes(x = Tissue, y = Family, size = abs_logFC, color = Direction)) +
  
  geom_point(alpha = 0.6) +
  
  scale_size_continuous(range = c(1, 15), name = "Expression\nMagnitude") +
  
  scale_color_manual(
    values = c("Up" = "#2E7D32", "Down" = "#D32F2F"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_x_discrete(labels = c("ZRV" = "Root", "ZLV" = "Leaf",
                              "ZP" = "Booting", "ZPM" = "Grain\nFilling",
                              "ZPD" = "Dough")) +
  
  labs(
    title = "Fe/Zn Transporter Expression Magnitude Across Development",
    subtitle = "Bubble size represents absolute log2 fold change",
    x = "Developmental Stage",
    y = "Transporter Family",
    color = "Regulation"
  ) +
  
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "right",
    axis.text.x = element_text(face = "bold", size = 11),
    axis.text.y = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

print(p5)
dev.off()

cat("✓ Saved: PLOT5_Expression_Magnitude_Bubble.pdf\n\n")

# ============================================================================
# PLOT 6: GRAIN FILLING FOCUS - DETAILED VIEW
# ============================================================================

cat("=== PLOT 6: GRAIN FILLING DETAILED ANALYSIS ===\n\n")

zpm_data <- transporters_data %>%
  dplyr::filter(Tissue == "ZPM") %>%
  dplyr::arrange(desc(abs(logFC))) %>%
  dplyr::mutate(
    Rank = row_number(),
    Gene_Label = paste0(gene_id, " (", Family, ")")
  )

# Top 30 genes
top_zpm <- head(zpm_data, 30)

pdf("PLOT6_GrainFilling_Top_Transporters.pdf", width = 10, height = 12)

p6 <- ggplot(top_zpm, 
             aes(x = reorder(Gene_Label, abs(logFC)), y = logFC, fill = Direction)) +
  
  geom_bar(stat = "identity", color = "black", linewidth = 0.3) +
  
  geom_text(aes(label = round(logFC, 1)), hjust = ifelse(top_zpm$logFC > 0, -0.1, 1.1),
            size = 3, fontface = "bold") +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#757575"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  coord_flip() +
  
  labs(
    title = "Top 30 Fe/Zn Transporters at Grain Filling (ZPM)",
    subtitle = "Genes with highest expression magnitude",
    x = "Gene (Family)",
    y = "Log2 Fold Change",
    fill = "Regulation"
  ) +
  
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top",
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_blank()
  )

print(p6)
dev.off()

cat("✓ Saved: PLOT6_GrainFilling_Top_Transporters.pdf\n\n")

cat("=================================================================\n")
cat("✓ ALL DYNAMIC PLOTS CREATED!\n")
cat("=================================================================\n\n")


# ============================================================================
# ============================================================================
# PUBLICATION-QUALITY Fe/Zn TRANSPORTER VISUALIZATIONS - ERROR-FREE
# Clean, professional alternatives for manuscript figures
# ============================================================================

cat("=================================================================\n")
cat("CREATING PUBLICATION-QUALITY VISUALIZATIONS\n")
cat("=================================================================\n\n")

# Suppress warnings
options(warn = -1)

library(dplyr)
library(ggplot2)
library(tidyr)
library(pheatmap)
library(RColorBrewer)
library(viridis)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main2")

# Load data
transporters_Z <- read.csv("FeZn_Transporters_in_Z_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

cat("Data loaded successfully\n")
cat("Total entries:", nrow(transporters_Z), "\n\n")

# ============================================================================
# ALTERNATIVE 1: CLEAN HEATMAP - FIXED VERSION
# ============================================================================

cat("Creating ALTERNATIVE 1: Clean Annotated Heatmap...\n")

# Prepare heatmap data
heatmap_data <- transporters_Z %>%
  dplyr::group_by(gene_id, Tissue, Family) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Tissue, values_from = logFC, values_fill = 0)

# Get Family info
family_info <- transporters_Z %>%
  dplyr::select(gene_id, Family) %>%
  dplyr::distinct()

# Convert to matrix
heatmap_matrix <- as.matrix(heatmap_data[, c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")])
rownames(heatmap_matrix) <- heatmap_data$gene_id

# Create family annotation - FIXED: no tibble row names
family_annot <- data.frame(
  Family = family_info$Family,
  row.names = family_info$gene_id,
  stringsAsFactors = FALSE
)

# Define family colors
family_colors_clean <- c(
  "YSL" = "#E41A1C",
  "ZIP/IRT" = "#377EB8",
  "NRAMP" = "#4DAF4A",
  "HMA" = "#FF7F00",
  "VIT" = "#984EA3",
  "NAS" = "#A65628",
  "ZIFL" = "#F781BF",
  "FRO" = "#999999",
  "FRDL" = "#66C2A5",
  "MTP/CDF" = "#FC8D62",
  "TOM/NAAT" = "#8DA0CB",
  "DMAS" = "#E78AC3",
  "IREG/FPN" = "#A6D854",
  "OPT" = "#FFD92F",
  "ABC" = "#E5C494",
  "Ferritin" = "#B3B3B3"
)

annot_colors <- list(Family = family_colors_clean)

pdf("ALTERNATIVE_1_Clean_Heatmap.pdf", width = 8, height = 14)

pheatmap::pheatmap(heatmap_matrix,
                   cluster_rows = TRUE,
                   cluster_cols = FALSE,
                   annotation_row = family_annot,
                   annotation_colors = annot_colors,
                   color = colorRampPalette(c("#0571b0", "white", "#ca0020"))(100),
                   breaks = seq(-15, 15, length.out = 101),
                   border_color = NA,
                   fontsize = 7,
                   fontsize_row = 5,
                   fontsize_col = 11,
                   labels_col = c("Root", "Leaf", "Booting", "Grain Filling", "Dough"),
                   main = "Fe/Zn Transporter Expression (Genotype Z)",
                   cellwidth = 25,
                   cellheight = 8,# ============================================================================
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

cat("✓ Saved: PLOT_G1_Family_Trajectories.pdf\n\n")

# ============================================================================
# PLOT G2: DOT PLOT
# ============================================================================

cat("Creating PLOT G2: Comprehensive Dot Plot...\n")

plotG2_data <- transporters_G %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("GRV", "GLV", "GP", "GPM", "GPD")),
    Family = factor(Family, levels = names(family_colors))
  )

pdf("PLOT_G2_DotPlot_Comprehensive.pdf", width = 11, height = 8)

pg2 <- ggplot(plotG2_data, 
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
    guide = guide_colorbar(barwidth = 1.2, barheight = 15,
                          title.position = "top", title.hjust = 0.5)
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
    
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    
    panel.grid.major = element_line(color = "gray90", linewidth = 0.4),
    plot.margin = margin(15, 15, 10, 15)
  )

print(pg2)
dev.off()

cat("✓ Saved: PLOT_G2_DotPlot_Comprehensive.pdf\n\n")

# ============================================================================
# PLOT G3: CRITICAL GENES PANEL
# ============================================================================

cat("Creating PLOT G3: Critical Genes Panel...\n")

critical_genes <- c(
  "Os02g0650300",  # YSL15
  "Os04g0542800",  # YSL16
  "Os03g0290900",  # NRAMP5
  "Os06g0700700",  # HMA2
  "Os03g0307300",  # NAS1
  "Os04g0463400"   # VIT1
)

plotG3_data <- transporters_G %>%
  dplyr::filter(gene_id %in% critical_genes) %>%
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

pdf("PLOT_G3_CriticalGenes_Panel.pdf", width = 13, height = 8)

pg3 <- ggplot(plotG3_data, aes(x = Stage_num, y = logFC, group = 1)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray30", linewidth = 0.5) +
  
  geom_line(aes(color = Function), linewidth = 1.5) +
  geom_point(aes(fill = Function), size = 4.5, shape = 21, color = "black", stroke = 0.8) +
  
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
    strip.text = element_text(face = "bold", size = 15, margin = margin(5, 5, 5, 5)),
    strip.background = element_rect(fill = "gray90", color = "black", linewidth = 0.8),
    
    axis.text = element_text(color = "black", size = 12),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.title.y = element_text(face = "bold", size = 14, margin = margin(r = 10)),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray88", linewidth = 0.3),
    panel.border = element_rect(color = "black", linewidth = 0.8),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  guides(
    color = guide_legend(nrow = 1, override.aes = list(size = 5)),
    fill = guide_legend(nrow = 1, override.aes = list(size = 5))
  )

print(pg3)
dev.off()

cat("✓ Saved: PLOT_G3_CriticalGenes_Panel.pdf\n\n")

# ============================================================================
# PLOT G4: HEATMAP
# ============================================================================

cat("Creating PLOT G4: Supplementary Heatmap...\n")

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

annot_colors_G <- list(Family = family_colors)

pdf("PLOT_G4_Heatmap_Supplementary.pdf", width = 9, height = 16)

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
  legend = TRUE
)

dev.off()

cat("✓ Saved: PLOT_G4_Heatmap_Supplementary.pdf\n\n")

# ============================================================================
# PLOT G5: BAR CHART - GRAIN FILLING
# ============================================================================

cat("Creating PLOT G5: Grain Filling Bar Chart...\n")

plotG5_data <- transporters_G %>%
  dplyr::filter(Tissue == "GPM") %>%
  dplyr::group_by(Family, Direction) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::mutate(
    Count_plot = ifelse(Direction == "Down", -Count, Count),
    Family = factor(Family, levels = names(family_colors))
  )

pdf("PLOT_G5_GrainFilling_BarChart.pdf", width = 9, height = 10)

pg5 <- ggplot(plotG5_data, aes(x = Family, y = Count_plot, fill = Direction)) +
  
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
  
  labs(x = NULL, y = "Number of genes", fill = "Regulation") +
  
  theme_classic(base_size = 15) +
  theme(
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold", size = 15, margin = margin(t = 10)),
    axis.line = element_line(linewidth = 1, color = "black"),
    
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 14),
    
    panel.grid.major.x = element_line(color = "gray88", linewidth = 0.4),
    plot.margin = margin(15, 15, 10, 15)
  )

print(pg5)
dev.off()

cat("✓ Saved: PLOT_G5_GrainFilling_BarChart.pdf\n\n")

# ============================================================================
# FINAL SUMMARY
# ============================================================================

cat("=================================================================\n")
cat("ALL GENOTYPE G PLOTS CREATED!\n")
cat("=================================================================\n\n")

cat("PUBLICATION-READY PLOTS:\n")
cat("  1. PLOT_G1_Family_Trajectories.pdf\n")
cat("  2. PLOT_G2_DotPlot_Comprehensive.pdf\n")
cat("  3. PLOT_G3_CriticalGenes_Panel.pdf\n")
cat("  4. PLOT_G4_Heatmap_Supplementary.pdf\n")
cat("  5. PLOT_G5_GrainFilling_BarChart.pdf\n\n")

cat("NEXT STEPS:\n")
cat("  1. Review all plots\n")
cat("  2. Create Z vs G comparative plots\n")
cat("  3. Prepare manuscript figures\n\n")

cat("=================================================================\n")
cat("✓ GENOTYPE G ANALYSIS COMPLETE!\n")
cat("=================================================================\n\n")
                   treeheight_row = 30,
                   show_rownames = FALSE,
                   legend = TRUE)

dev.off()

cat("✓ Saved: ALTERNATIVE_1_Clean_Heatmap.pdf\n\n")

# ============================================================================
# ALTERNATIVE 2: SIMPLIFIED LINE PLOT - TOP FAMILIES
# ============================================================================

cat("Creating ALTERNATIVE 2: Simplified Family Trajectories...\n")

top_families <- c("YSL", "NRAMP", "HMA", "NAS", "VIT", "ZIP/IRT")

trajectory_clean <- transporters_Z %>%
  dplyr::filter(Family %in% top_families) %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Family = factor(Family, levels = top_families)
  )

pdf("ALTERNATIVE_2_Simplified_Trajectories.pdf", width = 10, height = 6)

p2 <- ggplot(trajectory_clean, 
             aes(x = Tissue, y = Mean_logFC, group = Family, color = Family)) +
  
  geom_line(linewidth = 1.5) +
  geom_point(size = 4, shape = 21, fill = "white", stroke = 1.5) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray30", linewidth = 0.5) +
  
  scale_color_manual(values = family_colors_clean[top_families]) +
  
  scale_x_discrete(labels = c("Root", "Leaf", "Booting", "Grain\nFilling", "Dough")) +
  
  scale_y_continuous(breaks = seq(-10, 15, 5), limits = c(-10, 15)) +
  
  labs(
    x = "Developmental Stage",
    y = expression(bold("Mean Log"[2]*" Fold Change")),
    color = "Family"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold", size = 13),
    axis.line = element_line(linewidth = 0.8),
    legend.position = c(0.15, 0.85),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.5),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3)
  )

print(p2)
dev.off()

cat("✓ Saved: ALTERNATIVE_2_Simplified_Trajectories.pdf\n\n")

# ============================================================================
# ALTERNATIVE 3: PROFESSIONAL BAR CHART - GRAIN FILLING
# ============================================================================

cat("Creating ALTERNATIVE 3: Clean Grain Filling Bar Chart...\n")

gpm_summary <- transporters_Z %>%
  dplyr::filter(Tissue == "ZPM") %>%
  dplyr::group_by(Family, Direction) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::mutate(
    Count_plot = ifelse(Direction == "Down", -Count, Count),
    Family = factor(Family, levels = rev(names(family_colors_clean)))
  )

pdf("ALTERNATIVE_3_GrainFilling_BarChart.pdf", width = 8, height = 10)

p3 <- ggplot(gpm_summary, aes(x = Family, y = Count_plot, fill = Direction)) +
  
  geom_bar(stat = "identity", color = "black", linewidth = 0.3, width = 0.7) +
  
  geom_hline(yintercept = 0, linewidth = 0.8) +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#C62828"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_y_continuous(
    breaks = seq(-15, 20, 5),
    labels = abs(seq(-15, 20, 5))
  ) +
  
  coord_flip() +
  
  labs(
    x = "Transporter Family",
    y = "Number of Genes",
    fill = "Regulation"
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    axis.text = element_text(color = "black", size = 11),
    axis.title = element_text(face = "bold", size = 12),
    axis.line = element_line(linewidth = 0.8),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3)
  )

print(p3)
dev.off()

cat("✓ Saved: ALTERNATIVE_3_GrainFilling_BarChart.pdf\n\n")

# ============================================================================
# ALTERNATIVE 4: PANEL PLOT - CRITICAL GENES
# ============================================================================

cat("Creating ALTERNATIVE 4: Critical Genes Panel Plot...\n")

critical_genes_list <- c(
  "Os02g0650300",  # YSL15
  "Os04g0542800",  # YSL16
  "Os07g0257200",  # NRAMP5
  "Os06g0700700",  # HMA2
  "Os03g0307300",  # NAS1
  "Os04g0463400"   # VIT1
)

critical_clean <- transporters_Z %>%
  dplyr::filter(gene_id %in% critical_genes_list) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Gene_Label = case_when(
      gene_id == "Os02g0650300" ~ "YSL15",
      gene_id == "Os04g0542800" ~ "YSL16",
      gene_id == "Os07g0257200" ~ "NRAMP5",
      gene_id == "Os06g0700700" ~ "HMA2",
      gene_id == "Os03g0307300" ~ "NAS1",
      gene_id == "Os04g0463400" ~ "VIT1"
    ),
    Gene_Function = case_when(
      gene_id %in% c("Os02g0650300", "Os04g0542800") ~ "Grain Loading",
      gene_id == "Os07g0257200" ~ "Fe Uptake",
      gene_id == "Os06g0700700" ~ "Zn Translocation",
      gene_id == "Os03g0307300" ~ "NA Synthesis",
      gene_id == "Os04g0463400" ~ "Fe Storage"
    ),
    Gene_Label = factor(Gene_Label, levels = c("YSL15", "YSL16", "NRAMP5", 
                                               "HMA2", "NAS1", "VIT1"))
  )

pdf("ALTERNATIVE_4_Critical_Genes_Panel.pdf", width = 12, height = 8)

p4 <- ggplot(critical_clean, aes(x = Tissue, y = logFC, group = 1)) +
  
  geom_line(aes(color = Gene_Function), linewidth = 1.2) +
  geom_point(aes(fill = Gene_Function), size = 4, shape = 21, color = "black", stroke = 0.5) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  
  scale_x_discrete(labels = c("Root", "Leaf", "Boot", "Grain", "Dough")) +
  
  facet_wrap(~ Gene_Label, ncol = 3, scales = "free_y") +
  
  labs(
    x = "Developmental Stage",
    y = expression(bold("Log"[2]*" Fold Change")),
    color = "Function",
    fill = "Function"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 10),
    axis.text.y = element_text(color = "black", size = 10),
    axis.title = element_text(face = "bold", size = 12),
    strip.text = element_text(face = "bold", size = 13),
    strip.background = element_rect(fill = "gray95", color = "black"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )

print(p4)
dev.off()

cat("✓ Saved: ALTERNATIVE_4_Critical_Genes_Panel.pdf\n\n")

# ============================================================================
# ALTERNATIVE 5: DOT PLOT - EXPRESSION SUMMARY
# ============================================================================

cat("Creating ALTERNATIVE 5: Clean Dot Plot...\n")

dotplot_data <- transporters_Z %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Family = factor(Family, levels = rev(names(family_colors_clean)))
  )

pdf("ALTERNATIVE_5_DotPlot_Summary.pdf", width = 10, height = 8)

p5 <- ggplot(dotplot_data, 
             aes(x = Tissue, y = Family, size = Count, color = Mean_logFC)) +
  
  geom_point(alpha = 0.8) +
  
  scale_size_continuous(range = c(2, 12), name = "Gene Count") +
  
  scale_color_gradient2(
    low = "#0571b0",
    mid = "white",
    high = "#ca0020",
    midpoint = 0,
    limits = c(-10, 10),
    name = expression(bold("Mean Log"[2]*"FC"))
  ) +
  
  scale_x_discrete(labels = c("Root", "Leaf", "Booting", "Grain\nFilling", "Dough")) +
  
  labs(
    x = "Developmental Stage",
    y = "Transporter Family"
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    axis.text = element_text(color = "black", size = 11),
    axis.title = element_text(face = "bold", size = 12),
    axis.line = element_line(linewidth = 0.8),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )

print(p5)
dev.off()

cat("✓ Saved: ALTERNATIVE_5_DotPlot_Summary.pdf\n\n")

# ============================================================================
# ALTERNATIVE 6: STACKED AREA CHART - REGULATION DYNAMICS
# ============================================================================

cat("Creating ALTERNATIVE 6: Stacked Area Chart...\n")

area_data <- transporters_Z %>%
  dplyr::group_by(Tissue, Direction) %>%
  dplyr::summarise(Count = n_distinct(gene_id), .groups = "drop") %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Direction = factor(Direction, levels = c("Up", "Down"))
  )

pdf("ALTERNATIVE_6_AreaChart_Dynamics.pdf", width = 10, height = 6)

p6 <- ggplot(area_data, aes(x = Tissue, y = Count, fill = Direction, group = Direction)) +
  
  geom_area(alpha = 0.7, color = "black", linewidth = 0.5, position = "stack") +
  
  scale_fill_manual(
    values = c("Up" = "#2E7D32", "Down" = "#C62828"),
    labels = c("Up" = "UP-regulated", "Down" = "DOWN-regulated")
  ) +
  
  scale_x_discrete(labels = c("Root", "Leaf", "Booting", "Grain\nFilling", "Dough")) +
  
  labs(
    x = "Developmental Stage",
    y = "Number of Unique Transporter Genes",
    fill = "Regulation"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold", size = 13),
    axis.line = element_line(linewidth = 0.8),
    legend.position = c(0.15, 0.85),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.5),
    legend.title = element_text(face = "bold", size = 12),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3)
  )

print(p6)
dev.off()

cat("✓ Saved: ALTERNATIVE_6_AreaChart_Dynamics.pdf\n\n")

# ============================================================================
# FINAL SUMMARY
# ============================================================================

cat("=================================================================\n")
cat("PUBLICATION-QUALITY ALTERNATIVES CREATED!\n")
cat("=================================================================\n\n")

cat("CLEAN ALTERNATIVES FOR PUBLICATION:\n\n")
cat("1. ALTERNATIVE_1_Clean_Heatmap.pdf\n")
cat("2. ALTERNATIVE_2_Simplified_Trajectories.pdf\n")
cat("3. ALTERNATIVE_3_GrainFilling_BarChart.pdf\n")
cat("4. ALTERNATIVE_4_Critical_Genes_Panel.pdf\n")
cat("5. ALTERNATIVE_5_DotPlot_Summary.pdf\n")
cat("6. ALTERNATIVE_6_AreaChart_Dynamics.pdf\n\n")

cat("RECOMMENDATIONS:\n")
cat("  Main Figure: ALTERNATIVE_2 or ALTERNATIVE_5\n")
cat("  Supplementary: ALTERNATIVE_1 (complete heatmap)\n")
cat("  Grain filling focus: ALTERNATIVE_3\n")
cat("  Critical genes: ALTERNATIVE_4\n\n")

cat("=================================================================\n")
cat("✓ ALL CLEAN ALTERNATIVES READY - NO ERRORS!\n")
cat("=================================================================\n\n")


# ============================================================================
# FINAL PUBLICATION-READY VISUALIZATIONS
# Professional-quality figures for high-impact journals
# ============================================================================

cat("=================================================================\n")
cat("CREATING FINAL PUBLICATION-READY FIGURES\n")
cat("=================================================================\n\n")

options(warn = -1)

library(dplyr)
library(ggplot2)
library(tidyr)
library(pheatmap)
library(RColorBrewer)
library(scales)
library(grid)
library(gridExtra)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main2")

transporters_Z <- read.csv("FeZn_Transporters_in_Z_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

# Professional color palette
family_colors <- c(
  "YSL" = "#E41A1C", "ZIP/IRT" = "#377EB8", "NRAMP" = "#4DAF4A",
  "HMA" = "#FF7F00", "VIT" = "#984EA3", "NAS" = "#A65628"
)

# ============================================================================
# FIGURE 1: MAIN TEXT - SIMPLIFIED TRAJECTORIES (PUBLICATION QUALITY)
# ============================================================================

cat("Creating FIGURE 1: Main Text Trajectories...\n")

top_families <- c("YSL", "ZIP/IRT", "NRAMP", "HMA", "NAS", "VIT")

fig1_data <- transporters_Z %>%
  dplyr::filter(Family %in% top_families) %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    SE = sd(logFC, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Family = factor(Family, levels = top_families),
    Stage_num = as.numeric(Tissue)
  )

pdf("FIGURE_1_MainText_Trajectories.pdf", width = 10, height = 6)

fig1 <- ggplot(fig1_data, 
               aes(x = Stage_num, y = Mean_logFC, color = Family, group = Family)) +
  
  # Add ribbon for SE (optional - comment out if too cluttered)
  # geom_ribbon(aes(ymin = Mean_logFC - SE, ymax = Mean_logFC + SE, 
  #                 fill = Family), alpha = 0.1, color = NA) +
  
  geom_line(linewidth = 1.8, alpha = 0.9) +
  geom_point(size = 5, shape = 21, fill = "white", stroke = 2) +
  
  geom_hline(yintercept = 0, linetype = "dashed", 
             color = "gray20", linewidth = 0.6) +
  
  scale_color_manual(values = family_colors,
                     name = "Transporter\nFamily") +
  
  scale_x_continuous(
    breaks = 1:5,
    labels = c("Root", "Leaf", "Booting", "Grain\nFilling", "Dough")
  ) +
  
  scale_y_continuous(
    breaks = seq(-10, 15, 5),
    limits = c(-10, 15)
  ) +
  
  labs(
    x = NULL,
    y = expression(bold("Mean log"[2]*" fold change"))
  ) +
  
  theme_classic(base_size = 16) +
  theme(
    # Axes
    axis.text = element_text(color = "black", size = 14),
    axis.title.y = element_text(face = "bold", size = 16, margin = margin(r = 10)),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 1, color = "black"),
    axis.ticks.length = unit(0.2, "cm"),
    
    # Legend
    legend.position = c(0.12, 0.82),
    legend.background = element_rect(fill = "white", color = "black", 
                                     linewidth = 1),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    legend.key.size = unit(0.8, "cm"),
    legend.spacing.y = unit(0.3, "cm"),
    
    # Panel
    panel.grid.major.y = element_line(color = "gray85", linewidth = 0.4),
    panel.grid.major.x = element_blank(),
    
    # Margins
    plot.margin = margin(15, 15, 10, 10)
  ) +
  
  guides(color = guide_legend(override.aes = list(size = 6, stroke = 2)))

print(fig1)
dev.off()

cat("✓ Saved: FIGURE_1_MainText_Trajectories.pdf\n\n")


# ============================================================================
# FIGURE 1: MAIN TEXT TRAJECTORIES - FINAL REFINEMENT
# ============================================================================

# ============================================================================
# FIGURE 1: MAIN TEXT TRAJECTORIES - LEGEND ON TOP CENTER
# ============================================================================
library(dplyr)
library(ggplot2)

setwd("/Users/adfaramin/Desktop/PlantGenomics/main2")

transporters_Z <- read.csv("FeZn_Transporters_in_Z_DEGs_AllTissues.csv",
                           stringsAsFactors = FALSE)

# Professional color palette
family_colors <- c(
  "YSL"    = "#E41A1C",
  "ZIP/IRT" = "#377EB8",
  "NRAMP"  = "#4DAF4A",
  "HMA"    = "#FF7F00",
  "NAS"    = "#A65628",
  "VIT"    = "#984EA3"
)

top_families <- c("YSL", "ZIP/IRT", "NRAMP", "HMA", "NAS", "VIT")

fig1_data <- transporters_Z %>%
  dplyr::filter(Family %in% top_families) %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    SE = sd(logFC, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Family = factor(Family, levels = top_families),
    Stage_num = as.numeric(Tissue)
  )

pdf("FIGURE_1_MainText_Trajectories_FINAL.pdf", width = 10, height = 6)

fig1 <- ggplot(fig1_data,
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
    axis.text       = element_text(color = "black", size = 15, face = "bold"),
    axis.text.x     = element_text(margin = margin(t = 5)),
    axis.title.y    = element_text(face = "bold", size = 17, margin = margin(r = 12)),
    axis.line       = element_line(linewidth = 1.1, color = "black"),
    axis.ticks      = element_line(linewidth = 1, color = "black"),
    axis.ticks.length = unit(0.25, "cm"),
    
    # Legend - TOP CENTER, horizontal layout
    legend.position   = c(0.50, 0.99),   # x=0.50 centres it, y=0.99 pins to top
    legend.justification = c(0.5, 1),    # anchor point is top-centre of the box
    legend.direction  = "horizontal",    # items in a single row
    legend.background = element_rect(fill = "white", color = "black",
                                     linewidth = 1.1),
    legend.title      = element_text(face = "bold", size = 14),
    legend.text       = element_text(size = 13, face = "bold"),
    legend.key.size   = unit(0.9, "cm"),
    legend.spacing.x  = unit(0.3, "cm"),
    legend.margin     = margin(5, 8, 5, 8),
    
    # Panel
    panel.grid.major.y = element_line(color = "gray87", linewidth = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    
    # Extra top margin so the legend box doesn't sit on the plot border
    plot.margin = margin(30, 20, 10, 15)
  ) +
  
  # Legend formatting - horizontal, all 6 in one row
  guides(color = guide_legend(
    nrow = 1,                            # force single row
    override.aes = list(size = 6.5, stroke = 2.5)
  ))

print(fig1)
dev.off()

cat("✓ Created: FIGURE_1_MainText_Trajectories_FINAL.pdf\n")
cat("  - Legend moved to TOP-RIGHT corner\n")
cat("  - Increased line thickness (2pt)\n")
cat("  - Larger points (5.5pt)\n")
cat("  - Bold axis labels\n")
cat("  - Better spacing and margins\n")

# ============================================================================
# FIGURE 2: DOT PLOT - COMPREHENSIVE VIEW (PUBLICATION QUALITY)
# ============================================================================

cat("Creating FIGURE 2: Comprehensive Dot Plot...\n")

fig2_data <- transporters_Z %>%
  dplyr::group_by(Family, Tissue) %>%
  dplyr::summarise(
    Mean_logFC = mean(logFC, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Family = factor(Family, levels = c("YSL", "ZIP/IRT", "NRAMP", "HMA", 
                                       "VIT", "NAS", "ZIFL", "FRO", "FRDL",
                                       "MTP/CDF", "TOM/NAAT", "DMAS", 
                                       "IREG/FPN", "OPT", "ABC", "Ferritin"))
  )

pdf("FIGURE_2_DotPlot_Comprehensive.pdf", width = 11, height = 8)

fig2 <- ggplot(fig2_data, 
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
    labels = c("Root", "Leaf", "Booting", "Grain\nFilling", "Dough"),
    expand = c(0.05, 0.05)
  ) +
  
  scale_y_discrete(limits = rev) +
  
  labs(
    x = NULL,
    y = NULL
  ) +
  
  theme_classic(base_size = 15) +
  theme(
    # Axes
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold", hjust = 1),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    axis.ticks.length = unit(0.15, "cm"),
    
    # Legend
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    legend.box = "vertical",
    legend.spacing.y = unit(0.5, "cm"),
    
    # Panel
    panel.grid.major = element_line(color = "gray90", linewidth = 0.4),
    panel.background = element_rect(fill = "white"),
    
    # Margins
    plot.margin = margin(15, 15, 10, 15)
  )

print(fig2)
dev.off()

cat("✓ Saved: FIGURE_2_DotPlot_Comprehensive.pdf\n\n")

# ============================================================================
# FIGURE 3: CRITICAL GENES - 6 PANEL (PUBLICATION QUALITY)
# ============================================================================

cat("Creating FIGURE 3: Critical Genes Panel...\n")

critical_list <- c("Os02g0650300", "Os04g0542800", "Os07g0257200",
                   "Os06g0700700", "Os03g0307300", "Os04g0463400")

fig3_data <- transporters_Z %>%
  dplyr::filter(gene_id %in% critical_list) %>%
  dplyr::mutate(
    Tissue = factor(Tissue, levels = c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")),
    Gene_Name = case_when(
      gene_id == "Os02g0650300" ~ "YSL15",
      gene_id == "Os04g0542800" ~ "YSL16",
      gene_id == "Os07g0257200" ~ "NRAMP5",
      gene_id == "Os06g0700700" ~ "HMA2",
      gene_id == "Os03g0307300" ~ "NAS1",
      gene_id == "Os04g0463400" ~ "VIT1"
    ),
    Function = case_when(
      gene_id %in% c("Os02g0650300", "Os04g0542800") ~ "Grain loading",
      gene_id == "Os07g0257200" ~ "Fe uptake",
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

pdf("FIGURE_3_CriticalGenes_Panel.pdf", width = 13, height = 8)

fig3 <- ggplot(fig3_data, aes(x = Stage_num, y = logFC, group = 1)) +
  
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
    # Strip (facet labels)
    strip.text = element_text(face = "bold", size = 15, 
                              margin = margin(5, 5, 5, 5)),
    strip.background = element_rect(fill = "gray90", color = "black", 
                                    linewidth = 0.8),
    
    # Axes
    axis.text = element_text(color = "black", size = 12),
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    axis.title.y = element_text(face = "bold", size = 14, 
                                margin = margin(r = 10)),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8),
    
    # Legend
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12),
    legend.key.size = unit(0.7, "cm"),
    legend.box.background = element_rect(color = "black", linewidth = 0.5),
    legend.box.margin = margin(5, 5, 5, 5),
    
    # Panel
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray88", linewidth = 0.3),
    panel.border = element_rect(color = "black", linewidth = 0.8),
    
    # Margins
    plot.margin = margin(10, 10, 10, 10)
  ) +
  
  guides(
    color = guide_legend(nrow = 1, override.aes = list(size = 5)),
    fill = guide_legend(nrow = 1, override.aes = list(size = 5))
  )

print(fig3)
dev.off()

cat("✓ Saved: FIGURE_3_CriticalGenes_Panel.pdf\n\n")

# ============================================================================
# FIGURE S1: HEATMAP - SUPPLEMENTARY (PUBLICATION QUALITY)
# ============================================================================

cat("Creating FIGURE S1: Supplementary Heatmap...\n")

# Prepare data
heatmap_data <- transporters_Z %>%
  dplyr::group_by(gene_id, Tissue, Family) %>%
  dplyr::summarise(logFC = mean(logFC, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = Tissue, values_from = logFC, values_fill = 0)

family_info <- transporters_Z %>%
  dplyr::select(gene_id, Family) %>%
  dplyr::distinct()

heatmap_matrix <- as.matrix(heatmap_data[, c("ZRV", "ZLV", "ZP", "ZPM", "ZPD")])
rownames(heatmap_matrix) <- heatmap_data$gene_id

family_annot <- data.frame(
  Family = family_info$Family,
  row.names = family_info$gene_id,
  stringsAsFactors = FALSE
)

all_family_colors <- c(
  "YSL" = "#E41A1C", "ZIP/IRT" = "#377EB8", "NRAMP" = "#4DAF4A",
  "HMA" = "#FF7F00", "VIT" = "#984EA3", "NAS" = "#A65628",
  "ZIFL" = "#F781BF", "FRO" = "#999999", "FRDL" = "#66C2A5",
  "MTP/CDF" = "#FC8D62", "TOM/NAAT" = "#8DA0CB", "DMAS" = "#E78AC3",
  "IREG/FPN" = "#A6D854", "OPT" = "#FFD92F", "ABC" = "#E5C494",
  "Ferritin" = "#B3B3B3"
)

annot_colors <- list(Family = all_family_colors)

pdf("FIGURE_S1_Heatmap_Supplementary.pdf", width = 9, height = 16)

pheatmap::pheatmap(
  heatmap_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_row = family_annot,
  annotation_colors = annot_colors,
  color = colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(100),
  breaks = seq(-15, 15, length.out = 101),
  border_color = "gray80",
  fontsize = 8,
  fontsize_row = 4,
  fontsize_col = 13,
  labels_col = c("Root", "Leaf", "Booting", "Grain\nFilling", "Dough"),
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

cat("✓ Saved: FIGURE_S1_Heatmap_Supplementary.pdf\n\n")

# ============================================================================
# FIGURE S2: BAR CHART - GRAIN FILLING (PUBLICATION QUALITY)
# ============================================================================

cat("Creating FIGURE S2: Grain Filling Bar Chart...\n")

figs2_data <- transporters_Z %>%
  dplyr::filter(Tissue == "ZPM") %>%
  dplyr::group_by(Family, Direction) %>%
  dplyr::summarise(Count = n(), .groups = "drop") %>%
  dplyr::mutate(
    Count_plot = ifelse(Direction == "Down", -Count, Count),
    Family = factor(Family, levels = c("YSL", "ZIP/IRT", "NRAMP", "HMA", 
                                       "VIT", "NAS", "ZIFL", "FRO", "FRDL",
                                       "MTP/CDF", "TOM/NAAT", "DMAS", 
                                       "IREG/FPN", "OPT", "ABC", "Ferritin"))
  )

pdf("FIGURE_S2_GrainFilling_BarChart.pdf", width = 9, height = 10)

figs2 <- ggplot(figs2_data, aes(x = Family, y = Count_plot, fill = Direction)) +
  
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
    # Axes
    axis.text = element_text(color = "black", size = 13),
    axis.text.y = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold", size = 15, 
                                margin = margin(t = 10)),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 0.8),
    axis.ticks.length = unit(0.15, "cm"),
    
    # Legend
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 13),
    legend.key.size = unit(0.8, "cm"),
    legend.background = element_rect(color = "black", linewidth = 0.5),
    legend.margin = margin(5, 5, 5, 5),
    
    # Panel
    panel.grid.major.x = element_line(color = "gray88", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    
    # Margins
    plot.margin = margin(15, 15, 10, 15)
  )

print(figs2)
dev.off()

cat("✓ Saved: FIGURE_S2_GrainFilling_BarChart.pdf\n\n")

# ============================================================================
# SUMMARY
# ============================================================================

cat("=================================================================\n")
cat("FINAL PUBLICATION-READY FIGURES CREATED!\n")
cat("=================================================================\n\n")

cat("MAIN TEXT FIGURES:\n")
cat("  FIGURE_1_MainText_Trajectories.pdf      → Line plot (6 families)\n")
cat("  FIGURE_2_DotPlot_Comprehensive.pdf      → Dot plot (all families)\n")
cat("  FIGURE_3_CriticalGenes_Panel.pdf        → Critical genes (6 panels)\n\n")

cat("SUPPLEMENTARY FIGURES:\n")
cat("  FIGURE_S1_Heatmap_Supplementary.pdf     → Complete heatmap\n")
cat("  FIGURE_S2_GrainFilling_BarChart.pdf     → Grain filling focus\n\n")

cat("IMPROVEMENTS:\n")
cat("  ✓ Thicker lines and larger points\n")
cat("  ✓ Bold axis titles and labels\n")
cat("  ✓ Professional color schemes\n")
cat("  ✓ Better spacing and margins\n")
cat("  ✓ Cleaner legends with borders\n")
cat("  ✓ Grid lines for readability\n")
cat("  ✓ Proper mathematical notation (log₂)\n\n")

cat("=================================================================\n")
cat("✓ READY FOR NATURE/SCIENCE/CELL SUBMISSION!\n")
cat("=================================================================\n\n")

options(warn = 0)
# Reset warnings
options(warn = 0)

