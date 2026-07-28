######TF Analysis for UP genes 
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics/rice/DEG")
up_ZLV <- read.csv("STUDY4/tables/STUDY4_up_adjusted_p_0.05_FC_1.5.csv")
up_ZRV <- read.csv("STUDY5/tables/STUDY5_up_adjusted_p_0.05_FC_1.5.csv")
up_ZP  <- read.csv("STUDY6/tables/STUDY6_up_adjusted_p_0.05_FC_1.5.csv")
up_ZPM <- read.csv("STUDY7/tables/STUDY7_up_adjusted_p_0.05_FC_1.5.csv")
up_ZPD <- read.csv("STUDY8/tables/STUDY8_up_adjusted_p_0.05_FC_1.5.csv")
###### Down files for Z
# ── Z genotype DOWN ──────────────────────────────────────────
down_ZLV <- read.csv("STUDY4/tables/STUDY4_down_adjusted_p_0.05_FC_1.5.csv")
down_ZRV <- read.csv("STUDY5/tables/STUDY5_down_adjusted_p_0.05_FC_1.5.csv")
down_ZP  <- read.csv("STUDY6/tables/STUDY6_down_adjusted_p_0.05_FC_1.5.csv")
down_ZPM <- read.csv("STUDY7/tables/STUDY7_down_adjusted_p_0.05_FC_1.5.csv")
down_ZPD <- read.csv("STUDY8/tables/STUDY8_down_adjusted_p_0.05_FC_1.5.csv")

# ── G genotype UP ────────────────────────────────────────────
up_GLV   <- read.csv("STUDY10/tables/STUDY10_up_adjusted_p_0.05_FC_1.5.csv")
up_GP    <- read.csv("STUDY11/tables/STUDY11_up_adjusted_p_0.05_FC_1.5.csv")
up_GRV   <- read.csv("STUDY12/tables/STUDY12_up_adjusted_p_0.05_FC_1.5.csv")
up_GPM   <- read.csv("STUDY13/tables/STUDY13_up_adjusted_p_0.05_FC_1.5.csv")
up_GPD   <- read.csv("STUDY14/tables/STUDY14_up_adjusted_p_0.05_FC_1.5.csv")

# ── G genotype DOWN ──────────────────────────────────────────
down_GLV <- read.csv("STUDY10/tables/STUDY10_down_adjusted_p_0.05_FC_1.5.csv")
down_GP  <- read.csv("STUDY11/tables/STUDY11_down_adjusted_p_0.05_FC_1.5.csv")
down_GRV <- read.csv("STUDY12/tables/STUDY12_down_adjusted_p_0.05_FC_1.5.csv")
down_GPM <- read.csv("STUDY13/tables/STUDY13_down_adjusted_p_0.05_FC_1.5.csv")
down_GPD <- read.csv("STUDY14/tables/STUDY14_down_adjusted_p_0.05_FC_1.5.csv")

# Quick sanity check — should print 20 rows
loaded <- data.frame(
  object = c("up_ZLV","up_ZRV","up_ZP","up_ZPM","up_ZPD",
             "down_ZLV","down_ZRV","down_ZP","down_ZPM","down_ZPD",
             "up_GLV","up_GP","up_GRV","up_GPM","up_GPD",
             "down_GLV","down_GP","down_GRV","down_GPM","down_GPD"),
  rows   = c(nrow(up_ZLV),nrow(up_ZRV),nrow(up_ZP),nrow(up_ZPM),nrow(up_ZPD),
             nrow(down_ZLV),nrow(down_ZRV),nrow(down_ZP),nrow(down_ZPM),nrow(down_ZPD),
             nrow(up_GLV),nrow(up_GP),nrow(up_GRV),nrow(up_GPM),nrow(up_GPD),
             nrow(down_GLV),nrow(down_GP),nrow(down_GRV),nrow(down_GPM),nrow(down_GPD))
)
print(loaded)
####Load tf_rap and tf_list_rap
getwd()
setwd("/Users/adfaramin/Desktop/PlantGenomics")
list.files()
tf_rap <- readRDS("tf_rap_annotation.rds")
tf_list_rap <- readRDS("tf_list_rap_vector.rds")
# ============================================================
# STEP 1 — Filter TF-DEGs using RAP-DB annotation
# ============================================================

# Check structure first (paste output here if unsure)
head(tf_rap, 3)
head(tf_list_rap, 5)
length(tf_list_rap)   # should be ~3000+ rice TF gene IDs
colnames(tf_rap)      # likely: gene_id, family, or similar
# ============================================================
# STEP 1 — Filter TF-DEGs using RAP-DB annotation
# gene_id in DEG files matches RAP_ID in tf_rap
# ============================================================

library(dplyr)

# Filter function using RAP ID vector
filter_TFs <- function(deg_df) {
  deg_df %>%
    filter(gene_id %in% tf_list_rap) %>%
    distinct(gene_id, .keep_all = TRUE)
}
# ── Z genotype ───────────────────────────────────────────────
tf_up_ZLV  <- filter_TFs(up_ZLV)
tf_up_ZRV  <- filter_TFs(up_ZRV)
tf_up_ZP   <- filter_TFs(up_ZP)
tf_up_ZPM  <- filter_TFs(up_ZPM)
tf_up_ZPD  <- filter_TFs(up_ZPD)

tf_down_ZLV <- filter_TFs(down_ZLV)
tf_down_ZRV <- filter_TFs(down_ZRV)
tf_down_ZP  <- filter_TFs(down_ZP)
tf_down_ZPM <- filter_TFs(down_ZPM)
tf_down_ZPD <- filter_TFs(down_ZPD)
# ── G genotype ───────────────────────────────────────────────
tf_up_GLV  <- filter_TFs(up_GLV)
tf_up_GRV  <- filter_TFs(up_GRV)
tf_up_GP   <- filter_TFs(up_GP)
tf_up_GPM  <- filter_TFs(up_GPM)
tf_up_GPD  <- filter_TFs(up_GPD)

tf_down_GLV <- filter_TFs(down_GLV)
tf_down_GRV <- filter_TFs(down_GRV)
tf_down_GP  <- filter_TFs(down_GP)
tf_down_GPM <- filter_TFs(down_GPM)
tf_down_GPD <- filter_TFs(down_GPD)
# ── Sanity check ─────────────────────────────────────────────
tf_check <- data.frame(
  study   = c("ZLV","ZRV","ZP","ZPM","ZPD",
              "GLV","GRV","GP","GPM","GPD"),
  TF_UP   = c(nrow(tf_up_ZLV),  nrow(tf_up_ZRV),  nrow(tf_up_ZP),
              nrow(tf_up_ZPM),  nrow(tf_up_ZPD),
              nrow(tf_up_GLV),  nrow(tf_up_GRV),  nrow(tf_up_GP),
              nrow(tf_up_GPM),  nrow(tf_up_GPD)),
  TF_DOWN = c(nrow(tf_down_ZLV), nrow(tf_down_ZRV), nrow(tf_down_ZP),
              nrow(tf_down_ZPM), nrow(tf_down_ZPD),
              nrow(tf_down_GLV), nrow(tf_down_GRV), nrow(tf_down_GP),
              nrow(tf_down_GPM), nrow(tf_down_GPD))
)
print(tf_check)
# ============================================================
# STEP 2 — Add TF family annotation
# Join on RAP_ID from tf_rap
# ============================================================

# Select only what we need from tf_rap
tf_anno <- tf_rap %>%
  select(RAP_ID, Family) %>%
  distinct(RAP_ID, .keep_all = TRUE)

add_family <- function(tf_deg_df) {
  tf_deg_df %>%
    left_join(tf_anno, by = c("gene_id" = "RAP_ID"))
}
# Apply to all 20 filtered sets
tf_up_ZLV  <- add_family(tf_up_ZLV);  tf_up_ZRV  <- add_family(tf_up_ZRV)
tf_up_ZP   <- add_family(tf_up_ZP);   tf_up_ZPM  <- add_family(tf_up_ZPM)
tf_up_ZPD  <- add_family(tf_up_ZPD)

tf_down_ZLV <- add_family(tf_down_ZLV); tf_down_ZRV <- add_family(tf_down_ZRV)
tf_down_ZP  <- add_family(tf_down_ZP);  tf_down_ZPM <- add_family(tf_down_ZPM)
tf_down_ZPD <- add_family(tf_down_ZPD)

tf_up_GLV  <- add_family(tf_up_GLV);  tf_up_GRV  <- add_family(tf_up_GRV)
tf_up_GP   <- add_family(tf_up_GP);   tf_up_GPM  <- add_family(tf_up_GPM)
tf_up_GPD  <- add_family(tf_up_GPD)

tf_down_GLV <- add_family(tf_down_GLV); tf_down_GRV <- add_family(tf_down_GRV)
tf_down_GP  <- add_family(tf_down_GP);  tf_down_GPM <- add_family(tf_down_GPM)
tf_down_GPD <- add_family(tf_down_GPD)
# Quick check — family column should now be populated
head(tf_up_ZLV[, c("gene_id","gene_name","logFC","FDR","Family")], 5)
# ============================================================
# STEP 3 — Build master TF-DEG table
# ============================================================

make_master <- function(df, study, genotype, tissue, direction) {
  df %>%
    mutate(study     = study,
           genotype  = genotype,
           tissue    = tissue,
           direction = direction)
}
master_tf <- bind_rows(
  # Z UP
  make_master(tf_up_ZLV,  "ZLV", "Zag-V9", "Leaf",        "UP"),
  make_master(tf_up_ZRV,  "ZRV", "Zag-V9", "Root",        "UP"),
  make_master(tf_up_ZP,   "ZP",  "Zag-V9", "Panicle",     "UP"),
  make_master(tf_up_ZPM,  "ZPM", "Zag-V9", "Pan. mature", "UP"),
  make_master(tf_up_ZPD,  "ZPD", "Zag-V9", "Pan. dev.",   "UP"),
  # Z DOWN
  make_master(tf_down_ZLV, "ZLV", "Zag-V9", "Leaf",        "DOWN"),
  make_master(tf_down_ZRV, "ZRV", "Zag-V9", "Root",        "DOWN"),
  make_master(tf_down_ZP,  "ZP",  "Zag-V9", "Panicle",     "DOWN"),
  make_master(tf_down_ZPM, "ZPM", "Zag-V9", "Pan. mature", "DOWN"),
  make_master(tf_down_ZPD, "ZPD", "Zag-V9", "Pan. dev.",   "DOWN"),
  # G UP
  make_master(tf_up_GLV,  "GLV", "GS-74", "Leaf",        "UP"),
  make_master(tf_up_GRV,  "GRV", "GS-74", "Root",        "UP"),
  make_master(tf_up_GP,   "GP",  "GS-74", "Panicle",     "UP"),
  make_master(tf_up_GPM,  "GPM", "GS-74", "Pan. mature", "UP"),
  make_master(tf_up_GPD,  "GPD", "GS-74", "Pan. dev.",   "UP"),
  # G DOWN
  make_master(tf_down_GLV, "GLV", "GS-74", "Leaf",        "DOWN"),
  make_master(tf_down_GRV, "GRV", "GS-74", "Root",        "DOWN"),
  make_master(tf_down_GP,  "GP",  "GS-74", "Panicle",     "DOWN"),
  make_master(tf_down_GPM, "GPM", "GS-74", "Pan. mature", "DOWN"),
  make_master(tf_down_GPD, "GPD", "GS-74", "Pan. dev.",   "DOWN")
)

dim(master_tf)
head(master_tf)
write.csv(master_tf, "master_TF_DEGs_all_studies.csv", row.names = FALSE)
message("master_tf saved — ", nrow(master_tf), " TF-DEG records")
# Keep only essential columns before binding
keep_cols <- c("gene_id", "gene_name", "logFC", "FDR", "Family")

clean_df <- function(df, study, genotype, tissue, direction) {
  df %>%
    select(any_of(keep_cols)) %>%
    mutate(
      study     = study,
      genotype  = genotype,
      tissue    = tissue,
      direction = direction
    )
}

master_tf <- bind_rows(
  # Z UP
  clean_df(tf_up_ZLV,  "ZLV", "Zag-V9", "Leaf",        "UP"),
  clean_df(tf_up_ZRV,  "ZRV", "Zag-V9", "Root",        "UP"),
  clean_df(tf_up_ZP,   "ZP",  "Zag-V9", "Panicle",     "UP"),
  clean_df(tf_up_ZPM,  "ZPM", "Zag-V9", "Pan. mature", "UP"),
  clean_df(tf_up_ZPD,  "ZPD", "Zag-V9", "Pan. dev.",   "UP"),
  # Z DOWN
  clean_df(tf_down_ZLV, "ZLV", "Zag-V9", "Leaf",        "DOWN"),
  clean_df(tf_down_ZRV, "ZRV", "Zag-V9", "Root",        "DOWN"),
  clean_df(tf_down_ZP,  "ZP",  "Zag-V9", "Panicle",     "DOWN"),
  clean_df(tf_down_ZPM, "ZPM", "Zag-V9", "Pan. mature", "DOWN"),
  clean_df(tf_down_ZPD, "ZPD", "Zag-V9", "Pan. dev.",   "DOWN"),
  # G UP
  clean_df(tf_up_GLV,  "GLV", "GS-74", "Leaf",        "UP"),
  clean_df(tf_up_GRV,  "GRV", "GS-74", "Root",        "UP"),
  clean_df(tf_up_GP,   "GP",  "GS-74", "Panicle",     "UP"),
  clean_df(tf_up_GPM,  "GPM", "GS-74", "Pan. mature", "UP"),
  clean_df(tf_up_GPD,  "GPD", "GS-74", "Pan. dev.",   "UP"),
  # G DOWN
  clean_df(tf_down_GLV, "GLV", "GS-74", "Leaf",        "DOWN"),
  clean_df(tf_down_GRV, "GRV", "GS-74", "Root",        "DOWN"),
  clean_df(tf_down_GP,  "GP",  "GS-74", "Panicle",     "DOWN"),
  clean_df(tf_down_GPM, "GPM", "GS-74", "Pan. mature", "DOWN"),
  clean_df(tf_down_GPD, "GPD", "GS-74", "Pan. dev.",   "DOWN")
)

dim(master_tf)
head(master_tf)
write.csv(master_tf, "master_TF_DEGs_all_studies.csv", row.names = FALSE)
message("master_tf saved — ", nrow(master_tf), " TF-DEG records")
# ============================================================
# STEP 4 — Core TF sets (consistent across all tissues)
# ============================================================

# Z core UP — gene IDs present in all 5 Z tissues
z_core_up <- Reduce(intersect, list(
  tf_up_ZLV$gene_id, tf_up_ZRV$gene_id, tf_up_ZP$gene_id,
  tf_up_ZPM$gene_id, tf_up_ZPD$gene_id
))

# Z core DOWN
z_core_down <- Reduce(intersect, list(
  tf_down_ZLV$gene_id, tf_down_ZRV$gene_id, tf_down_ZP$gene_id,
  tf_down_ZPM$gene_id, tf_down_ZPD$gene_id
))
# G core UP
g_core_up <- Reduce(intersect, list(
  tf_up_GLV$gene_id, tf_up_GRV$gene_id, tf_up_GP$gene_id,
  tf_up_GPM$gene_id, tf_up_GPD$gene_id
))

# G core DOWN
g_core_down <- Reduce(intersect, list(
  tf_down_GLV$gene_id, tf_down_GRV$gene_id, tf_down_GP$gene_id,
  tf_down_GPM$gene_id, tf_down_GPD$gene_id
))
message("Z core UP TFs:   ", length(z_core_up))
message("Z core DOWN TFs: ", length(z_core_down))
message("G core UP TFs:   ", length(g_core_up))
message("G core DOWN TFs: ", length(g_core_down))
# ============================================================
# STEP 5 — Opposite-regulated TFs (UP-Z / DOWN-G)
# ============================================================

tissue_pairs <- list(
  "Leaf"        = list(z_up = tf_up_ZLV,  z_down = tf_down_ZLV,
                       g_up = tf_up_GLV,  g_down = tf_down_GLV),
  "Root"        = list(z_up = tf_up_ZRV,  z_down = tf_down_ZRV,
                       g_up = tf_up_GRV,  g_down = tf_down_GRV),
  "Panicle"     = list(z_up = tf_up_ZP,   z_down = tf_down_ZP,
                       g_up = tf_up_GP,   g_down = tf_down_GP),
  "Pan. mature" = list(z_up = tf_up_ZPM,  z_down = tf_down_ZPM,
                       g_up = tf_up_GPM,  g_down = tf_down_GPM),
  "Pan. dev."   = list(z_up = tf_up_ZPD,  z_down = tf_down_ZPD,
                       g_up = tf_up_GPD,  g_down = tf_down_GPD)
)

# Summary table per tissue
opp_summary <- bind_rows(lapply(names(tissue_pairs), function(tiss) {
  p <- tissue_pairs[[tiss]]
  data.frame(
    tissue      = tiss,
    shared_UP   = length(intersect(p$z_up$gene_id,   p$g_up$gene_id)),
    shared_DOWN = length(intersect(p$z_down$gene_id, p$g_down$gene_id)),
    UP_Z_DOWN_G = length(intersect(p$z_up$gene_id,   p$g_down$gene_id)),
    DOWN_Z_UP_G = length(intersect(p$z_down$gene_id, p$g_up$gene_id))
  )
}))

print(opp_summary)

# Count how many tissues each UP-Z/DOWN-G TF appears in
opp_gene_list <- unlist(lapply(names(tissue_pairs), function(tiss) {
  p <- tissue_pairs[[tiss]]
  intersect(p$z_up$gene_id, p$g_down$gene_id)
}))

opp_counts <- as.data.frame(table(opp_gene_list)) %>%
  rename(gene_id = opp_gene_list, n_tissues = Freq) %>%
  mutate(n_tissues = as.integer(n_tissues)) %>%
  arrange(desc(n_tissues)) %>%
  left_join(tf_anno, by = c("gene_id" = "RAP_ID")) %>%
  left_join(
    master_tf %>% distinct(gene_id, gene_name),
    by = "gene_id"
  )

message("UP-Z/DOWN-G in >= 2 tissues: ", sum(opp_counts$n_tissues >= 2))
message("UP-Z/DOWN-G in >= 3 tissues: ", sum(opp_counts$n_tissues >= 3))
message("UP-Z/DOWN-G in >= 4 tissues: ", sum(opp_counts$n_tissues >= 4))
message("UP-Z/DOWN-G in all 5 tissues: ", sum(opp_counts$n_tissues == 5))

opp_top5 <- opp_counts %>% filter(n_tissues == 5)
print(opp_top5)

write.csv(opp_counts, "june/TF_opposite_UP_Z_DOWN_G_all.csv",      row.names = FALSE)
write.csv(opp_top5,   "june/TF_opposite_UP_Z_DOWN_G_5tissues.csv", row.names = FALSE)
# ============================================================
# STEP 5 — Opposite-regulated TFs (UP-Z / DOWN-G)
# ============================================================

tissue_pairs <- list(
  "Leaf"        = list(z_up = tf_up_ZLV,  z_down = tf_down_ZLV,
                       g_up = tf_up_GLV,  g_down = tf_down_GLV),
  "Root"        = list(z_up = tf_up_ZRV,  z_down = tf_down_ZRV,
                       g_up = tf_up_GRV,  g_down = tf_down_GRV),
  "Panicle"     = list(z_up = tf_up_ZP,   z_down = tf_down_ZP,
                       g_up = tf_up_GP,   g_down = tf_down_GP),
  "Pan. mature" = list(z_up = tf_up_ZPM,  z_down = tf_down_ZPM,
                       g_up = tf_up_GPM,  g_down = tf_down_GPM),
  "Pan. dev."   = list(z_up = tf_up_ZPD,  z_down = tf_down_ZPD,
                       g_up = tf_up_GPD,  g_down = tf_down_GPD)
)

# Summary table per tissue
opp_summary <- bind_rows(lapply(names(tissue_pairs), function(tiss) {
  p <- tissue_pairs[[tiss]]
  data.frame(
    tissue      = tiss,
    shared_UP   = length(intersect(p$z_up$gene_id,   p$g_up$gene_id)),
    shared_DOWN = length(intersect(p$z_down$gene_id, p$g_down$gene_id)),
    UP_Z_DOWN_G = length(intersect(p$z_up$gene_id,   p$g_down$gene_id)),
    DOWN_Z_UP_G = length(intersect(p$z_down$gene_id, p$g_up$gene_id))
  )
}))

print(opp_summary)

# Count how many tissues each UP-Z/DOWN-G TF appears in
opp_gene_list <- unlist(lapply(names(tissue_pairs), function(tiss) {
  p <- tissue_pairs[[tiss]]
  intersect(p$z_up$gene_id, p$g_down$gene_id)
}))

opp_counts <- as.data.frame(table(opp_gene_list)) %>%
  rename(gene_id = opp_gene_list, n_tissues = Freq) %>%
  mutate(n_tissues = as.integer(n_tissues)) %>%
  arrange(desc(n_tissues)) %>%
  left_join(tf_anno, by = c("gene_id" = "RAP_ID")) %>%
  left_join(
    master_tf %>% distinct(gene_id, gene_name),
    by = "gene_id"
  )

message("UP-Z/DOWN-G in >= 2 tissues: ", sum(opp_counts$n_tissues >= 2))
message("UP-Z/DOWN-G in >= 3 tissues: ", sum(opp_counts$n_tissues >= 3))
message("UP-Z/DOWN-G in >= 4 tissues: ", sum(opp_counts$n_tissues >= 4))
message("UP-Z/DOWN-G in all 5 tissues: ", sum(opp_counts$n_tissues == 5))

opp_top5 <- opp_counts %>% filter(n_tissues == 5)
print(opp_top5)

write.csv(opp_counts, "june/TF_opposite_UP_Z_DOWN_G_all.csv",      row.names = FALSE)
write.csv(opp_top5,   "june/TF_opposite_UP_Z_DOWN_G_5tissues.csv", row.names = FALSE)
print(opp_summary)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)

# ============================================================
# FIGURE 1 — Z vs G Side-by-Side TF Bar Plot
# ============================================================

tf_bar <- master_tf %>%
  group_by(genotype, tissue, direction) %>%
  summarise(count = n_distinct(gene_id), .groups = "drop") %>%
  mutate(
    count_plot = ifelse(direction == "DOWN", -count, count),
    tissue = factor(tissue,
                    levels = c("Leaf","Root","Panicle","Pan. mature","Pan. dev.")),
    group = factor(paste(genotype, direction, sep = "_"),
                   levels = c("Zag-V9_UP","Zag-V9_DOWN","GS-74_UP","GS-74_DOWN"))
  )

fill_cols <- c(
  "Zag-V9_UP"   = "#2171B5",
  "Zag-V9_DOWN" = "#6BAED6",
  "GS-74_UP"    = "#CB181D",
  "GS-74_DOWN"  = "#FB6A4A"
)

p1 <- ggplot(tf_bar, aes(x = tissue, y = count_plot, fill = group)) +
  geom_bar(stat = "identity",
           position = position_dodge(width = 0.75),
           width = 0.65, colour = "white", linewidth = 0.3) +
  geom_text(aes(
    label = count,
    y     = ifelse(count_plot >= 0, count_plot + 8, count_plot - 8),
    vjust = ifelse(count_plot >= 0, 0, 1)),
    position = position_dodge(width = 0.75),
    size = 2.8, colour = "grey25") +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.5) +
  scale_fill_manual(
    values = fill_cols,
    labels = c("Zag-V9 UP","Zag-V9 DOWN","GS-74 UP","GS-74 DOWN"),
    name = NULL) +
  scale_y_continuous(labels = abs,
                     name = "Number of TF genes") +
  annotate("text", x = 0.38, y =  500, label = "UP-regulated",
           size = 3.2, colour = "grey45", fontface = "italic") +
  annotate("text", x = 0.38, y = -400, label = "DOWN-regulated",
           size = 3.2, colour = "grey45", fontface = "italic") +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x        = element_text(angle = 35, hjust = 1, size = 11),
    axis.title.x       = element_blank(),
    legend.position    = "top",
    legend.text        = element_text(size = 11),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.4),
    plot.title         = element_text(size = 13, face = "bold", hjust = 0.5)
  ) +
  labs(title = "Differentially expressed TFs in Zag-V9 and GS-74 across tissues")

ggsave("june/Fig1_ZvsG_TF_barplot.pdf", p1, width = 9, height = 6, device = "pdf")
ggsave("june/Fig1_ZvsG_TF_barplot.png", p1, width = 9, height = 6, dpi = 300)
message("Figure 1 saved")


# ============================================================
# FIGURE 2 — TF Family Heatmap (UP and DOWN separately)
# ============================================================

# --- UP heatmap ---
fam_up <- master_tf %>%
  filter(direction == "UP") %>%
  group_by(Family, study) %>%
  summarise(n = n_distinct(gene_id), .groups = "drop") %>%
  mutate(study = factor(study,
                        levels = c("ZLV","ZRV","ZP","ZPM","ZPD",
                                   "GLV","GRV","GP","GPM","GPD")))

p2a <- ggplot(fam_up, aes(x = study, y = reorder(Family, n), fill = n)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            size = 2.8, colour = "white") +
  scale_fill_gradientn(
    colours = c("#EFF3FF","#BDD7E7","#6BAED6","#2171B5","#08306B"),
    name = "No. of TFs", na.value = "grey95") +
  scale_x_discrete(labels = c("ZLV","ZRV","ZP","ZPM","ZPD",
                              "GLV","GRV","GP","GPM","GPD")) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x  = element_text(angle = 40, hjust = 1, size = 10),
    axis.text.y  = element_text(size = 10),
    axis.title   = element_blank(),
    legend.position = "right",
    plot.title   = element_text(size = 12, face = "bold", hjust = 0.5)
  ) +
  labs(title = "UP-regulated TF families — Zag-V9 and GS-74")

ggsave("june/Fig2a_TF_family_heatmap_UP.pdf",  p2a, width = 9, height = 9,  device = "pdf")
ggsave("june/Fig2a_TF_family_heatmap_UP.png",  p2a, width = 9, height = 9,  dpi = 300)

# --- DOWN heatmap ---
fam_down <- master_tf %>%
  filter(direction == "DOWN") %>%
  group_by(Family, study) %>%
  summarise(n = n_distinct(gene_id), .groups = "drop") %>%
  mutate(study = factor(study,
                        levels = c("ZLV","ZRV","ZP","ZPM","ZPD",
                                   "GLV","GRV","GP","GPM","GPD")))

p2b <- ggplot(fam_down, aes(x = study, y = reorder(Family, n), fill = n)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            size = 2.8, colour = "white") +
  scale_fill_gradientn(
    colours = c("#FFF5F0","#FCBBA1","#FB6A4A","#CB181D","#67000D"),
    name = "No. of TFs", na.value = "grey95") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x  = element_text(angle = 40, hjust = 1, size = 10),
    axis.text.y  = element_text(size = 10),
    axis.title   = element_blank(),
    legend.position = "right",
    plot.title   = element_text(size = 12, face = "bold", hjust = 0.5)
  ) +
  labs(title = "DOWN-regulated TF families — Zag-V9 and GS-74")

ggsave("june/Fig2b_TF_family_heatmap_DOWN.pdf", p2b, width = 9, height = 9, device = "pdf")
ggsave("june/Fig2b_TF_family_heatmap_DOWN.png", p2b, width = 9, height = 9, dpi = 300)
message("Figure 2 saved")


# ============================================================
# FIGURE 3 — Cross-Genotype Stacked Bar (from opp_summary)
# ============================================================

opp_long <- opp_summary %>%
  pivot_longer(cols = c(shared_UP, shared_DOWN, UP_Z_DOWN_G, DOWN_Z_UP_G),
               names_to = "category", values_to = "count") %>%
  mutate(
    tissue = factor(tissue,
                    levels = c("Leaf","Root","Panicle","Pan. mature","Pan. dev.")),
    category = factor(category,
                      levels = c("shared_UP","UP_Z_DOWN_G","DOWN_Z_UP_G","shared_DOWN"),
                      labels = c("Shared UP","UP Zag-V9 / DOWN GS-74",
                                 "DOWN Zag-V9 / UP GS-74","Shared DOWN"))
  )

stack_cols <- c(
  "Shared UP"              = "#2171B5",
  "UP Zag-V9 / DOWN GS-74" = "#CB181D",
  "DOWN Zag-V9 / UP GS-74" = "#B4B2A9",
  "Shared DOWN"            = "#238B45"
)

p3 <- ggplot(opp_long, aes(x = tissue, y = count, fill = category)) +
  geom_bar(stat = "identity", position = "stack",
           width = 0.65, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = count),
            position = position_stack(vjust = 0.5),
            size = 3, colour = "white", fontface = "bold") +
  scale_fill_manual(values = stack_cols, name = NULL) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x     = element_text(angle = 35, hjust = 1, size = 11),
    axis.title.x    = element_blank(),
    axis.title.y    = element_text(size = 12),
    legend.position = "top",
    legend.text     = element_text(size = 10),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.4),
    plot.title      = element_text(size = 13, face = "bold", hjust = 0.5)
  ) +
  labs(y     = "Number of TF genes",
       title = "Cross-genotype TF regulation across matched tissues")

ggsave("june/Fig3_crossgenotype_stacked_bar.pdf", p3, width = 8, height = 6, device = "pdf")
ggsave("june/Fig3_crossgenotype_stacked_bar.png", p3, width = 8, height = 6, dpi = 300)
message("Figure 3 saved")


# ============================================================
# FIGURE 4 — logFC Scatter Plot Z vs G per matched tissue
# ============================================================

# Build matched logFC table per tissue
scatter_list <- lapply(names(tissue_pairs), function(tiss) {
  p     <- tissue_pairs[[tiss]]
  z_all <- bind_rows(
    p$z_up   %>% select(gene_id, Family, gene_name, logFC) %>% mutate(dir_z = "UP"),
    p$z_down %>% select(gene_id, Family, gene_name, logFC) %>% mutate(dir_z = "DOWN")
  ) %>% rename(logFC_Z = logFC)
  
  g_all <- bind_rows(
    p$g_up   %>% select(gene_id, logFC) %>% mutate(dir_g = "UP"),
    p$g_down %>% select(gene_id, logFC) %>% mutate(dir_g = "DOWN")
  ) %>% rename(logFC_G = logFC)
  
  inner_join(z_all, g_all, by = "gene_id") %>%
    mutate(
      tissue    = tiss,
      quad      = case_when(
        dir_z == "UP"   & dir_g == "DOWN" ~ "UP-Z / DOWN-G",
        dir_z == "DOWN" & dir_g == "UP"   ~ "DOWN-Z / UP-G",
        dir_z == "UP"   & dir_g == "UP"   ~ "Shared UP",
        dir_z == "DOWN" & dir_g == "DOWN" ~ "Shared DOWN"
      ),
      is_top = gene_id %in% opp_top5$gene_id
    )
})

scatter_df <- bind_rows(scatter_list) %>%
  mutate(tissue = factor(tissue,
                         levels = c("Leaf","Root","Panicle","Pan. mature","Pan. dev.")))

quad_cols <- c(
  "UP-Z / DOWN-G"  = "#CB181D",
  "DOWN-Z / UP-G"  = "#B4B2A9",
  "Shared UP"      = "#2171B5",
  "Shared DOWN"    = "#238B45"
)

p4 <- ggplot(scatter_df, aes(x = logFC_Z, y = logFC_G, colour = quad)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_point(data = subset(scatter_df, !is_top),
             alpha = 0.55, size = 1.4) +
  geom_point(data = subset(scatter_df, is_top),
             size = 2.8, shape = 18) +
  geom_text_repel(
    data = subset(scatter_df, is_top),
    aes(label = ifelse(gene_name == "", gene_id, gene_name)),
    size = 2.8, max.overlaps = 20,
    box.padding = 0.4, segment.colour = "grey50") +
  scale_colour_manual(values = quad_cols, name = NULL) +
  facet_wrap(~tissue, nrow = 1) +
  theme_classic(base_size = 11) +
  theme(
    strip.text      = element_text(face = "bold", size = 11),
    strip.background = element_blank(),
    legend.position = "top",
    legend.text     = element_text(size = 10),
    axis.text       = element_text(size = 9),
    panel.grid.major = element_line(colour = "grey94", linewidth = 0.3),
    plot.title      = element_text(size = 12, face = "bold", hjust = 0.5)
  ) +
  labs(x     = "logFC in Zag-V9",
       y     = "logFC in GS-74",
       title = "TF logFC comparison across matched tissues — Zag-V9 vs GS-74")

ggsave("june/Fig4_logFC_scatter_ZvsG.pdf", p4, width = 16, height = 5, device = "pdf")
ggsave("june/Fig4_logFC_scatter_ZvsG.png", p4, width = 16, height = 5, dpi = 300)
message("Figure 4 saved")


# ============================================================
# FIGURE 5 — Top 10 Candidate TF logFC Bar Chart
# ============================================================

# Get logFC for each candidate across all 10 studies
cand_df <- master_tf %>%
  filter(gene_id %in% opp_top5$gene_id) %>%
  mutate(
    label = ifelse(is.na(gene_name) | gene_name == "",
                   gene_id, gene_name),
    tissue = factor(tissue,
                    levels = c("Leaf","Root","Panicle","Pan. mature","Pan. dev.")),
    genotype = factor(genotype, levels = c("Zag-V9","GS-74"))
  )

p5 <- ggplot(cand_df, aes(x = tissue, y = logFC, fill = genotype)) +
  geom_bar(stat = "identity",
           position = position_dodge(width = 0.7),
           width = 0.6, colour = "white", linewidth = 0.3) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  scale_fill_manual(
    values = c("Zag-V9" = "#2171B5", "GS-74" = "#CB181D"),
    name = NULL) +
  facet_wrap(~label, nrow = 2, scales = "free_y") +
  theme_classic(base_size = 11) +
  theme(
    strip.text       = element_text(face = "bold.italic", size = 10),
    strip.background = element_blank(),
    axis.text.x      = element_text(angle = 40, hjust = 1, size = 9),
    axis.title.x     = element_blank(),
    legend.position  = "top",
    legend.text      = element_text(size = 11),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    plot.title       = element_text(size = 12, face = "bold", hjust = 0.5)
  ) +
  labs(y     = "logFC",
       title = "Top candidate TFs — UP in Zag-V9 / DOWN in GS-74 across all 5 tissues")

ggsave("june/Fig5_top_candidates_logFC.pdf", p5, width = 12, height = 7, device = "pdf")
ggsave("june/Fig5_top_candidates_logFC.png", p5, width = 12, height = 7, dpi = 300)
message("Figure 5 saved")

message("All figures complete.")
