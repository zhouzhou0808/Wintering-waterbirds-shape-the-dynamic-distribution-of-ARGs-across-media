#Load the required packages
library(dplyr)
library(tidyverse)     # Collection of data-processing and visualization tools
library(ggraph)   # Advanced ggplot2 interface for drawing graph structures (network graphs)
library(ccgraph)       # Provides utility functions for visualizing hierarchical classification structures
library(tidygraph)     # For handling graph data structures; used together with ggraph
library(tidyverse)
library(treemap)
library(tidygraph)
# Load the required R packages
library(tidyverse)
library(ggraph)
library(ccgraph)       # Provides gather_graph_node / gather_graph_edge
library(tidygraph)
library(readxl)

# Load the modified custom functions (adjust the path for your machine)
source("G:/Desktop/2026小论文/SCI-2-ARGs/物种分类丰度2025.4.7-圆形套圆形图/ccgraph/R/gather_graph_node.R")
source("G:/Desktop/2026小论文/SCI-2-ARGs/物种分类丰度2025.4.7-圆形套圆形图/ccgraph/R/gather_graph_edge.R")

#####
ARGs <- read.delim("./SARG/SARG.subtype.profile.xls", sep = "\t", check.names = FALSE)

#####
MGE_ALL <- read.delim("./MGE//MGE.profile.xls", sep = "\t", check.names = FALSE)
# 2. Identify sample columns (excluding GeneID, DBid, SubType, Type)
sample_cols <- setdiff(colnames(MGE_ALL), c("GeneID", "DBid", "SubType", "Type"))
# 3. Sum sample columns by Type and SubType
# Using dplyr is more intuitive (install and load dplyr first)
library(dplyr)
MGEs <- MGE_ALL %>%
  group_by(Type, SubType) %>%
  summarise(across(all_of(sample_cols), sum, .names = "{.col}"), .groups = "drop")

colnames(MGEs)[colnames(MGEs) == "SubType"] <- "Subtype"
####
VFs <- read.delim("./VFDB/VF.subtype.profile.xls", sep = "\t", check.names = FALSE)

####
otu_tax_combined <- read.csv("../../2026小论文/OTU_Tax_合并表格.csv", row.names = 1, check.names = FALSE)
species_B=otu_tax_combined[otu_tax_combined$Kingdom0=="Bacteria",]
species_B <- species_B[-nrow(species_B), ]
colnames(species_B )
Gro_species_B <- species_B[,(ncol(species_B)-5):ncol(species_B)]

otu_no_tax <- species_B[, 1:(ncol(species_B)-8)]
otus <- otu_no_tax
##############VFs and MGEs subtype classification##################################
# Classification information (first two columns)
colnames(MGEs)[colnames(MGEs) == "SubType"] <- "Subtype"
tax_mat <- MGEs[, 1:2, drop = FALSE]
# Abundance matrix (from column 3 to the last column)
expr_mat <- MGEs[, -c(1, 2)]
# Convert to numeric
expr_mat <- expr_mat %>% mutate(across(everything(), as.numeric))

# Build the result table: total abundance + classification for each gene
result <- tax_mat %>%
  mutate(Value = rowSums(expr_mat, na.rm = TRUE)) %>%
  tibble::rownames_to_column("Gene_ID") %>%
  select(Gene_ID, Type, Subtype, Value)

# ========== 2. Build the tree-graph nodes / edges ==========
index_micro <- c("Type", "Subtype")
nodes_micro <- gather_graph_node(result, index = index_micro, root = "MGEs")
edges_micro <- gather_graph_edge(result, index = index_micro, root = "MGEs")
graph_micro <- tbl_graph(nodes_micro, edges_micro)

# ========== 3. Plot (keep the original p unchanged) ==========
p <- ggraph(graph_micro, layout = 'dendrogram', circular = TRUE) + 
  geom_edge_diagonal(aes(color = node1.node.branch), alpha = 1/3) +  
  geom_node_point(aes(size = node.size, color = node.branch), alpha = 1/3) +  
  coord_fixed() +  
  theme(legend.position = "none") +  
  scale_size(range = c(0.5, 30))  
# Note: no geom_node_text is written here

# ========== Select the top-3 largest Type nodes ==========
top3_type_data <- p$data %>%
  filter(node.level == "Type") %>%
  slice_max(node.size, n = 6)

# ========== Add only the ARGs root-node label + top-3 Type labels ==========
p1 <- p +
  geom_node_text(
    aes(label = node.short_name, color = node.branch),
    fontface = "bold", size = 3, family = "sans",
    data = filter(p$data, node.level == "MGEs")
  ) +
  geom_node_text(
    aes(label = node.short_name, color = node.branch),
    fontface = "bold", size = 3, family = "sans",
    data = top3_type_data
  )

p1
####################
#######################################Calculate the abundance and number of VFs/MGEs##############################################
pm_cols <- str_subset(colnames(VFs), "NW")
pf_cols <- str_subset(colnames(VFs), "ND")
fpfd_cols <- str_subset(colnames(VFs), "NFA|NFF")
hfhd_cols <- str_subset(colnames(VFs), "NHA|NHF")

calc_stat <- function(cols){
  # Change this to your actual column name Subtype
  dt <- VFs %>% select(Type, Subtype, all_of(cols))
  long <- pivot_longer(dt, -c(Type, Subtype))
  sub_num <- filter(long, value>0) %>% distinct(Subtype) %>% nrow()
  total_ab <- sum(long$value, na.rm=T)
  tibble(亚型数=sub_num, 总丰度=total_ab)
}

res <- bind_rows(
  tibble(分组="PM", calc_stat(pm_cols)),
  tibble(分组="PF", calc_stat(pf_cols)),
  tibble(分组="FPB+FPD", calc_stat(fpfd_cols)),
  tibble(分组="HFB+HFD", calc_stat(hfhd_cols))
)
res
#############
library(tidyverse)
library(ggpubr)

# ---------- 1. Extract PM and NW sample columns ----------
sample_cols <- grep("PM|NW", names(VFs), value = TRUE, ignore.case = TRUE)
sample_cols <- grep("PF|ND", names(VFs), value = TRUE, ignore.case = TRUE)



arg_long <- VFs %>%
  select(Type, Subtype, all_of(sample_cols)) %>%
  pivot_longer(cols = -c(Type, Subtype), 
               names_to = "Sample", values_to = "Abundance") %>%
  mutate(Group = ifelse(str_detect(Sample, regex("PM", ignore_case = TRUE)), "PM", "NW"))

# ---------- 2. Calculate the total abundance and gene count for each sample ----------
stats_df <- arg_long %>%
  group_by(Sample, Group) %>%
  summarise(
    Total_abundance = sum(Abundance, na.rm = TRUE),
    Gene_count = sum(Abundance > 0, na.rm = TRUE),
    .groups = "drop"
  )

# ---------- 3. Mean ± SD ----------
stats_summary <- stats_df %>%
  group_by(Group) %>%
  summarise(
    Mean_abund = mean(Total_abundance),
    SD_abund   = sd(Total_abundance),
    Mean_count = mean(Gene_count),
    SD_count   = sd(Gene_count)
  )
print(stats_summary)

# ---------- 4. Test for between-group differences ----------
abund_test <- wilcox.test(Total_abundance ~ Group, data = stats_df)
count_test <- wilcox.test(Gene_count ~ Group, data = stats_df)

# Extract the p-value and assign significance markers
p_abund <- abund_test$p.value
p_count <- count_test$p.value
p.signif <- c(
  ifelse(p_abund < 0.001, "***", ifelse(p_abund < 0.01, "**", ifelse(p_abund < 0.05, "*", "ns"))),
  ifelse(p_count < 0.001, "***", ifelse(p_count < 0.01, "**", ifelse(p_count < 0.05, "*", "ns")))
)

# ---------- 5. Boxplot ----------
# Prepare plotting data (wide-to-long)
plot_data <- stats_df %>%
  pivot_longer(cols = c(Total_abundance, Gene_count),
               names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = case_match(Metric,
                             "Total_abundance" ~ "Total abundance",
                             "Gene_count"      ~ "Gene count"
  ))

# Manually build the significance annotation data frame
anno_df <- data.frame(
  Metric = c("Total abundance", "Gene count"),
  group1 = "PM", group2 = "NW",
  p.signif = p.signif,
  y.position = c(max(stats_df$Total_abundance) * 1.1,
                 max(stats_df$Gene_count) * 1.1)
)

# Plot the boxplot
p <- ggplot(plot_data, aes(x = Group, y = Value)) +   # 1. Remove the global fill mapping
  geom_boxplot(fill = "white", color = "black",        # 2. White fill, black border
               outlier.shape = NA, alpha = 0.3) +
  geom_jitter(aes(color = Group),                      # 3. Use color to distinguish groups
              width = 0.15, size = 2, alpha = 0.8) +
  facet_wrap(~ Metric, scales = "free_y") +
  stat_summary(fun = mean, geom = "crossbar", 
               width = 0.5, color = "#BEBADA", linewidth = 0.4) +
  stat_pvalue_manual(anno_df, label = "p.signif", tip.length = 0.01) +
  scale_color_manual(values = c("PM" ="#FB8072", "NW" = "#8DD3C7")) +  # 4. Scatter point color
  labs(x = "Group", y = "Value") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

print(p)
ggsave("PM_vs_NW_Boxplot.pdf", width = 8, height = 5)
#####################
# Load packages
library(tidyverse)
library(ggpubr)

# ---------- 1. Extract target columns: FPB, FPD, NFA, NFF ----------
sample_cols <- grep("HFB|HFD|NHA|NHF", names(VFs), value = TRUE, ignore.case = TRUE)
sample_cols <- grep("FPB|FPD|NFA|NFF", names(VFs), value = TRUE, ignore.case = TRUE)
arg_long <- VFs %>%
  select(Type, Subtype, all_of(sample_cols)) %>%
  pivot_longer(cols = -c(Type, Subtype), 
               names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Group = case_when(
      str_detect(Sample, regex("HFB|HFD", ignore_case = TRUE)) ~ "EWP",
      str_detect(Sample, regex("NHA|NHF", ignore_case = TRUE)) ~ "LWP",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(Group))   # Safely remove outliers

# ---------- 2. Calculate the total abundance and gene count for each sample ----------
stats_df <- arg_long %>%
  group_by(Sample, Group) %>%
  summarise(
    Total_abundance = sum(Abundance, na.rm = TRUE),
    Gene_count = sum(Abundance > 0, na.rm = TRUE),
    .groups = "drop"
  )

# ---------- 3. Mean ± SD ----------
stats_summary <- stats_df %>%
  group_by(Group) %>%
  summarise(
    Mean_abund = mean(Total_abundance),
    SD_abund   = sd(Total_abundance),
    Mean_count = mean(Gene_count),
    SD_count   = sd(Gene_count)
  )
print(stats_summary)

# ---------- 4. Test for between-group differences ----------
abund_test <- wilcox.test(Total_abundance ~ Group, data = stats_df)
count_test <- wilcox.test(Gene_count ~ Group, data = stats_df)

# Extract the p-value and assign significance markers
p_abund <- abund_test$p.value
p_count <- count_test$p.value
p.signif <- c(
  ifelse(p_abund < 0.001, "***", ifelse(p_abund < 0.01, "**", ifelse(p_abund < 0.05, "*", "ns"))),
  ifelse(p_count < 0.001, "***", ifelse(p_count < 0.01, "**", ifelse(p_count < 0.05, "*", "ns")))
)

# ---------- 5. Boxplot ----------
# Prepare plotting data
plot_data <- stats_df %>%
  pivot_longer(cols = c(Total_abundance, Gene_count),
               names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = case_match(Metric,
                             "Total_abundance" ~ "Total abundance",
                             "Gene_count"      ~ "Gene count"
  ))

# Significance annotation data frame (note group names)
anno_df <- data.frame(
  Metric = c("Total abundance", "Gene count"),
  group1 = "EWP", group2 = "LWP",
  p.signif = p.signif,
  y.position = c(max(stats_df$Total_abundance) * 1.1,
                 max(stats_df$Gene_count) * 1.1)
)

# Plot the boxplot (white box, black border, colored points)
p <- ggplot(plot_data, aes(x = Group, y = Value)) +
  geom_boxplot(fill = "white", color = "black", 
               outlier.shape = NA, alpha = 0.3) +
  geom_jitter(aes(color = Group), 
              width = 0.15, size = 2, alpha = 0.8) +
  facet_wrap(~ Metric, scales = "free_y") +
  stat_summary(fun = mean, geom = "crossbar", 
               width = 0.5, color = "#BEBADA", linewidth = 0.4) +
  stat_pvalue_manual(anno_df, label = "p.signif", tip.length = 0.01) +
  scale_color_manual(values = c("EWP" = "#FB8072", "LWP" = "#8DD3C7")) +
  labs(x = "Group", y = "Value") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

print(p)
ggsave("FAECES_vs_FEATHER_Boxplot.pdf", width = 8, height = 5)
library(tidyverse)
library(vegan)

###########################################NMDS analysis of PM vs NW ############################################
# ============================================================
# NMDS analysis of PM vs NW (Bray-Curtis) + PERMANOVA (9999 permutations)
# ============================================================
# 1. Extract sample columns ------------------------------------------------
library(tidyverse)
library(vegan)

sample_cols <- names(VFs)[-(1:2)]
pm_cols <- grep("PF", sample_cols, value = TRUE)
nw_cols <- grep("ND", sample_cols, value = TRUE)
pm_cols <- grep("PM", sample_cols, value = TRUE)
nw_cols <- grep("NW", sample_cols, value = TRUE)
pm_cols <- unlist(list(
  grep("FPB", sample_cols, value = TRUE),
  grep("FPD", sample_cols, value = TRUE)
))
nw_cols <- unlist(list(
  grep("NFA", sample_cols, value = TRUE),
  grep("NFF", sample_cols, value = TRUE)
))
pm_cols <- unlist(list(
  grep("HFB", sample_cols, value = TRUE),
  grep("HFD", sample_cols, value = TRUE)
))
nw_cols <- unlist(list(
  grep("NHA", sample_cols, value = TRUE),
  grep("NHF", sample_cols, value = TRUE)
))

# 2. Build the community matrix (samples × subtypes)-----------------------------------
comm <- VFs %>%
  select(Subtype, all_of(c(pm_cols, nw_cols))) %>%
  column_to_rownames("Subtype") %>%
  t() %>%
  as.data.frame() %>%
  mutate(across(everything(), as.numeric))

# 3. Grouping ------------------------------------------------------
group <- factor(c(rep("EWP", length(pm_cols)), rep("LWP", length(nw_cols))))

# 4. Bray-Curtis distance matrix --------------------------------------
bc_dist <- vegdist(comm, method = "bray")

# 5. PERMANOVA (9999 permutations)------------------------------------
set.seed(123)
permanova_res <- adonis2(bc_dist ~ group, permutations = 9999)
print(permanova_res)
p_val <- permanova_res$`Pr(>F)`[1]   # Extract the P-value

# 6. NMDS ------------------------------------------------------
set.seed(123)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 20, autotransform = FALSE)
stress <- round(nmds$stress, 3)

# Extract coordinates
scores <- as.data.frame(scores(nmds, display = "sites"))
scores$Group <- group

# 7. Plot (use stat_ellipse directly for confidence ellipses)-------------------
ggplot(scores, aes(x = NMDS1, y = NMDS2, color = Group)) +
  geom_point(size = 2.5, alpha = 0.7) +
  stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = c("EWP" = "#FB8072", "LWP" = "#80B1D3")) +
  labs(
    x = "NMDS1", y = "NMDS2",
    title = "NMDS of VFs profiles (EWP vs LWP, Bray-Curtis)",
    subtitle = paste0("Stress = ", stress,
                      "  |  PERMANOVA: P = ", p_val,
                      " (9999 permutations)")
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(face = "bold"),
    legend.position = c(0.88, 0.15),
    legend.justification = c(1, 0)
  )

############################################Procrustes analysis / Mantel analysis###################################################

# ============================================================
# Complete Procrustes & Mantel analysis workflow (ARGs vs MGEs, NW samples)
# ============================================================

# Load the required packages
library(vegan)
library(dplyr)
library(tidyr)
library(ggplot2)

# ---------- 1. Read data ----------
# Change to your actual file path
#ARGs <- read.delim("ARGs_TPM.txt", sep = "\t", header = TRUE, check.names = FALSE)
#MGEs <- read.delim("MGEs_TPM.txt", sep = "\t", header = TRUE, check.names = FALSE)

# Check the data structure (optional)
# head(ARGs[, 1:5])
# head(MGEs[, 1:5])

# ---------- 2. Extract common samples containing "NW" ----------
sample_cols_args <- setdiff(colnames(ARGs), c("Type", "Subtype"))
sample_cols_mge  <- setdiff(colnames(VFs), c("Type", "Subtype"))
common_all <- intersect(sample_cols_args, sample_cols_mge)

nw_samples <- common_all[grep("PM", common_all, ignore.case = TRUE)]
if (length(nw_samples) == 0) stop("没有找到含 'NW' 的共有样本！")

cat("选中的 NW 样本数:", length(nw_samples), "\n")

# ---------- 3. Build the sample × feature matrix ----------
# Merge Type and Subtype into a unique feature name, then transpose to a sample × feature matrix
prepare_matrix <- function(df, samples) {
  df %>%
    unite("Feature", Type, Subtype, sep = "|") %>%
    column_to_rownames("Feature") %>%
    select(all_of(samples)) %>%
    t() %>%
    as.data.frame()
}

arg_mat <- prepare_matrix(ARGs, nw_samples)
mge_mat <- prepare_matrix(VFs, nw_samples)

# Remove all-zero features (to avoid distance-computation issues)
arg_mat <- arg_mat[, colSums(arg_mat) > 0, drop = FALSE]
mge_mat <- mge_mat[, colSums(mge_mat) > 0, drop = FALSE]

# ---------- 4. Distance matrix and PCoA ----------
arg_dist <- vegdist(arg_mat, method = "bray")
mge_dist <- vegdist(mge_mat, method = "bray")

n_axes <- min(10, nrow(arg_mat) - 1)
arg_pcoa <- cmdscale(arg_dist, k = n_axes, eig = TRUE)
mge_pcoa <- cmdscale(mge_dist, k = n_axes, eig = TRUE)

arg_scores <- arg_pcoa$points
mge_scores <- mge_pcoa$points

# ---------- 5. Procrustes analysis and permutation test ----------
proc <- procrustes(arg_scores, mge_scores, scale = TRUE, symmetric = TRUE)
protest_res <- protest(arg_dist, mge_dist, permutations = 9999)

cat("\n===== Procrustes 结果 =====\n")
print(protest_res)

# ---------- 6. Mantel test ----------
mantel_res <- mantel(arg_dist, mge_dist, method = "pearson", permutations = 9999)

cat("\n===== Mantel 结果 =====\n")
print(mantel_res)

# ---------- 7. Prepare plotting data ----------
plot_df <- data.frame(
  ARG1 = arg_scores[, 1],
  ARG2 = arg_scores[, 2],
  MGE1 = proc$Yrot[, 1],
  MGE2 = proc$Yrot[, 2],
  Sample = rownames(arg_scores)
)

# ---------- 8. Extract the rotated axis directions (first two dimensions only)----------
R <- proc$rotation      # Rotation matrix
s <- proc$scale         # Scaling factor

if (ncol(R) >= 2) {
  # The unit vectors in the original MGEs space are (1,0) and (0,1); after rotation they give the new directions
  axis1 <- s * (c(1, 0) %*% R[1:2, 1:2])
  axis2 <- s * (c(0, 1) %*% R[1:2, 1:2])
} else {
  stop("坐标轴维度不足，请增加 k 值")
}

# ---------- 9. Build the statistical annotation text ----------
stat_label <- paste0(
  "Procrustes:  M² = ", round(protest_res$ss, 4),
  ",  Cor = ", round(protest_res$t0, 4),
  ",  P = ", protest_res$signif,
  "\nMantel:  r = ", round(mantel_res$statistic, 4),
  ",  P = ", mantel_res$signif
)

# ---------- 10. Plot ----------
p <- ggplot(plot_df) +
  # Original ARGs axes (gray dashed, orthogonal)
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  
  # Rotated MGEs axes (black solid)
  geom_segment(aes(x = -axis1[1], y = -axis1[2],
                   xend = axis1[1], yend = axis1[2]),
               color = "black", linewidth = 0.4, linetype = "solid") +
  geom_segment(aes(x = -axis2[1], y = -axis2[2],
                   xend = axis2[1], yend = axis2[2]),
               color = "black", linewidth = 0.4, linetype = "solid") +
  
  # Residual lines between samples
  geom_segment(aes(x = ARG1, y = ARG2, xend = MGE1, yend = MGE2),
               color = "black", alpha = 0.4, linewidth = 0.4) +
  
  # ARGs points (red fill)
  geom_point(aes(ARG1, ARG2, fill = "ARGs"), 
             size = 4, shape = 21, color = "black", stroke = 0.3) +
  
  # MGEs points (cyan fill)
  geom_point(aes(MGE1, MGE2, fill = "VFs"), 
             size = 4, shape = 21, color = "black", stroke = 0.3) +
  
  # Color scheme and legend
  scale_fill_manual(name = "Dataset",
                    values = c("ARGs" = "#ffa396", "VFs" = "#BEBADA")) +
  
  # Title and axis labels
  labs(x = "Dimension 1",
       y = "Dimension 2",
       title = "Procrustes & Mantel: ARGs vs MGEs",
       subtitle = paste("Based on", length(nw_samples), "samples containing 'NW'"),
       caption = "Dashed grey lines: ARGs ordination axes\nSolid black lines: Rotated MGEs axes") +
  
  # Statistic annotation (top-right corner)
  geom_label(aes(x = Inf, y = Inf, label = stat_label),
             hjust = 1.1, vjust = 1.1, size = 3.5, fill = "white",
             alpha = 0.8, label.size = 0.4, color = "black",
             inherit.aes = FALSE) +
  
  # Fix the axis ranges to -1 and 1 and keep the aspect ratio
  coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1)) +
  
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black"),
    legend.position = c(0.12, 0.88),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(size = 9, hjust = 0.5)
  )

print(p)
########ARG-OTU
# ---------- 1. Read data ----------
# ARGs table: columns include Type, Subtype, sample1, sample2, ...
#ARGs <- read.delim("ARGs_TPM.txt", sep = "\t", header = TRUE, check.names = FALSE)

# OTU table: rows are OTU IDs, columns are sample names, values are abundances
#OTU <- read.delim("OTU_table.txt", sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)

# Check the structure (optional)
# head(ARGs[, 1:5])
# head(OTU[, 1:5])

# ---------- 2. Extract common samples containing "PM" ----------
sample_cols_args <- setdiff(colnames(ARGs), c("Type", "Subtype"))
sample_cols_otu  <- colnames(otu_no_tax)   # All columns of the OTU table are samples

common_all <- intersect(sample_cols_args, sample_cols_otu)
nw_samples <- common_all[grep("PM", common_all, ignore.case = TRUE)]

if (length(nw_samples) == 0) stop("没有找到含 'PM' 的共有样本！")
cat("选中的 PM 样本数:", length(nw_samples), "\n")

# ---------- 3. Build the sample × feature matrix ----------
# ARGs: merge Type/Subtype -> transpose to samples × features
arg_mat <- ARGs %>%
  unite("Feature", Type, Subtype, sep = "|") %>%
  column_to_rownames("Feature") %>%
  select(all_of(nw_samples)) %>%
  t() %>%
  as.data.frame()

# OTU: transpose directly to obtain the samples × OTU matrix
otu_mat <- otu_no_tax %>%
  select(all_of(nw_samples)) %>%
  t() %>%
  as.data.frame()

# Remove all-zero features
arg_mat <- arg_mat[, colSums(arg_mat) > 0, drop = FALSE]
otu_mat <- otu_mat[, colSums(otu_mat) > 0, drop = FALSE]

# ---------- 4. Distance matrix and PCoA ----------
arg_dist <- vegdist(arg_mat, method = "bray")
otu_dist <- vegdist(otu_mat, method = "bray")

n_axes <- min(10, nrow(arg_mat) - 1)
arg_pcoa <- cmdscale(arg_dist, k = n_axes, eig = TRUE)
otu_pcoa <- cmdscale(otu_dist, k = n_axes, eig = TRUE)

arg_scores <- arg_pcoa$points
otu_scores <- otu_pcoa$points

# ---------- 5. Procrustes analysis and permutation test ----------
proc <- procrustes(arg_scores, otu_scores, scale = TRUE, symmetric = TRUE)
protest_res <- protest(arg_dist, otu_dist, permutations = 9999)

cat("\n===== Procrustes 结果 =====\n")
print(protest_res)

# ---------- 6. Mantel test ----------
mantel_res <- mantel(arg_dist, otu_dist, method = "pearson", permutations = 9999)

cat("\n===== Mantel 结果 =====\n")
print(mantel_res)

# ---------- 7. Prepare plotting data ----------
plot_df <- data.frame(
  ARG1 = arg_scores[, 1],
  ARG2 = arg_scores[, 2],
  OTU1 = proc$Yrot[, 1],
  OTU2 = proc$Yrot[, 2],
  Sample = rownames(arg_scores)
)

# ---------- 8. Extract the rotated axis directions (first two dimensions only)----------
R <- proc$rotation
s <- proc$scale
if (ncol(R) >= 2) {
  axis1 <- s * (c(1, 0) %*% R[1:2, 1:2])
  axis2 <- s * (c(0, 1) %*% R[1:2, 1:2])
} else {
  stop("坐标轴维度不足，请增加 k 值")
}

# ---------- 9. Statistical annotation text ----------
stat_label <- paste0(
  "Procrustes:  M² = ", round(protest_res$ss, 4),
  ",  Cor = ", round(protest_res$t0, 4),
  ",  P = ", protest_res$signif,
  "\nMantel:  r = ", round(mantel_res$statistic, 4),
  ",  P = ", mantel_res$signif
)

# ---------- 10. Plot ----------
p <- ggplot(plot_df) +
  # Original ARGs axes (gray dashed)
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  
  # Rotated OTU axes (black solid)
  geom_segment(aes(x = -axis1[1], y = -axis1[2],
                   xend = axis1[1], yend = axis1[2]),
               color = "black", linewidth = 0.4, linetype = "solid") +
  geom_segment(aes(x = -axis2[1], y = -axis2[2],
                   xend = axis2[1], yend = axis2[2]),
               color = "black", linewidth = 0.4, linetype = "solid") +
  
  # Residual lines
  geom_segment(aes(x = ARG1, y = ARG2, xend = OTU1, yend = OTU2),
               color = "black", alpha = 0.4, linewidth = 0.4) +
  
  # ARGs points
  geom_point(aes(ARG1, ARG2, fill = "ARGs"), 
             size = 4, shape = 21, color = "black", stroke = 0.3) +
  # OTU points
  geom_point(aes(OTU1, OTU2, fill = "otu_no_tax"), 
             size = 4, shape = 21, color = "black", stroke = 0.3) +
  
  scale_fill_manual(name = "Dataset",
                    values = c("ARGs" = "#ffa396", "otu_no_tax" = "#B4E1E6")) +
  
  labs(x = "Dimension 1",
       y = "Dimension 2",
       title = "Procrustes & Mantel: ARGs vs OTU",
       subtitle = paste("Based on", length(nw_samples), "samples containing 'PM'"),
       caption = "Dashed grey lines: ARGs ordination axes\nSolid black lines: Rotated OTU axes") +
  
  geom_label(aes(x = Inf, y = Inf, label = stat_label),
             hjust = 1.1, vjust = 1.1, size = 3.5, fill = "white",
             alpha = 0.8, label.size = 0.4, color = "black",
             inherit.aes = FALSE) +
  
  coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1)) +
  
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black"),
    legend.position = c(0.12, 0.88),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    plot.caption = element_text(size = 9, hjust = 0.5)
  )

print(p)

# Save the plot (optional)
# ggsave("Procrustes_ARGs_vs_OTU.pdf", p, width = 8, height = 7)
