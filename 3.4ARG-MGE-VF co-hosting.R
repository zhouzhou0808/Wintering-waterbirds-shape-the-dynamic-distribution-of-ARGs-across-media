
#Clear the environment
rm(list=ls())

#Load R packages
library(glue)
library(dplyr)
library(tidyr)
library(ggplot2)
library(visbuilder)
library(ggtree)
library(ggtreeExtra)
library(ggnewscale)
library(dplyr)
#Read data
tree <- read.tree("MAGs.treefile")
#MAG_abundance <- readxl::read_excel("MAGsdata.xlsx", sheet = "MAG_abundance")
MAG_phylum <- readxl::read_excel("MAG_TREE.xlsx", sheet = "MAG_phylum")
VFcount <- readxl::read_excel("MAG_TREE.xlsx", sheet = "Sa-A")
#Completeness <- readxl::read_excel("MAGsdata.xlsx", sheet = "Completeness")

# tree$tip.label
# tree$edge

# library(ape)
# rooted_tree <- root(tree, outgroup = "MAG1")

# Extract all leaf (tip) node labels
# tip_labels <- tree$tip.label

# Extract all internal node labels
# internal_labels <- tree$node.label


# library(ggtree)
# ggtree(rooted_tree) + 
#   geom_tiplab() +  # Display tip labels
#   geom_nodelab()   # Display internal node labels
# 
# # Add classification information to the tree
# ggtree(rooted_tree) %<+% MAG_phylum +
#   geom_tippoint(aes(color = phylum), size = 3) +  # Color tip nodes by classification
#   geom_nodelab()  # 


# tree$node.label <- NULL

##########Data preparation#############
# Add the MAG_abundance column
#MAG_abundance <- MAG_abundance %>% mutate(MAG_abundance = ifelse(HC > IC, "HC", "IC"))
#MAG_phylum <- MAG_phylum %>% rename(label = MAG_ID)
# tree_new <- full_join(tree, MAG_phylum, by = "label")

phylum_list <- split(MAG_phylum$MAG_ID, MAG_phylum$Phylum)  # :ml-citation{ref="7" data="citationList"}

################Plot############################
# Draw the tree
# p1 <- ggtree(tree_new, layout = 'fan', open.angle = 30) +
#   geom_tree(aes(color = phylum)) +
#   guides(colour = "none")

p <- ggtree(tree, layout = 'fan', open.angle = 90,size = 0.1)
p

#p1 <- groupOTU(p, phylum_list, 'phylum') + aes(color=phylum) +
#  guides(colour = "none")

#p1
# p1 <- groupOTU(p1, phylum_list, 'Species') + aes(color=Species) +
#   theme(legend.position="right")
#unique_phyla <- unique(tax$Phylum)    # or extract from the tree data
#print(unique_phyla)
##p2 <- rotate_tree(p1, angle = 150) +
#  geom_aline(aes(color = phylum), linetype = 'longdash', linewidth = 0.25, size = 0.025, show.legend = TRUE) +
#  # geom_tiplab(align = TRUE, offset = 0.1, linetype = "blank", size = 1) +
#  ggplot2::scale_color_manual(
#    values = c(
#      "p__Pseudomonadota"="#B7796E",
#      "p__Bacteroidota"="#BCD7E3",
#      "p__Actinomycetota"="#99CFED",
#      "p__Bacillota"= "#82A6C1",
#      "p__Acidobacteriota"="#7778AE",
#      "p__Verrucomicrobiota"="#88CAB9",
#      "p__Nitrospirota"="#E2AAC1",
#      "p__Chloroflexota"="#9ABB87",
#      "p__Planctomycetota"="#EC9C46",
#      "p__Patescibacteriota"="#E8E49F",
#      "p__Myxococcota"="#EFC99B",
#      "p__Cyanobacteriota"= "#C6E9BD",
#      "p__Bacteroidota_A"="#EB8E8C" ,
#      "p__Bdellovibrionota"="#E9D18A",
#      "p__Gemmatimonadota"="#EEEDBC"), na.value = 'red') +
#  guides(colour = "none") +
#  new_scale_fill() +
#  new_scale_color()
#p2

MAG_phylum_1 <- MAG_phylum %>% rename(phylum_1 = Phylum)  

p3 <- p +
  geom_fruit(
    data = MAG_phylum_1,
    geom = geom_bar,
    stat = 'identity', 
    width = 0.6, 
    aes(y = MAG_ID, x = 10, fill = phylum_1),
    pwidth = 0.05
  ) +
  # geom_tiplab(align = TRUE, offset = .10, linetype = "blank", size = .5) +   # This line is commented out, so labels are not shown
  scale_fill_manual(
    values = c(
      "p__Pseudomonadota"="#B7796E",
      "p__Bacteroidota"="#BCD7E3",
      "p__Actinomycetota"="#99CFED",
      "p__Bacillota"= "#82A6C1",
      "p__Acidobacteriota"="#7778AE",
      "p__Verrucomicrobiota"="#88CAB9",
      "p__Nitrospirota"="#E2AAC1",
      "p__Chloroflexota"="#9ABB87",
      "p__Planctomycetota"="#EC9C46",
      "p__Patescibacteriota"="#E8E49F",
      "p__Myxococcota"="#EFC99B",
      "p__Cyanobacteriota"= "#C6E9BD",
      "p__Bacteroidota_A"="#EB8E8C" ,
      "p__Bdellovibrionota"="#E9D18A",
      "p__Gemmatimonadota"="#EEEDBC"
    )
  ) +
  guides(fill = "none") +
  new_scale_fill() + 
  new_scale_color()
p3


#p4 <- p3 + geom_fruit(
#  data=MAG_abundance,
#  geom = geom_point,
#  aes(y = MAG, x = MAG_abundance,  color=MAG_abundance),
#  size = 1,
#  pwidth = 0) +
#  scale_color_manual(values = c("HC" = "#73C064", "IC" = "#B4B1DE")) +
#  guides(color = guide_legend(tittle = "MAG abundance ", override.aes = list(shape = 16, size = 3))) +
#  new_scale_fill() + 
#  new_scale_color()
#p4
# Assume the first column is the MAG ID
# Assume the first column is named "MAG"; replace it if not
mag_ids <- VFcount %>% pull(1)            # Extract the MAG IDs from the first column
# Select numeric columns except the first, convert to numeric, then log10(+1)
VFcount_log <- VFcount %>%
  select(-1) %>%                          # Remove the first column
  mutate(across(everything(), as.numeric)) %>%
  mutate(across(everything(), ~ log10(.x)))
# Add the MAG IDs back as the first column
VFcount_log <- bind_cols(MAG = mag_ids, VFcount_log)
vf_pm <- VFcount_log %>%
  select(MAG, PM) %>%          # Assume the column is named "PM"; replace it if not
  mutate(PM = as.numeric(PM))  # Ensure numeric
# Add a ring
p4 <- p3 +
  geom_fruit(
    data = vf_pm,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,                      # Bar width (0~1); adjust as needed
    mapping = aes(y = MAG, x = PM),   # y corresponds to tree tips, x is the abundance value
    fill = "#5BB0BA",
    pwidth = 0.1,                     # Radial thickness of the ring
    offset = 0.02                     # Distance between this ring and the previous layer
  ) +
  new_scale_fill() + 
  new_scale_color()
p4
vf_nw <- VFcount_log %>%
  select(MAG, NW) %>%          # Assume the column is named "PM"; replace it if not
  mutate(NW = as.numeric(NW))  # Ensure numeric
# Add a ring
p5 <- p4 +
  geom_fruit(
    data = vf_nw,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,                      # Bar width (0~1); adjust as needed
    mapping = aes(y = MAG, x = NW),   # y corresponds to tree tips, x is the abundance value
    fill = "#B4E1E6",
    pwidth = 0.1,                     # Radial thickness of the ring
    offset = 0.04                     # Distance between this ring and the previous layer
  ) +
  new_scale_fill() + 
  new_scale_color()
p5
vf_pf <- VFcount_log %>%
  select(MAG, PF) %>%          # Assume the column is PF
  mutate(PF = as.numeric(PF))
p6 <- p5 +
  geom_fruit(
    data = vf_pf,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,
    mapping = aes(y = MAG, x = PF),
    fill ="#FF947F",          # Optional other colors
    pwidth = 0.1,
    offset = 0.04
  ) +
  new_scale_fill() + 
  new_scale_color()
p6
# PD ring (fourth ring)
vf_nd <- VFcount_log %>%
  select(MAG, ND) %>% 
  mutate(PD = as.numeric(ND))
p7 <- p6 +
  geom_fruit(
    data = vf_nd,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,
    mapping = aes(y = MAG, x = ND),
    fill = "#FFD3CB",
    pwidth = 0.1,
    offset = 0.04
  ) +
  new_scale_fill() + 
  new_scale_color()
p7 
# FPB_FPD ring (fifth ring)
vf_fpb_fpd <- VFcount_log %>%
  select(MAG, FPB_FPD) %>%      # Note the underscore in the column name
  mutate(FPB_FPD = as.numeric(FPB_FPD))
p8 <- p7 +
  geom_fruit(
    data = vf_fpb_fpd,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,
    mapping = aes(y = MAG, x = FPB_FPD),
    fill = "#CA81A9",
    pwidth = 0.1,
    offset = 0.04
  ) +
  new_scale_fill() + 
  new_scale_color()
p8
# NFA_NFF ring (sixth ring)
vf_nfa_nff <- VFcount_log %>%
  select(MAG, NFA_NFF) %>% 
  mutate(NFA_NFF = as.numeric(NFA_NFF))

p9 <- p8 +
  geom_fruit(
    data = vf_nfa_nff,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,
    mapping = aes(y = MAG, x = NFA_NFF),
    fill = "#E0BBD0",
    pwidth = 0.1,
    offset = 0.04
  ) +
  new_scale_fill() + 
  new_scale_color()
p9
# HFB_HFD ring (seventh ring)
vf_hfb_hfd <- VFcount_log %>%
  select(MAG, HFB_HFD) %>% 
  mutate(HFB_HFD = as.numeric(HFB_HFD))

p10 <- p9 +
  geom_fruit(
    data = vf_hfb_hfd,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,
    mapping = aes(y = MAG, x = HFB_HFD),
    fill = "#E19D49",
    pwidth = 0.1,
    offset = 0.04
  ) +
  new_scale_fill() + 
  new_scale_color()
p10 
# NHA_NHF ring (eighth ring)
vf_nha_nhf <- VFcount_log %>%
  select(MAG, NHA_NHF) %>% 
  mutate(NHA_NHF = as.numeric(NHA_NHF))

p11 <- p10 +
  geom_fruit(
    data = vf_nha_nhf,
    geom = geom_bar,
    stat = 'identity',
    width = 0.4,
    mapping = aes(y = MAG, x = NHA_NHF),
    fill = "#EFC99B",
    pwidth = 0.1,
    offset = 0.04
  ) +
  new_scale_fill() + 
  new_scale_color()

# Display the final plot
p11

p12 <- p11 +
  
  geom_fruit(
    data = MAG_phylum_1,
    geom = geom_bar,
    stat = 'identity',
    
    mapping = aes(
      y = MAG_ID,
      x = 10,
      fill = phylum_1
    ),
    
    width = 0.6,
    pwidth = 0.05,
    offset = 0.05
  ) +
  
  scale_fill_manual(
    values = c(
      "p__Pseudomonadota"="#B7796E",
      "p__Bacteroidota"="#BCD7E3",
      "p__Actinomycetota"="#99CFED",
      "p__Bacillota"="#82A6C1",
      "p__Acidobacteriota"="#7778AE",
      "p__Verrucomicrobiota"="#88CAB9",
      "p__Nitrospirota"="#E2AAC1",
      "p__Chloroflexota"="#9ABB87",
      "p__Planctomycetota"="#EC9C46",
      "p__Patescibacteriota"="#E8E49F",
      "p__Myxococcota"="#EFC99B",
      "p__Cyanobacteriota"="#C6E9BD",
      "p__Bacteroidota_A"="#EB8E8C",
      "p__Bdellovibrionota"="#E9D18A",
      "p__Gemmatimonadota"="#EEEDBC"
    )
  ) +
  guides(
    fill="none"
  ) +
  new_scale_fill() +
  new_scale_color()
p12


#############################ARG_tree
########Early-period data preparation
# 1. Read the phylogenetic tree
tree <- read.tree("ARG_tree.treefile")
# 2. Read the abundance table (assume the first column is the species ID and the last 7 are taxonomy)
abund_raw <- read_excel("MAGs.TPM.tax.xlsx")
colnames(abund_raw)[1] <- "Genome"          # Unify the species-ID column name

# 3. Define the taxonomy column names (last 7 columns)
tax_cols <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
# 4. Tree tip labels
tree_tips <- tree$tip.label
# 5. Filter shared species
abund_filtered <- abund_raw %>%
  filter(Genome %in% tree_tips) %>%
  distinct(Genome, .keep_all = TRUE)   # Ensure species are unique (handle duplicates as needed)
# 6. Separate the abundance matrix (species ID + sample columns)
sample_cols <- setdiff(colnames(abund_filtered), c("Genome", tax_cols))
abund_mat <- abund_filtered %>%
  select(Genome, all_of(sample_cols))
# 7. Separate the taxonomy table (species ID + 7-level taxonomy)
tax_table <- abund_filtered %>%
  select(Genome, all_of(tax_cols))
counts_raw <- read_excel("MAG_ARG_VF_MGE数量分型 - 副本.xlsx")
# Unify column names (adjust if the columns are not exactly MAG, ARG_C, VF_C, MGE_C)
# Assume the first column is MAG
colnames(counts_raw)[1] <- "MAG"
# Keep only MAGs present in both abund_mat and tax_table
common_MAG <- intersect(counts_raw$MAG, tax_table$Genome)
# Filter
counts_filtered <- counts_raw %>% filter(MAG %in% common_MAG)
# 1. MAG-to-Phylum table (from tax_table)
MAG_phylum <- tax_table %>%
  filter(Genome %in% common_MAG) %>%
  select(MAG = Genome, Phylum)
# 2. MAG-to-ARG_C, VF_C, MGE_C table
MAG_counts <- counts_filtered %>%
  select(MAG, ARG_C, VF_C, MGE_C)
##################
phylum_list <- split(MAG_phylum$MAG, MAG_phylum$Phylum)  # :ml-citation{ref="7" data="citationList"}

################Plot############################
# Draw the tree
# p1 <- ggtree(tree_new, layout = 'fan', open.angle = 30) +
#   geom_tree(aes(color = phylum)) +
#   guides(colour = "none")

p <- ggtree(tree, layout = 'fan', open.angle = 90,size = 0.1)
p

#p1 <- groupOTU(p, phylum_list, 'phylum') + aes(color=phylum) +
#  guides(colour = "none")

#p1
# p1 <- groupOTU(p1, phylum_list, 'Species') + aes(color=Species) +
#   theme(legend.position="right")
#unique_phyla <- unique(tax$Phylum)    # or extract from the tree data
#print(unique_phyla)
##p2 <- rotate_tree(p1, angle = 150) +
#  geom_aline(aes(color = phylum), linetype = 'longdash', linewidth = 0.25, size = 0.025, show.legend = TRUE) +
#  # geom_tiplab(align = TRUE, offset = 0.1, linetype = "blank", size = 1) +
#  ggplot2::scale_color_manual(
#    values = c(
#      "p__Pseudomonadota"="#B7796E",
#      "p__Bacteroidota"="#BCD7E3",
#      "p__Actinomycetota"="#99CFED",
#      "p__Bacillota"= "#82A6C1",
#      "p__Acidobacteriota"="#7778AE",
#      "p__Verrucomicrobiota"="#88CAB9",
#      "p__Nitrospirota"="#E2AAC1",
#      "p__Chloroflexota"="#9ABB87",
#      "p__Planctomycetota"="#EC9C46",
#      "p__Patescibacteriota"="#E8E49F",
#      "p__Myxococcota"="#EFC99B",
#      "p__Cyanobacteriota"= "#C6E9BD",
#      "p__Bacteroidota_A"="#EB8E8C" ,
#      "p__Bdellovibrionota"="#E9D18A",
#      "p__Gemmatimonadota"="#EEEDBC"), na.value = 'red') +
#  guides(colour = "none") +
#  new_scale_fill() +
#  new_scale_color()
#p2

MAG_phylum_1 <- MAG_phylum %>% rename(phylum_1 = Phylum)  

p3 <- p +
  geom_fruit(
    data = MAG_phylum_1,
    geom = geom_bar,
    stat = 'identity', 
    width = 0.6, 
    aes(y = MAG, x = 10, fill = phylum_1),
    pwidth = 0.05
  ) +
  # geom_tiplab(align = TRUE, offset = .10, linetype = "blank", size = .5) +   # This line is commented out, so labels are not shown
  scale_fill_manual(
    values = c(
      "p__Pseudomonadota"="#B7796E",
      "p__Bacteroidota"="#BCD7E3",
      "p__Actinomycetota"="#99CFED",
      "p__Bacillota"= "#82A6C1",
      "p__Acidobacteriota"="#7778AE",
      "p__Verrucomicrobiota"="#88CAB9",
      "p__Nitrospirota"="#E2AAC1",
      "p__Chloroflexota"="#9ABB87",
      "p__Planctomycetota"="#EC9C46",
      "p__Patescibacteriota"="#E8E49F",
      "p__Myxococcota"="#EFC99B",
      "p__Cyanobacteriota"= "#C6E9BD",
      "p__Bacteroidota_A"="#EB8E8C" ,
      "p__Bdellovibrionota"="#E9D18A",
      "p__Gemmatimonadota"="#EEEDBC"
    )
  ) +
  guides(fill = "none") +
  new_scale_fill() + 
  new_scale_color()
p3


#p4 <- p3 + geom_fruit(
#  data=MAG_abundance,
#  geom = geom_point,
#  aes(y = MAG, x = MAG_abundance,  color=MAG_abundance),
#  size = 1,
#  pwidth = 0) +
#  scale_color_manual(values = c("HC" = "#73C064", "IC" = "#B4B1DE")) +
#  guides(color = guide_legend(tittle = "MAG abundance ", override.aes = list(shape = 16, size = 3))) +
#  new_scale_fill() + 
#  new_scale_color()
#p4
# Assume the first column is the MAG ID
# Assume the first column is named "MAG"; replace it if not
mag_ids <- MAG_counts %>% pull(1)            # Extract the MAG IDs from the first column
# Select numeric columns except the first, convert to numeric, then log10(+1)
MAG_counts_log <- MAG_counts %>%
  select(-1) %>%                          # Remove the first column
  mutate(across(everything(), as.numeric)) %>%
  mutate(across(everything(), ~ log10(.x+1)))
# Add the MAG IDs back as the first column
MAG_counts_log <- bind_cols(MAG = mag_ids, MAG_counts_log)
MAG_counts_AGR <- MAG_counts_log %>%
  select(MAG, ARG_C) %>%          
  mutate(ARG_C = as.numeric(ARG_C))  # Ensure numeric

# Add a ring
p4 <- p3 +
  geom_fruit(
    data =MAG_counts_AGR,
    geom = geom_bar,
    stat = 'identity',
    width = 1,                      # Bar width (0~1); adjust as needed
    mapping = aes(y = MAG, x = ARG_C),   # y corresponds to tree tips, x is the abundance value
    fill = "#5BB0BA",
    pwidth = 0.3,                     # Radial thickness of the ring
    offset = 0.02                     # Distance between this ring and the previous layer
  ) +
  new_scale_fill() + 
  new_scale_color()
p4
MAG_counts_MGE <- MAG_counts_log %>%
  select(MAG, MGE_C) %>%          
  mutate(ARG_C = as.numeric(MGE_C))  # Ensure numeric
# Add a ring
p5 <- p4 +
  geom_fruit(
    data = MAG_counts_MGE,
    geom = geom_bar,
    stat = 'identity',
    width = 0.8,                      # Bar width (0~1); adjust as needed
    mapping = aes(y = MAG, x = MGE_C),   # y corresponds to tree tips, x is the abundance value
    fill = "#FF947F",
    pwidth = 0.3,                     # Radial thickness of the ring
    offset = 0.04                     # Distance between this ring and the previous layer
  ) +
  new_scale_fill() + 
  new_scale_color()
p5
MAG_counts_VF <- MAG_counts_log %>%
  select(MAG, VF_C) %>%          
  mutate(ARG_C = as.numeric(VF_C))  # Ensure numeric
p6 <- p5 +
  geom_fruit(
    data = MAG_counts_VF,
    geom = geom_bar,
    stat = 'identity',
    width = 0.8,
    mapping = aes(y = MAG, x = VF_C),
    fill ="#E19D49",          # Optional other colors
    pwidth = 0.3,
    offset = 0.04
  ) +
  new_scale_fill() + 
  new_scale_color()
p6

p7 <- p6 +
  geom_fruit(
    data = MAG_phylum_1,
    geom = geom_bar,
    stat = 'identity',
    mapping = aes(
      y = MAG,
      x = 10,
      fill = phylum_1
    ),
    width = 0.6,
    pwidth = 0.05,
    offset = 0.05
  ) +
  scale_fill_manual(
    values = c(
      "p__Pseudomonadota"="#B7796E",
      "p__Bacteroidota"="#BCD7E3",
      "p__Actinomycetota"="#99CFED",
      "p__Bacillota"="#82A6C1",
      "p__Acidobacteriota"="#7778AE",
      "p__Verrucomicrobiota"="#88CAB9",
      "p__Nitrospirota"="#E2AAC1",
      "p__Chloroflexota"="#9ABB87",
      "p__Planctomycetota"="#EC9C46",
      "p__Patescibacteriota"="#E8E49F",
      "p__Myxococcota"="#EFC99B",
      "p__Cyanobacteriota"="#C6E9BD",
      "p__Bacteroidota_A"="#EB8E8C",
      "p__Bdellovibrionota"="#E9D18A",
      "p__Gemmatimonadota"="#EEEDBC"
    )
  ) +
  guides(
    fill="none"
  ) +
  new_scale_fill() +
  new_scale_color()
p7

##########################Area plot of genes carried by ball-shaped MAGs##################################
result <- read_excel("MAG_genes_with_taxonomy.xlsx")

library(dplyr)
library(ggplot2)
# 1. Summarize total ARGs by phylum, take the top-5 phyla
phylum_arg <- result %>%
  filter(!is.na(Phylum)) %>%               # Drop rows where Phylum is NA
  group_by(Phylum) %>%
  summarise(ARG_total = sum(ARG_C, na.rm = TRUE), .groups = "drop") %>%
  slice_max(ARG_total, n = 5) %>%
  mutate(
    pct = ARG_total / sum(ARG_total) * 100,
    label = paste0(Phylum, "\n", round(pct, 1), "%")
  )
phylum_arg 

# Optional: simplify phylum names (remove the "p__" prefix)
phylum_arg <- phylum_arg %>%
  mutate(Phylum_short = gsub("^p__", "", Phylum))

# Draw the bubble plot
ggplot(phylum_arg, aes(x = Phylum_short, y = 1)) +   # y is fixed at 1 so the bubbles align horizontally
  geom_point(aes(size = ARG_total, fill = Phylum_short), 
             shape = 21, color = "white", stroke = 0.5) +
  geom_text(aes(label = paste0(round(ARG_total, 0), " (", round(pct, 1), "%)")),
            vjust = -2, size = 4) +   # Value labels are shown above the bubbles
  scale_size_continuous(range = c(10, 30)) +   # Control the min/max bubble size
  scale_fill_manual(values = c("#BEBADA",
                               "#FB8072","#8DD3C7",
                               "#D59EBE",
                               "#FDB462")) +
  scale_y_continuous(limits = c(0.5, 1.5)) +   # Limit the y-axis range to center the bubbles
  theme_void() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(size = 12, face = "bold", margin = margin(t = 10))) +
  labs(title = "Top 5 Phyla by ARG Abundance", x = NULL, y = NULL)
#####
Genus_arg <- result %>%
  filter(!is.na(Genus)) %>%               # Drop rows where Phylum is NA
  group_by(Genus) %>%
  summarise(ARG_total = sum(ARG_C, na.rm = TRUE), .groups = "drop") %>%
  slice_max(ARG_total, n = 5) %>%
  mutate(
    pct = ARG_total / sum(ARG_total) * 100,
    label = paste0(Genus, "\n", round(pct, 1), "%")
  )
Genus_arg

# Optional: simplify phylum names (remove the "p__" prefix)
Genus_arg <- Genus_arg %>%
  mutate(Genus_short = gsub("^p__", "", Genus))

# Draw the bubble plot
ggplot(Genus_arg, aes(x = Genus_short, y = 1)) +   # y is fixed at 1 so the bubbles align horizontally
  geom_point(aes(size = ARG_total, fill = Genus_short), 
             shape = 21, color = "white", stroke = 0.5) +
  geom_text(aes(label = paste0(round(ARG_total, 0), " (", round(pct, 1), "%)")),
            vjust = -2, size = 4) +   # Value labels are shown above the bubbles
  scale_size_continuous(range = c(10, 30)) +   # Control the min/max bubble size
  scale_fill_manual(values = c("#A9DEC2",
                               "#FFFFB3",
                               "#C6E9BD",
                               "#E2F3B8",
                               "#8DD3C7")) +
  scale_y_continuous(limits = c(0.5, 1.5)) +   # Limit the y-axis range to center the bubbles
  theme_void() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.text.x = element_text(size = 12, face = "bold", margin = margin(t = 10))) +
  labs(title = "Top 5 Genus by ARG Abundance", x = NULL, y = NULL)
#############Count the phylum- and genus-level abundances of the three genes separately###################################################
library(dplyr)
library(writexl)

# Assume result already exists, with columns: MAG, ARG_C, MGE_C, VF_C, Phylum, Genus

# Define the summary function: input a gene column name, return a list of phylum and genus statistics
summarise_gene <- function(data, gene_col) {
  # Phylum-level statistics
  phylum_df <- data %>%
    filter(!is.na(Phylum) & Phylum != "") %>%
    group_by(Phylum) %>%
    summarise(
      Total = sum(!!sym(gene_col), na.rm = TRUE),
      MAG_count = n(),
      .groups = "drop"
    ) %>%
    arrange(desc(Total))
  
  # Genus-level statistics (exclude unclassified genera)
  genus_df <- data %>%
    filter(!is.na(Genus) & Genus != "" & !grepl("unclassified", Genus, ignore.case = TRUE)) %>%
    group_by(Genus) %>%
    summarise(
      Total = sum(!!sym(gene_col), na.rm = TRUE),
      MAG_count = n(),
      .groups = "drop"
    ) %>%
    arrange(desc(Total))
  
  # Merge into one data frame (for single-sheet output)
  bind_rows(
    data.frame(Level = "Phylum", phylum_df %>% rename(Name = Phylum)),
    data.frame(Level = "Genus", genus_df %>% rename(Name = Genus))
  )
}

# Generate the statistics tables for the three genes separately
arg_result <- summarise_gene(result, "ARG_C")
mge_result <- summarise_gene(result, "MGE_C")
vf_result  <- summarise_gene(result, "VF_C")

# Output to one Excel file, one sheet per gene
write_xlsx(
  list(ARG = arg_result, MGE = mge_result, VF = vf_result),
  path = "Gene_stats_by_Phylum_Genus.xlsx"
)


###########################################Community NMDS analysis ############################################
# ============================================================
# NMDS analysis of PM vs NW (Bray-Curtis) + PERMANOVA (9999 permutations)
# ============================================================
otu_tax_combined <- read.csv("MAGs.TPM.tax.csv", row.names = 1, check.names = FALSE)
species_B=otu_tax_combined[otu_tax_combined$Kingdom=="d__Bacteria",]
species_B <- species_B[-nrow(species_B), ]
colnames(species_B )
Gro_species_B <- species_B[,(ncol(species_B)-6):ncol(species_B)]
species_B <- species_B %>%
  select(-any_of(c("PM10-1","PM10-2","PM10-3","PM5-4","PM5-5","PM5-6")))
otu_no_tax <- species_B[, 1:(ncol(species_B)-7)]
otus <- otu_no_tax

library(tidyverse)
library(vegan)


# 1. Extract sample columns ------------------------------------------------
#sample_cols <- names(ARGs)[-(1:2)]
sample_cols <- names(otus)
##
pm_cols <- grep("PM", sample_cols, value = TRUE)
nw_cols <- grep("NW", sample_cols, value = TRUE)
##
pm_cols <- grep("PF", sample_cols, value = TRUE)
nw_cols <- grep("ND", sample_cols, value = TRUE)
pm_cols <- unlist(list(
  grep("FPB", sample_cols, value = TRUE),
  grep("FPD", sample_cols, value = TRUE)
))
nw_cols <- unlist(list(
  grep("NFA", sample_cols, value = TRUE),
  grep("NFF", sample_cols, value = TRUE)
))
##
pm_cols <- unlist(list(
  grep("HFB", sample_cols, value = TRUE),
  grep("HFD", sample_cols, value = TRUE)
))
nw_cols <- unlist(list(
  grep("NHA", sample_cols, value = TRUE),
  grep("NHF", sample_cols, value = TRUE)
))



# 2. Build the community matrix (samples × species)
comm <- otus %>%
  rownames_to_column("Subtype") %>%          # Convert the row names (species) into a column
  select(Subtype, all_of(c(pm_cols, nw_cols))) %>%
  column_to_rownames("Subtype") %>%
  t() %>%
  as.data.frame() %>%
  mutate(across(everything(), as.numeric))

# 3. Grouping
group <- factor(c(rep("PM", length(pm_cols)), rep("NW", length(nw_cols))))

# 4. Bray-Curtis distance matrix
bc_dist <- vegdist(comm, method = "bray")

# 5. PERMANOVA (9999 permutations)
set.seed(123)
permanova_res <- adonis2(bc_dist ~ group, permutations = 9999)
print(permanova_res)
p_val <- permanova_res$`Pr(>F)`[1]

# 6. NMDS
set.seed(123)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 20, autotransform = FALSE)
stress <- round(nmds$stress, 3)

scores <- as.data.frame(scores(nmds, display = "sites"))
scores$Group <- group

# 7. Plot (confidence ellipses)
ggplot(scores, aes(x = NMDS1, y = NMDS2, color = Group)) +
  geom_point(size = 2.5, alpha = 0.7) +
  stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.8) +
  scale_color_manual(values = c("PM" = "#FB8072", "NW" = "#80B1D3")) +
  labs(
    x = "NMDS1", y = "NMDS2",
    title = "NMDS of OTU profiles (PM vs NW, Bray-Curtis)",   # Title changed to OTU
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
##########NMDS analysis of early vs late winter，
# ============================================================
# NMDS: early vs late winter (4 media × 2 periods)
# Early period gets the E_ prefix, late period gets the L_ prefix
# ============================================================
library(tidyverse)
library(vegan)
library(ggforce)
library(colorspace)


# ---------- 0. Ensure otus is a data.frame with unique column names ----------
otus <- as.data.frame(otus)
colnames(otus) <- make.unique(colnames(otus))
sample_cols <- colnames(otus)   # All columns are samples

# ---------- 1. Define early/late keywords and extract column names ---------------
early_keys <- c("PM", "PF", "FPB", "FPD", "HFB", "HFD")
late_keys  <- c("NW", "ND", "NFA", "NFF", "NHA", "NHF")

early_orig <- sample_cols[grepl(paste(early_keys, collapse = "|"), sample_cols)]
late_orig  <- sample_cols[grepl(paste(late_keys, collapse = "|"), sample_cols)]

# ---------- 2. Construct new column names (add prefixes) ---------------------------
early_new <- paste0("E_", early_orig)
late_new  <- paste0("L_", late_orig)

# ---------- 3. Build the combined data frame (Subtype + sample columns) ----------------
df_early <- otus %>%
  rownames_to_column("Subtype") %>%      # Convert the row names (species) to a column
  select(Subtype, all_of(early_orig)) %>%
  rename_with(~ early_new, all_of(early_orig))

df_late <- otus %>%
  rownames_to_column("Subtype") %>%
  select(Subtype, all_of(late_orig)) %>%
  rename_with(~ late_new, all_of(late_orig))

df_combined <- inner_join(df_early, df_late, by = "Subtype")

# ---------- 4. Generate the community matrix (samples × Subtype) ------------------
comm <- df_combined %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix() %>%
  t() %>%
  as.data.frame()

# ---------- 5. Sample information table --------------------------------------
sample_info <- data.frame(
  Sample = c(early_new, late_new),
  Period = factor(c(rep("Early", length(early_new)), rep("Late", length(late_new)))),
  Medium = factor(c(
    case_when(
      grepl("PM", early_orig) ~ "Water",
      grepl("PF", early_orig) ~ "Sediment",
      grepl("FPB|FPD", early_orig) ~ "Feces",
      grepl("HFB|HFD", early_orig) ~ "Feather"
    ),
    case_when(
      grepl("NW", late_orig) ~ "Water",
      grepl("ND", late_orig) ~ "Sediment",
      grepl("NFA|NFF", late_orig) ~ "Feces",
      grepl("NHA|NHF", late_orig) ~ "Feather"
    )
  )),
  row.names = c(early_new, late_new)
)

comm <- comm[sample_info$Sample, ]

# ---------- 6. Bray-Curtis distance matrix & PERMANOVA ----------------
bc_dist <- vegdist(comm, method = "bray")
set.seed(123)
permanova_res <- adonis2(bc_dist ~ sample_info$Period, permutations = 9999)
p_val <- permanova_res$`Pr(>F)`[1]
print(permanova_res)

# ---------- 7. NMDS ordination ---------------------------------------
set.seed(123)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 20, autotransform = FALSE)
stress <- round(nmds$stress, 3)

scores <- as.data.frame(scores(nmds, display = "sites"))
colnames(scores) <- c("NMDS1", "NMDS2")
scores$Sample <- rownames(scores)
scores <- left_join(scores, sample_info, by = "Sample")

# ---------- 8. Shape & color mapping --------------------------------
medium_shapes_fill <- c("Water" = 21, "Sediment" = 22, "Feces" = 23, "Feather" = 24)
medium_base_colors <- c("Water" = "#377EB8", "Sediment" = "#8DD3C7",
                        "Feces" = "#FB8072", "Feather" = "#BC80DB")

scores <- scores %>%
  mutate(
    PointColor = if_else(Period == "Early",
                         medium_base_colors[Medium],
                         lighten(medium_base_colors[Medium], amount = 0.4))
  )

# ---------- 9. Draw the NMDS plot -----------------------------------
ggplot(scores, aes(x = NMDS1, y = NMDS2)) +
  geom_mark_ellipse(aes(colour = Period, label = Period),
                    fill = NA, alpha = 1, show.legend = FALSE,
                    expand = unit(2, "mm"), label.fontsize = 0) +
  geom_point(aes(shape = Medium, fill = PointColor),
             color = "#D9D9D9", size = 3, stroke = 0.4) +
  scale_shape_manual(values = medium_shapes_fill) +
  scale_fill_identity() +
  scale_colour_manual(values = c("Early" = "#AA3A49", "Late" = "#487DB2")) +
  xlim(-3, 5) + ylim(-2.5, 2.5) +
  labs(
    x = "NMDS1", y = "NMDS2",
    title = "NMDS of OTU profiles (Early vs Late winter)",   # Title changed
    subtitle = paste0("Stress = ", stress,
                      "  |  PERMANOVA: P = ", format.pval(p_val, digits = 3),
                      " (9999 permutations)")
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )
#####
# Install: install.packages("svDialogs")
library(svDialogs)
library(dplyr)

# Count the number of species in each phylum
species_per_phylum <- Gro_species_B %>%
  group_by(Phylum) %>%
  summarise(物种数 = n_distinct(Species)) %>%
  arrange(desc(物种数))

##################################Shared hosts###############################################

library(dplyr)
names(result)
head(result[, c("ARG_C", "MGE_C", "VF_C")])
dat <- result %>%
  mutate(
    ARG = ifelse(ARG_C > 0, 1, 0),
    MGE = ifelse(MGE_C > 0, 1, 0),
    VF  = ifelse(VF_C > 0, 1, 0)
  )
# Custom function: pairwise Fisher's exact test
pairwise_fisher <- function(data, var1, var2) {
  tab <- table(data[[var1]], data[[var2]])
  test <- fisher.test(tab)
  list(
    table = tab,
    odds_ratio = as.numeric(test$estimate),
    p_value = test$p.value
  )
}

# ARG vs MGE
pairwise_fisher(dat, "ARG", "MGE")
# ARG vs VF
pairwise_fisher(dat, "ARG", "VF")
# MGE vs VF
pairwise_fisher(dat, "MGE", "VF")
# Number of MAGs containing all three
obs_all <- sum(dat$ARG & dat$MGE & dat$VF)
N <- nrow(dat)
obs_prop <- obs_all / N
p_ARG <- mean(dat$ARG)
p_MGE <- mean(dat$MGE)
p_VF  <- mean(dat$VF)
exp_prop <- p_ARG * p_MGE * p_VF   # Expected proportion under the independence assumption
exp_all <- exp_prop * N
# Assume the observed count follows Binomial(N, p=exp_prop)
binom.test(obs_all, N, p = exp_prop, alternative = "greater")
set.seed(123)
n_perm <- 9999
null_dist <- replicate(n_perm, {
  # Shuffle each column separately to break the co-occurrence structure
  perm_ARG <- sample(dat$ARG)
  perm_MGE <- sample(dat$MGE)
  perm_VF  <- sample(dat$VF)
  sum(perm_ARG & perm_MGE & perm_VF)
})

# Observed count
obs_stat <- sum(dat$ARG & dat$MGE & dat$VF)
# One-sided p-value (proportion >= the observed count)
p_perm <- (sum(null_dist >= obs_stat) + 1) / (n_perm + 1)
obs_stat
p_perm
#######################################################################################
