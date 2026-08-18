#HGT############

library(tidyverse)
library(pheatmap)

# -----------------------------
# 1. Read data
# -----------------------------
ARG <- read.csv("ARG_HGT.csv", row.names = 1, check.names = FALSE)
MGE <- read.csv("MGE_HGT.csv", row.names = 1, check.names = FALSE)

# Keep only common MAGs
common_MAG <- intersect(rownames(ARG), rownames(MGE))
ARG <- ARG[common_MAG, ]
MGE <- MGE[common_MAG, ]

# -----------------------------
# 2. Build ARG-MGE combination modules for each MAG
# -----------------------------
ARG_MGE_module <- list()
for (mag in rownames(ARG)) {
  arg_list <- colnames(ARG)[ARG[mag, ] > 0]
  mge_list <- colnames(MGE)[MGE[mag, ] > 0]
  
  if (length(arg_list) > 0 && length(mge_list) > 0) {
    # Generate all combinations
    modules <- paste(rep(mge_list, each = length(arg_list)),
                     rep(arg_list, length(mge_list)),
                     sep = "-")
  } else {
    modules <- character(0)
  }
  ARG_MGE_module[[mag]] <- modules
}

# -----------------------------
# 3. Pairwise MAG comparison (number of shared modules)
# -----------------------------
MAGs <- names(ARG_MGE_module)
n <- length(MAGs)

# Initialize the sparse matrix (stored as a matrix, iterate the upper triangle only)
HGT_matrix <- matrix(0, nrow = n, ncol = n, dimnames = list(MAGs, MAGs))

for (i in 1:(n-1)) {
  for (j in (i+1):n) {
    shared <- intersect(ARG_MGE_module[[i]], ARG_MGE_module[[j]])
    cnt <- length(shared)
    if (cnt > 0) {
      HGT_matrix[i, j] <- HGT_matrix[j, i] <- cnt
    }
  }
}

# -----------------------------
# 4. Optional: normalize to Jaccard similarity
#    Jaccard = shared / (total_i + total_j - shared)
# -----------------------------
# If Jaccard is needed, uncomment below
# total_modules <- sapply(ARG_MGE_module, length)
# for (i in 1:(n-1)) {
#   for (j in (i+1):n) {
#     if (HGT_matrix[i, j] > 0) {
#       denom <- total_modules[i] + total_modules[j] - HGT_matrix[i, j]
#       HGT_matrix[i, j] <- HGT_matrix[j, i] <- HGT_matrix[i, j] / denom
#     }
#   }
# }

# -----------------------------
# 5. Output the raw shared-module-count matrix
# -----------------------------
write.csv(HGT_matrix, "MAG_pair_ARG_MGE_shared_modules.csv")

# -----------------------------
# 6. Draw the heatmap (remove all-zero rows/columns)
# -----------------------------
keep <- rowSums(HGT_matrix) > 0
if (sum(keep) > 1) {
  HGT_heatmap <- HGT_matrix[keep, keep]
  pheatmap(
    HGT_heatmap,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    border_color = NA,
    fontsize_row = 8,
    fontsize_col = 8,
    main = "MAG-MAG shared ARG-MGE modules"
  )
} else {
  message("没有足够非零行来绘制热图。")
}

# -----------------------------
# 7. Extract the list of HGT events (non-zero pairs)
# -----------------------------
# Use which to extract non-zero indices; more efficient than melt
idx <- which(HGT_matrix > 0, arr.ind = TRUE)
HGT_table <- data.frame(
  MAG1 = rownames(HGT_matrix)[idx[, 1]],
  MAG2 = colnames(HGT_matrix)[idx[, 2]],
  Shared_modules = HGT_matrix[idx]
) %>%
  filter(MAG1 != MAG2) %>%
  arrange(desc(Shared_modules))

write.csv(HGT_table, "Potential_HGT_events_MAG_pairs.csv", row.names = FALSE)

# -----------------------------
# 8. Check the strongest connections (top 20)
# -----------------------------
head(HGT_table, 20) %>% print()



library(igraph)
library(ggraph)

# -----------------------------
# 1. Read the shared-event table you generated
# -----------------------------
HGT_table <- read.csv("Potential_HGT_events_MAG_pairs.csv")

# -----------------------------
# 2. Filter weak connections (for a clearer graph)
#    Suggested to filter edges with shared module count >= 2 or 3 to avoid a tangled graph
# -----------------------------
edge_threshold <-4  # If your network is too dense, change to 3 or 4
filtered_edges <- HGT_table %>%
  filter(Shared_modules >= edge_threshold)

# -----------------------------
# 3. Create the igraph object
# -----------------------------
# First get the list of all MAG nodes so isolated nodes also appear in the graph
all_mags <- unique(c(filtered_edges$MAG1, filtered_edges$MAG2))

g <- graph_from_data_frame(
  d = filtered_edges,
  vertices = data.frame(name = all_mags),
  directed = FALSE
)

# -----------------------------
# 4. Add node attributes (optional: distinguish source samples)
#    Assuming MAG names are like "FPB10.Bin5", you can extract "FPB10" as the group
# -----------------------------
V(g)$group <- sub("\\..*", "", V(g)$name)  # Use the part before the first "." as the group

# -----------------------------
# 5. Plot (use ggraph for publication-quality output)
# -----------------------------
set.seed(42)  # Fix the layout seed so the graph position stays the same across runs
p <- ggraph(g, layout = "fr") +  # Fruchterman-Reingold layout
  # Draw edges: thickness and transparency by shared count
  geom_edge_link(aes(edge_width = Shared_modules, edge_alpha = Shared_modules), 
                 color = "gray50", show.legend = TRUE) +
  # Draw nodes: colored by source-sample group
  geom_node_point(aes(color = group), size = 4) +
  # Adjust node colors (optional; use default if there are too many groups)
  scale_color_viridis_d(option = "turbo", name = "MAG来源") +
  # Edge-width legend settings
  scale_edge_width(range = c(0.5, 3), name = "共享模块数") +
  scale_edge_alpha(range = c(0.4, 1)) +
  # Add node labels (optional; comment out if there are too many MAGs)
  geom_node_text(aes(label = name), repel = TRUE, size = 2.5, color = "black") +
  theme_void() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
  ) +
  labs(title = "MAGs潜在水平基因转移（HGT）网络图\n(基于共享ARG-MGE模块)")
p
# -----------------------------
# 6. Save the plot
# -----------------------------
ggsave("MAG_HGT_network.pdf", p, width = 12, height = 10)
ggsave("MAG_HGT_network.png", p, width = 12, height = 10, dpi = 300)


library(tidyverse)

# Read the edge table (ensure the file exists)
df <- read.csv("Potential_HGT_events_MAG_pairs.csv")

# 1. Filter self-loops
df <- df %>% filter(MAG1 != MAG2)

# 2. Standardize pairs (make MAG1 always < MAG2)
swap <- df$MAG1 > df$MAG2
if (any(swap)) {
  temp <- df$MAG1[swap]
  df$MAG1[swap] <- df$MAG2[swap]
  df$MAG2[swap] <- temp
}

# 3. Deduplicate
df_unique <- df %>% distinct(MAG1, MAG2, .keep_all = TRUE)

# 4. Export the deduplicated edge table
write.csv(df_unique, "Gephi_HGT_edges_dedup.csv", row.names = FALSE)
edges <- read.csv("Gephi_HGT_edges_dedup.csv", stringsAsFactors = FALSE)

# Normalize: divide all weights by the maximum
max_w <- max(edges$weight)
edges$weight_norm <- edges$weight / max_w

# Export the new edge table (keep the raw weight and the normalized one)
write.csv(edges, "Gephi_HGT_edges_norm1.csv", row.names = FALSE)
edges <- read.csv("Gephi_HGT_edges_norm1.csv", stringsAsFactors = FALSE) %>%
  mutate(
    correlation = 1,
    cor = 1
  )

write.csv(edges, "Gephi_HGT_edges_with_cor.csv", row.names = FALSE)
# Read the annotation file, take the first column (MAG ID) and the last 7 columns
tax <- read_excel("MAGs.TPM.tax.xlsx")
annot <- tax %>% select(MAG = "MAGs", Phylum, Class, Order, Family, Genus, Species)

# Use common_MAG as rows and match annotations directly
node_attr <- data.frame(MAG = common_MAG) %>%
  left_join(annot, by = "MAG")
# Export
write.csv(node_attr, "Gephi_HGT_notes.csv", row.names = FALSE)







# ============================
# 0. Preparation
# ============================
# Assume HGT_matrix (symmetric matrix) and the MAGs vector already exist
# Extract genus from MAG names (split by underscore, take the first part)
genus <- sapply(MAGs, function(x) strsplit(x, "_")[[1]][1])
# If a taxonomy table is available, use merge instead

# Convert the matrix to triples (avoid double-counting undirected edges)
edges <- which(HGT_matrix > 0 & upper.tri(HGT_matrix), arr.ind = TRUE)
edge_df <- data.frame(
  MAG1 = MAGs[edges[, 1]],
  MAG2 = MAGs[edges[, 2]],
  Shared_Count = HGT_matrix[edges]
)

# ============================
# 1. Total HGT events at the genus-pair level (top three)
# ============================
# Add the genus of the two MAGs to each edge
edge_df$Genus1 <- genus[edges[, 1]]
edge_df$Genus2 <- genus[edges[, 2]]

# Aggregate genus pairs (ignore direction, sort the pair for consistency)
edge_df <- edge_df %>%
  mutate(
    Pair = ifelse(Genus1 < Genus2, 
                  paste(Genus1, Genus2, sep = " - "),
                  paste(Genus2, Genus1, sep = " - "))
  )

genus_pair_stats <- edge_df %>%
  group_by(Pair) %>%
  summarise(
    Total_Shared = sum(Shared_Count),  # Total shared modules across all MAG pairs between these genera
    N_MAG_pairs = n(),                 # How many MAG pairs are involved
    .groups = "drop"
  ) %>%
  arrange(desc(Total_Shared))

top3_genus_pairs <- head(genus_pair_stats, 3)
print(top3_genus_pairs)

# ============================
# 2. Most commonly shared ARG–MGE modules (top five)
# ============================
# Needs the raw module list: extract modules from each MAG and match them to edges
# Build the vector of specific modules shared by each edge
get_shared_modules <- function(i, j) {
  intersect(ARG_MGE_module[[MAGs[i]]], ARG_MGE_module[[MAGs[j]]])
}

# Collect modules from all edges that have sharing
module_list <- lapply(1:nrow(edge_df), function(k) {
  i <- which(MAGs == edge_df$MAG1[k])
  j <- which(MAGs == edge_df$MAG2[k])
  get_shared_modules(i, j)
})
names(module_list) <- paste(edge_df$MAG1, edge_df$MAG2, sep = "|")

# Flatten into a long table
module_df <- stack(module_list)
names(module_df) <- c("Module", "MAG_Pair")

# Count the number of MAG pairs each module appears in (i.e., how many pairs share it)
top5_modules <- module_df %>%
  count(Module, sort = TRUE) %>%
  head(5)
print(top5_modules)

# ============================
# 3. Additional useful metrics
# ============================

# 3.1 MAG "HGT partner count" and "total shared modules" (degree centrality)
mag_stats <- data.frame(
  MAG = MAGs,
  Genus = genus,
  Degree = rowSums(HGT_matrix > 0),           # Number of other MAGs sharing a relationship
  Total_Shared = rowSums(HGT_matrix)          # Total shared-module count for this MAG
) %>% arrange(desc(Total_Shared))
head(mag_stats, 10)

# 3.2 Within-genus vs between-genus HGT event comparison
edge_df <- edge_df %>%
  mutate(Type = ifelse(Genus1 == Genus2, "Within genus", "Between genera"))

type_stats <- edge_df %>%
  group_by(Type) %>%
  summarise(Total_Shared = sum(Shared_Count),
            N_Pairs = n(),
            .groups = "drop")
print(type_stats)

# 3.3 Module size distribution (how many distinct MAGs each module appears in)
# Summarize module occurrences across all MAGs
all_modules <- unlist(ARG_MGE_module)
module_mag_count <- table(all_modules) %>% as.data.frame()
colnames(module_mag_count) <- c("Module", "N_MAGs")
module_mag_count <- module_mag_count %>% arrange(desc(N_MAGs))
head(module_mag_count, 10)

# 3.4 Network density (overall HGT connectivity)
possible_edges <- n*(n-1)/2
actual_edges <- nrow(edge_df)
density <- actual_edges / possible_edges
print(paste("Network density:", round(density, 4)))

