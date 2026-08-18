library(tibble)
library(dplyr)
library(readxl)   
library(vegan)
library(tidyr)
library(Hmisc)
library(dplyr)

#####Network co-occurrence###################################################################################################Early-period data preparation#################
ARGs <- read.delim("./SARG/SARG.subtype.profile.xls", sep = "\t", check.names = FALSE)

#####
MGE_ALL <- read.delim("./MGE//MGE.profile.xls", sep = "\t", check.names = FALSE)
# 2. Identify sample columns (excluding GeneID, DBid, SubType, Type)
sample_cols <- setdiff(colnames(MGE_ALL), c("GeneID", "DBid", "SubType", "Type"))
# 3. Sum sample columns by Type and SubType
# Using dplyr is more intuitive (install and load dplyr first)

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
##########################ARG-bacteria network co-occurrence#################################
# Assume otus and ARGs are already loaded, and:
# - otus is a data.frame with rows as species (OTUs) and columns as samples
# - ARGs is a data.frame with columns "Type", "Subtype" and sample columns (the rest)

# 1. Extract column names containing "PM" and "NW" (case-insensitive)
otus_samples <- colnames(otus)
args_samples <- setdiff(colnames(ARGs), c("Type", "Subtype"))

# PM samples
pm_otus_cols <- grep("PM", otus_samples, ignore.case = TRUE, value = TRUE)
pm_args_cols <- grep("PM", args_samples, ignore.case = TRUE, value = TRUE)

# NW samples
nw_otus_cols <- grep("NW", otus_samples, ignore.case = TRUE, value = TRUE)
nw_args_cols <- grep("NW", args_samples, ignore.case = TRUE, value = TRUE)

# 2. Extract the OTU subset (keep row names)
otus_PM <- otus[, pm_otus_cols, drop = FALSE]
otus_NW <- otus[, nw_otus_cols, drop = FALSE]

# 3. Extract the ARG subset, summarize by Subtype, and set Subtype as row names
prepare_args <- function(data, sample_cols) {
  # Select Type, Subtype and the target sample columns
  sub <- data[, c("Type", "Subtype", sample_cols), drop = FALSE]
  # Group by Subtype and sum numeric columns (handle possible duplicate Subtypes)
  sub_sum <- sub %>%
    group_by(Subtype) %>%
    summarise(across(where(is.numeric), sum, na.rm = TRUE), .groups = "drop")
  # Set Subtype as row names and remove the Type column (if present; it disappears after summarizing)
  sub_sum <- as.data.frame(sub_sum)
  rownames(sub_sum) <- sub_sum$Subtype
  sub_sum$Subtype <- NULL
  return(sub_sum)
}

# Generate ARGs_PM and ARGs_NW
ARGs_PM <- prepare_args(ARGs, pm_args_cols)
ARGs_NW <- prepare_args(ARGs, nw_args_cols)

# Check the results
cat("otus_PM 维度:", dim(otus_PM), "\n")
cat("otus_NW 维度:", dim(otus_NW), "\n")
cat("ARGs_PM 维度:", dim(ARGs_PM), "\n")
cat("ARGs_NW 维度:", dim(ARGs_NW), "\n")

otus_PM
otus_NW
ARGs_PM
ARGs_NW
# Define the filter function: keep rows with value > 0 in at least pct*100% of samples
filter_prevalence <- function(mat, pct = 0.3) {
  # Compute the proportion of non-zero samples per row
  prevalence <- rowSums(mat > 100, na.rm = TRUE) / ncol(mat)
  mat[prevalence >= pct, , drop = FALSE]
}
# Apply filtering
otus_PM_filt  <- filter_prevalence(otus_PM)
otus_NW_filt  <- filter_prevalence(otus_NW)
####
# Define the function: select the top-N OTUs by relative abundance, return the raw abundance subset
select_top_by_rel <- function(otu_mat, top_n = 1500) {
  # Compute the relative abundance (each sample divided by the total)
  rel_mat <- sweep(otu_mat, 2, colSums(otu_mat), FUN = "/")
  # Compute the mean relative abundance of each OTU across all samples
  mean_rel <- rowMeans(rel_mat, na.rm = TRUE)
  # Sort by mean relative abundance descending, take the names of the top_n OTUs
  top_otus <- names(sort(mean_rel, decreasing = TRUE))[1:min(top_n, nrow(otu_mat))]
  # Return the subset of the raw abundance matrix
  otu_mat[top_otus, , drop = FALSE]
}

# Apply to PM and NW separately
otus_PM_top1500 <- select_top_by_rel(otus_PM_filt, top_n = 1500)
otus_NW_top1500 <- select_top_by_rel(otus_NW_filt, top_n = 1500)
# Check the result dimensions
dim(otus_PM_top1500)
dim(otus_NW_top1500)
union_otus <- union(rownames(otus_PM_top1500), rownames(otus_NW_top1500))

# 2. Extract these OTUs from the raw filtered abundance matrix
#    (assume the raw filtered abundance matrices are otus_PM_filt and otus_NW_filt)
otus_PM_union <- otus_PM_filt[rownames(otus_PM_filt) %in% union_otus, , drop = FALSE]
otus_NW_union <- otus_NW_filt[rownames(otus_NW_filt) %in% union_otus, , drop = FALSE]
common_otus <- intersect(rownames(otus_PM_union), rownames(otus_NW_union))
# Extract the common OTUs separately
otus_PM_common <- otus_PM_union[common_otus, , drop = FALSE]
otus_NW_common <- otus_NW_union[common_otus, , drop = FALSE]
# Check the dimensions (both should have the same number of rows)
dim(otus_PM_common)
dim(otus_NW_common)
####
filter_prevalence <- function(mat, pct = 0.05) {
  # Compute the proportion of non-zero samples per row
  prevalence <- rowSums(mat > 0, na.rm = TRUE) / ncol(mat)
  mat[prevalence >= pct, , drop = FALSE]
}
ARGs_PM_filt  <- filter_prevalence(ARGs_PM)
ARGs_NW_filt  <- filter_prevalence(ARGs_NW)



otus_PM_filt
otus_NW_filt
ARGs_PM_filt
ARGs_NW_filt

# ---------- 3. Transpose (rows are samples, columns are features)----------
otu_PM_t <- t(otus_PM_common)
otu_NW_t <- t(otus_NW_common)
arg_PM_t <- t(ARGs_PM_filt)
arg_NW_t <- t(ARGs_NW_filt)

# ---------- 4. Align samples (ensure OTU and ARGs have the same sample order)----------
common_PM <- intersect(rownames(otu_PM_t), rownames(arg_PM_t))
common_NW <- intersect(rownames(otu_NW_t), rownames(arg_NW_t))

otu_PM_t <- otu_PM_t[common_PM, , drop = FALSE]
arg_PM_t <- arg_PM_t[common_PM, , drop = FALSE]
otu_NW_t <- otu_NW_t[common_NW, , drop = FALSE]
arg_NW_t <- arg_NW_t[common_NW, , drop = FALSE]

# ---------- 5. Merge the OTU and ARG matrices ----------
data_PM <- cbind(otu_PM_t, arg_PM_t)
data_NW <- cbind(otu_NW_t, arg_NW_t)

# ---------- 6. Compute the Spearman correlation matrix ----------
cor_PM <- rcorr(as.matrix(data_PM), type = "spearman")
cor_NW <- rcorr(as.matrix(data_NW), type = "spearman")

# Check the result structure
str(cor_PM)   # Contains $r (correlation), $n (sample count), $P (p-value)
str(cor_NW)
######Data statistics#######################################
# Load the required packages
library(Hmisc)
library(dplyr)

# ========== Define the statistics function ==========
count_arg_edges <- function(cor_obj, arg_names, p_thresh = 0.05, rho_thresh = 0.6) {
  # Extract the matrix
  r_mat <- cor_obj$r
  p_raw <- cor_obj$P
  
  # BH correction (entire lower triangle)
  p_vec <- p_raw[lower.tri(p_raw)]
  p_adj_vec <- p.adjust(p_vec, method = "BH")
  p_adj <- p_raw
  p_adj[lower.tri(p_adj)] <- p_adj_vec
  p_adj <- as.matrix(Matrix::forceSymmetric(p_adj, uplo = "L"))
  
  # Build the edge table
  edges <- as.data.frame(as.table(r_mat)) %>%
    rename(Var1 = Var1, Var2 = Var2, rho = Freq)
  
  p_df <- as.data.frame(as.table(p_adj)) %>%
    rename(Var1 = Var1, Var2 = Var2, p_adj = Freq)
  
  edges <- edges %>%
    left_join(p_df, by = c("Var1", "Var2")) %>%
    filter(Var1 != Var2,
           Var1 %in% arg_names | Var2 %in% arg_names,  # At least one end is an ARG
           p_adj < p_thresh,
           abs(rho) >= rho_thresh) %>%
    distinct(Var1, Var2, .keep_all = TRUE)   # Deduplicate undirected edges
  
  # Count positive/negative edges
  n_total <- nrow(edges)
  n_pos <- sum(edges$rho > 0)
  n_neg <- sum(edges$rho < 0)
  
  list(edges = edges, total = n_total, positive = n_pos, negative = n_neg)
}

# ========== Run the PM group ==========
arg_nodes_pm <- rownames(ARGs_PM_filt)   # ARG subtype names
pm_stats <- count_arg_edges(cor_PM, arg_nodes_pm)

# ========== Run the NW group ==========
arg_nodes_nw <- rownames(ARGs_NW_filt)
nw_stats <- count_arg_edges(cor_NW, arg_nodes_nw)

# ========== Output the results ==========
cat("====================================\n")
cat("         PM 组 ARG 相关显著边统计\n")
cat("====================================\n")
cat("总边数:", pm_stats$total, "\n")
cat("正相关边 (rho > 0):", pm_stats$positive, "\n")
cat("负相关边 (rho < 0):", pm_stats$negative, "\n\n")

cat("====================================\n")
cat("         NW 组 ARG 相关显著边统计\n")
cat("====================================\n")
cat("总边数:", nw_stats$total, "\n")
cat("正相关边 (rho > 0):", nw_stats$positive, "\n")
cat("负相关边 (rho < 0):", nw_stats$negative, "\n")
######Data statistics1#######################################

# Enhanced statistics function: returns edge counts and standardized metrics
count_arg_edges_std <- function(cor_obj, arg_names, p_thresh = 0.01, rho_thresh = 0.8) {
  r_mat <- cor_obj$r
  p_raw <- cor_obj$P
  
  # BH correction
  p_vec <- p_raw[lower.tri(p_raw)]
  p_adj_vec <- p.adjust(p_vec, method = "BH")
  p_adj <- p_raw
  p_adj[lower.tri(p_adj)] <- p_adj_vec
  p_adj <- as.matrix(Matrix::forceSymmetric(p_adj, uplo = "L"))
  
  # Edge table
  edges <- as.data.frame(as.table(r_mat)) %>%
    rename(Var1 = Var1, Var2 = Var2, rho = Freq)
  
  p_df <- as.data.frame(as.table(p_adj)) %>%
    rename(Var1 = Var1, Var2 = Var2, p_adj = Freq)
  
  edges <- edges %>%
    left_join(p_df, by = c("Var1", "Var2")) %>%
    filter(Var1 != Var2,
           Var1 %in% arg_names | Var2 %in% arg_names,
           p_adj < p_thresh,
           abs(rho) >= rho_thresh) %>%
    distinct(Var1, Var2, .keep_all = TRUE)
  
  # All node names (from the correlation matrix)
  all_nodes <- rownames(r_mat)
  n_total <- length(all_nodes)
  n_arg <- length(arg_names)
  n_other <- n_total - n_arg
  
  # Theoretical maximum edges (at least one end is an ARG, undirected)
  # = possible edges within ARGs + possible edges between ARGs and other nodes
  max_edges <- choose(n_arg, 2) + n_arg * n_other   # choose(n_arg,2) = n_arg*(n_arg-1)/2
  
  # Actual edge count
  n_edges <- nrow(edges)
  n_pos <- sum(edges$rho > 0)
  n_neg <- sum(edges$rho < 0)
  
  # Standardized metrics
  density <- n_edges / max_edges          # Edge density
  avg_degree <- n_edges / n_arg           # Average ARG degree
  pos_density <- n_pos / max_edges
  neg_density <- n_neg / max_edges
  
  list(
    edges = edges,
    total_edges = n_edges,
    positive = n_pos,
    negative = n_neg,
    max_possible_edges = max_edges,
    density = density,
    avg_arg_degree = avg_degree,
    pos_density = pos_density,
    neg_density = neg_density
  )
}

# PM group statistics
arg_pm <- rownames(ARGs_PM_filt)
pm_stats <- count_arg_edges_std(cor_PM, arg_pm)

# NW group statistics
arg_nw <- rownames(ARGs_NW_filt)
nw_stats <- count_arg_edges_std(cor_NW, arg_nw)

# Print the comparison results
cat("================== PM 与 NW ARG相关边标准化比较 ==================\n")
cat("PM 总节点数:", length(rownames(cor_PM$r)), 
    "  ARGs 节点数:", length(arg_pm), "\n")
cat("PM 总边数:", pm_stats$total_edges, 
    " (正:", pm_stats$positive, "负:", pm_stats$negative, ")\n")
cat("PM 最大可能边数:", pm_stats$max_possible_edges, 
    "  边密度:", round(pm_stats$density, 4),
    "  ARG平均度:", round(pm_stats$avg_arg_degree, 2), "\n\n")

cat("NW 总节点数:", length(rownames(cor_NW$r)), 
    "  ARGs 节点数:", length(arg_nw), "\n")
cat("NW 总边数:", nw_stats$total_edges, 
    " (正:", nw_stats$positive, "负:", nw_stats$negative, ")\n")
cat("NW 最大可能边数:", nw_stats$max_possible_edges, 
    "  边密度:", round(nw_stats$density, 4),
    "  ARG平均度:", round(nw_stats$avg_arg_degree, 2), "\n")
######Data statistics2#######################################
# 1. Confirm the correct correlation matrix is used (ARGs + MGEs + VFs only)
# If cor_PM_G and cor_NW_G are not yet defined, run:
# cor_PM_G <- rcorr(as.matrix(data_PM), type = "spearman")   # data_PM is the combination of arg_PM_t, mge_PM_t, vf_PM_t
# cor_NW_G <- rcorr(as.matrix(data_NW), type = "spearman")   # Same for NW

# 2. Get the common ARG subtype names
common_args <- intersect(rownames(ARGs_PM_filt), rownames(ARGs_NW_filt))
cat("共有的 ARG 亚型数量:", length(common_args), "\n")

# 3. Use the existing function to extract edge tables (re-call here, or reuse the previous pm_stats$edges and nw_stats$edges)
# Note: the edges data frame returned earlier contains all significant ARG-related edges; we use it directly to compute each ARG's degree
# If not saved before, run:
# arg_pm <- rownames(ARGs_PM_filt)
# pm_edges <- count_arg_edges(cor_PM_G, arg_pm)$edges
# nw_edges <- count_arg_edges(cor_NW_G, arg_nw)$edges

# For convenience, directly use the previously generated pm_stats$edges and nw_stats$edges
# (but ensure they are based on cor_PM_G and cor_NW_G; if cor_PM was used earlier, recompute with cor_PM_G)
pm_edges <- pm_stats$edges   # If pm_stats came from cor_PM_G, it is correct; otherwise recompute
nw_edges <- nw_stats$edges

# 4. Define the function to compute each ARG's degree in the edge table (undirected; an ARG appearing in Var1 or Var2 both count)
calc_arg_degree <- function(edge_df, arg_list) {
  # Combine the two columns and count the occurrences of each ARG
  all_vars <- c(edge_df$Var1, edge_df$Var2)
  degree_vec <- table(all_vars)
  # Extract the degrees of the target ARGs, fill 0 when missing
  total_deg <- degree_vec[arg_list]
  total_deg[is.na(total_deg)] <- 0
  names(total_deg) <- arg_list
  
  # Count positive/negative edges (from Var1 and Var2 perspectives, but undirected edges only need the sign column)
  pos_neg <- data.frame(
    total = as.integer(total_deg),
    positive = 0L,
    negative = 0L,
    row.names = arg_list
  )
  for (i in seq_along(arg_list)) {
    gene <- arg_list[i]
    # Filter all edges containing this gene
    sub <- edge_df[edge_df$Var1 == gene | edge_df$Var2 == gene, ]
    pos_neg[i, "positive"] <- sum(sub$rho > 0)
    pos_neg[i, "negative"] <- sum(sub$rho < 0)
  }
  return(pos_neg)
}

pm_degree <- calc_arg_degree(pm_edges, common_args)
nw_degree <- calc_arg_degree(nw_edges, common_args)

# 5. Merge into a comparison table
comparison <- data.frame(
  ARG = common_args,
  PM_total   = pm_degree$total,
  PM_positive = pm_degree$positive,
  PM_negative = pm_degree$negative,
  NW_total   = nw_degree$total,
  NW_positive = nw_degree$positive,
  NW_negative = nw_degree$negative
)

# Add the difference columns
comparison$delta_total <- comparison$NW_total - comparison$PM_total
comparison$delta_pos   <- comparison$NW_positive - comparison$PM_positive
comparison$delta_neg   <- comparison$NW_negative - comparison$PM_negative

# Check the first few rows
head(comparison)

# 6. Summary statistics
cat("\n========== 共有 ARG 度统计摘要 ==========\n")
cat("PM 平均度:", round(mean(comparison$PM_total), 2), "\n")
cat("NW 平均度:", round(mean(comparison$NW_total), 2), "\n")
cat("PM 平均正边数:", round(mean(comparison$PM_positive), 2), "\n")
cat("NW 平均正边数:", round(mean(comparison$NW_positive), 2), "\n")
cat("PM 平均负边数:", round(mean(comparison$PM_negative), 2), "\n")
cat("NW 平均负边数:", round(mean(comparison$NW_negative), 2), "\n")

# 7. Save the comparison table to a file (optional)
write.csv(comparison, "common_ARG_degree_PM_vs_NW.csv", row.names = FALSE)

# 8. Scatter plot comparing PM vs NW total degree
library(ggplot2)
ggplot(comparison, aes(x = PM_total, y = NW_total)) +
  geom_point(alpha = 0.6, color = "#4575B4") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  coord_fixed() +
  labs(x = "Degree in PM", y = "Degree in NW",
       title = "Shared ARG connectivity: PM vs NW") +
  theme_bw()
#####Generate edge and node files
# Extract the OTU phyla from the species abundance table (assume species_B has taxonomy columns)
otu_phylum <- data.frame(
  OTU = rownames(species_B),
  Phylum = species_B$Phylum,
  stringsAsFactors = FALSE
)

# Determine the top-5 phyla (sorted by OTU count)
top5_phyla <- names(sort(table(otu_phylum$Phylum), decreasing = TRUE))[1:5]
cat("前 5 门：", top5_phyla, "\n")
#######################################Co-occurrence plot
cor_PM <- rcorr(as.matrix(data_PM), type = "spearman")
cor_NW <- rcorr(as.matrix(data_NW), type = "spearman")

# ========== 0. Prepare the environment ==========
library(Hmisc)
library(dplyr)
library(tidyr)

# If the OTU phylum information is not yet loaded, run first (assume the last few columns of species_B are taxonomy)
otu_phylum <- data.frame(
  OTU = rownames(species_B),
  Phylum = species_B$Phylum,
  stringsAsFactors = FALSE
)

# Top-5 phyla (by OTU count)
top5_phyla <- names(sort(table(otu_phylum$Phylum), decreasing = TRUE))[1:5]
cat("Top 5 Phyla:", top5_phyla, "\n")

# ========== 1. Define the network-extraction function ==========
extract_network <- function(cor_obj, arg_names, 
                            p_thresh = 0.01, rho_thresh = 0.7) {
  # Extract the matrix
  r_mat <- cor_obj$r
  p_raw <- cor_obj$P
  
  # BH correction
  p_vec <- p_raw[lower.tri(p_raw)]
  p_adj_vec <- p.adjust(p_vec, method = "BH")
  p_adj <- p_raw
  p_adj[lower.tri(p_adj)] <- p_adj_vec
  p_adj <- as.matrix(Matrix::forceSymmetric(p_adj, uplo = "L"))
  
  # Build the edge table
  edges <- as.data.frame(as.table(r_mat)) %>%
    rename(source = Var1, target = Var2, rho = Freq)
  
  p_df <- as.data.frame(as.table(p_adj)) %>%
    rename(source = Var1, target = Var2, p_adj = Freq)
  
  edges <- edges %>%
    left_join(p_df, by = c("source", "target")) %>%
    filter(
      source != target,                             # Remove self-correlation
      source %in% arg_names | target %in% arg_names, # At least one end is an ARG
      p_adj < p_thresh,
      abs(rho) > rho_thresh
    ) %>%
    distinct(source, target, .keep_all = TRUE) %>%
    mutate(
      weight = abs(rho),
      correlation = ifelse(rho > 0, "Positive", "Negative"),
      cor = ifelse(rho > 0, 1, -1)
    ) %>%
    select(source, target, weight, correlation, cor, rho, p_adj)  # Keep the raw values for later use
  
  # Build the node table
  all_nodes <- unique(c(edges$source, edges$target))
  nodes <- data.frame(id = all_nodes) %>%
    left_join(otu_phylum, by = c("id" = "OTU")) %>%
    mutate(
      Phylum = ifelse(id %in% arg_names, "ARGs", Phylum),
      # Classify bacteria outside the top-5 phyla as Other Bacteria
      Phylum = ifelse(Phylum %in% top5_phyla | Phylum == "ARGs", 
                      Phylum, "Other Bacteria"),
      ARGs = ifelse(id %in% arg_names, "Yes", "No")
    )
  
  list(edges = edges, nodes = nodes)
}

# ========== 2. PM group ==========
arg_pm <- rownames(ARGs_PM_filt)   # ARG subtype names
pm_net <- extract_network(cor_PM, arg_pm)

# Save as CSV
write.csv(pm_net$edges, "PM_ARG_edges.csv", row.names = FALSE)
write.csv(pm_net$nodes, "PM_ARG_nodes.csv", row.names = FALSE)

# ========== 3. NW group ==========
arg_nw <- rownames(ARGs_NW_filt)
nw_net <- extract_network(cor_NW, arg_nw)

write.csv(nw_net$edges, "NW_ARG_edges.csv", row.names = FALSE)
write.csv(nw_net$nodes, "NW_ARG_nodes.csv", row.names = FALSE)

# Check the output
cat("PM edges:", nrow(pm_net$edges), "\n")
cat("PM nodes:", nrow(pm_net$nodes), "\n")
head(pm_net$edges)

cat("\nNW edges:", nrow(nw_net$edges), "\n")
cat("NW nodes:", nrow(nw_net$nodes), "\n")
head(nw_net$edges)