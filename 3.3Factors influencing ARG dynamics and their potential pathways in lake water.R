library(tibble)
library(dplyr)
library(readxl)   
library(vegan)
library(tidyr)
library(plspm)
#####Early-period data preparation#################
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
species_B <- species_B %>%
  select(-any_of(c("PM10-1","PM10-2","PM10-3","PM5-4","PM5-5","PM5-6")))
otu_no_tax <- species_B[, 1:(ncol(species_B)-8)]
otus <- otu_no_tax
# ============================================================
# PLS-PM preparation: extract PM samples and build the indicator matrix (with PCoA1/2)
# ============================================================


# ---------- 1. Assume the data are already loaded ----------
# ARGs, MGEs, VFs: columns Type, Subtype, samples...
# otus: rows are OTUs, columns are samples
# ARGs <- read.delim("ARGs.txt", ...)
# MGEs <- read.delim("MGEs.txt", ...)
# VFs  <- read.delim("VFs.txt", ...)
# otus <- read.delim("OTU.txt", row.names = 1, ...)

# ---------- 2. Extract NW samples from each dataset and take their intersection ----------
get_nw_samples <- function(df, has_type_subtype = TRUE) {
  cols <- if (has_type_subtype) colnames(df)[-c(1,2)] else colnames(df)
  cols[grepl("NW", cols, ignore.case = TRUE)]   # Change the keyword to NW
}

nw_args <- get_nw_samples(ARGs, TRUE)
nw_mges <- get_nw_samples(MGEs, TRUE)
nw_vfs  <- get_nw_samples(VFs, TRUE)
nw_otus <- get_nw_samples(otus, FALSE)

common_nw <- Reduce(intersect, list(nw_args, nw_mges, nw_vfs, nw_otus))
if (length(common_nw) == 0) stop("没有公共的 NW 样本！")
cat("共用的 NW 样本数:", length(common_nw), "\n")

# ---------- 3. Processing function (with zero-feature filtering)----------
process_genefunc <- function(df, samples) {
  mat <- df %>%
    unite("Feature", Type, Subtype, sep = "|") %>%
    select(Feature, all_of(samples)) %>%
    column_to_rownames("Feature") %>%
    t() %>%
    as.data.frame()
  
  mat <- mat[, colSums(mat, na.rm = TRUE) > 0, drop = FALSE]
  total <- rowSums(mat, na.rm = TRUE)
  dist_mat <- vegdist(mat, method = "bray")
  pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
  pcoa1 <- pcoa$points[, 1]
  pcoa2 <- pcoa$points[, 2]
  
  data.frame(Sample = rownames(mat), Total = total, PCoA1 = pcoa1, PCoA2 = pcoa2)
}

process_otus <- function(otu_df, samples) {
  mat <- otu_df[, samples, drop = FALSE] %>% t()
  mat <- mat[, colSums(mat, na.rm = TRUE) > 0, drop = FALSE]
  
  shannon <- diversity(mat, index = "shannon")
  dist_mat <- vegdist(mat, method = "bray")
  pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
  pcoa1 <- pcoa$points[, 1]
  pcoa2 <- pcoa$points[, 2]
  
  data.frame(Sample = rownames(mat), Shannon = shannon, PCoA1 = pcoa1, PCoA2 = pcoa2)
}

# ---------- 3.5 Check the variance explained by the first two PCoA axes ----------
cat("\n===== PCoA 前两轴解释方差比例 =====\n")

check_pcoa <- function(mat, label) {
  dist_mat <- vegdist(mat, method = "bray")
  pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
  eig <- pcoa$eig
  eig[eig < 0] <- 0
  var1 <- eig[1] / sum(eig) * 100
  var2 <- eig[2] / sum(eig) * 100
  cat(sprintf("%s: PC1 = %.1f%%, PC2 = %.1f%%, 累计 = %.1f%%\n",
              label, var1, var2, var1 + var2))
}

prep_genefunc_mat <- function(df, samples) {
  mat <- df %>%
    unite("Feature", Type, Subtype, sep = "|") %>%
    select(Feature, all_of(samples)) %>%
    column_to_rownames("Feature") %>%
    t() %>%
    as.data.frame()
  mat[, colSums(mat, na.rm = TRUE) > 0, drop = FALSE]
}

arg_mat <- prep_genefunc_mat(ARGs, common_nw)
mge_mat <- prep_genefunc_mat(MGEs, common_nw)
vf_mat  <- prep_genefunc_mat(VFs, common_nw)
otu_mat <- otus[, common_nw, drop = FALSE] %>% t()
otu_mat <- otu_mat[, colSums(otu_mat, na.rm = TRUE) > 0, drop = FALSE]

check_pcoa(arg_mat, "ARGs")
check_pcoa(mge_mat, "MGEs")
check_pcoa(vf_mat,  "VFs")
check_pcoa(otu_mat, "OTUs")
cat("=====================================\n")

# ---------- 4. Compute each indicator ----------
arg_df <- process_genefunc(ARGs, common_nw)
mge_df <- process_genefunc(MGEs, common_nw)
vf_df  <- process_genefunc(VFs, common_nw)
otu_df <- process_otus(otus, common_nw)

# ---------- 5. Merge into a sample × indicator matrix ----------
indicators <- arg_df %>%
  rename(ARG_Total  = Total, ARG_PCoA1 = PCoA1, ARG_PCoA2 = PCoA2) %>%
  inner_join(
    mge_df %>% rename(MGE_Total  = Total, MGE_PCoA1 = PCoA1, MGE_PCoA2 = PCoA2),
    by = "Sample"
  ) %>%
  inner_join(
    vf_df %>% rename(VF_Total   = Total, VF_PCoA1  = PCoA1, VF_PCoA2  = PCoA2),
    by = "Sample"
  ) %>%
  inner_join(
    otu_df %>% rename(OTU_Shannon = Shannon, OTU_PCoA1 = PCoA1, OTU_PCoA2 = PCoA2),
    by = "Sample"
  )

head(indicators)
# write.csv(indicators, "PLS_NW_indicators.csv", row.names = FALSE)
########################################################Environmental factors
# 1. Read the environmental-factor data (assuming the sample-name column is "Sample" or similar)
env_data <- read_excel("../GLMM.xlsx", sheet = "后期")

# 2. Check env_data column names and the sample-name column (important)
colnames(env_data)          # Check all columns to confirm T, TDS, A, D, E, H and the sample-identifier column are present
head(env_data)              # Check the first few rows to find the column that corresponds to sample names

# Assume the sample-name column is "Sample"; adjust as needed
sample_col <- "ID"      # If the column name differs, replace it

# 3. Select the needed columns from env_data (sample name + 6 environmental factors)
env_sub <- env_data %>%
  select(all_of(sample_col), T, TDS, A, D, E, H)

# 4. Merge into indicators by sample name (left join, keep all indicator samples)
indicators <- indicators %>%
  left_join(env_sub, by = c("Sample" = sample_col))

# 5. Check the merge result
head(indicators)
tail(indicators)

########################################################F_INT 
WVSF_F <- read.csv(
  file = "../后期FVSW_suorce.csv",
  row.names = 1,       # Key: use the first column as row names
  check.names = FALSE,  # Prevent special symbols in column names from being auto-modified
  encoding = "UTF-8"    # Fix the Chinese-character encoding (garbled text) issue
)
# Your data --------------------------
WVSF_F  

F_mean <- data.frame(mean = rowMeans(WVSF_F , na.rm = TRUE))
F_mean <- data.frame(Sample = rownames(WVSF_F), F_mean = rowMeans(WVSF_F, na.rm = TRUE))
indicators <- left_join(indicators, F_mean, by = "Sample")
################PLS-PM#################
# Use the Sample column as row names and drop it
df <- indicators %>%
  column_to_rownames("Sample")

# Ensure all columns are numeric
df[] <- lapply(df, function(x) as.numeric(as.character(x)))

# Standardize (mean 0, SD 1)
dat <- scale(df)
dat_blocks <- list(
  F_int   = "F_mean"        ,
  P_Env   = c("T","TDS")    ,
  N_Env   = c("A","D","E")  ,
  Bacteria= c("OTU_Shannon","OTU_PCoA1","OTU_PCoA2") ,
  ARGs    = c("ARG_Total","ARG_PCoA1","ARG_PCoA2") ,
  MGEs    = c("MGE_Total","MGE_PCoA1","MGE_PCoA2") ,
  VFs     = c("VF_Total","VF_PCoA1","VF_PCoA2")
)
dat_blocks

F_int      = c(0	,0	,0	,0	,0	,0, 0) 
P_Env      = c(0	,0	,0	,0	,0	,0, 0)
N_Env      = c(0	,0	,0	,0	,0	,0, 0)
Bacteria   = c(1	,1	,1	,0	,0	,0, 0)
MGEs       = c(1	,1	,1	,1	,0	,0, 0)
VFs        = c(1	,1	,1	,1	,1	,0, 0)
ARGs       = c(1	,1	,1	,1	,1	,1, 0) 


dat_path <- rbind(F_int   , 
                  P_Env   ,
                  N_Env   ,
                  Bacteria,
                  MGEs    ,
                  VFs     ,
                  ARGs    )
colnames(dat_path) <- rownames(dat_path)
dat_path
dat_modes <- rep("A",7)
dat_modes
dat_pls <- plspm(dat,dat_path,dat_blocks,modes=dat_modes)

dat_pls
summary(dat_pls)
######################################################################
# ---------- 2. Extract PM samples from each dataset and take their intersection ----------
get_pm_samples <- function(df, has_type_subtype = TRUE) {
  cols <- if (has_type_subtype) colnames(df)[-c(1,2)] else colnames(df)
  cols[grepl("PM", cols, ignore.case = TRUE)]
}

pm_args <- get_pm_samples(ARGs, TRUE)
pm_mges <- get_pm_samples(MGEs, TRUE)
pm_vfs  <- get_pm_samples(VFs, TRUE)
pm_otus <- get_pm_samples(otus, FALSE)

common_pm <- Reduce(intersect, list(pm_args, pm_mges, pm_vfs, pm_otus))
if (length(common_pm) == 0) stop("没有公共的 PM 样本！")
cat("共用的 PM 样本数:", length(common_pm), "\n")

# ---------- 3. Processing function (with zero-feature filtering)----------
# Genes / functional genes: compute total abundance + PCoA1 + PCoA2
process_genefunc <- function(df, samples) {
  mat <- df %>%
    unite("Feature", Type, Subtype, sep = "|") %>%
    select(Feature, all_of(samples)) %>%
    column_to_rownames("Feature") %>%
    t() %>%
    as.data.frame()
  
  # Remove features with zero abundance across all samples
  mat <- mat[, colSums(mat, na.rm = TRUE) > 0, drop = FALSE]
  
  total <- rowSums(mat, na.rm = TRUE)
  dist_mat <- vegdist(mat, method = "bray")
  pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
  pcoa1 <- pcoa$points[, 1]
  pcoa2 <- pcoa$points[, 2]
  
  data.frame(Sample = rownames(mat), Total = total, PCoA1 = pcoa1, PCoA2 = pcoa2)
}

# Bacterial OTUs: compute Shannon + PCoA1 + PCoA2
process_otus <- function(otu_df, samples) {
  mat <- otu_df[, samples, drop = FALSE] %>% t()   # samples × OTUs
  
  # Remove OTUs with zero abundance across all samples
  mat <- mat[, colSums(mat, na.rm = TRUE) > 0, drop = FALSE]
  
  shannon <- diversity(mat, index = "shannon")
  dist_mat <- vegdist(mat, method = "bray")
  pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
  pcoa1 <- pcoa$points[, 1]
  pcoa2 <- pcoa$points[, 2]
  
  data.frame(Sample = rownames(mat), Shannon = shannon, PCoA1 = pcoa1, PCoA2 = pcoa2)
}

# ---------- 3.5 Check the variance explained by the first two PCoA axes ----------
cat("\n===== PCoA 前两轴解释方差比例 =====\n")

check_pcoa <- function(mat, label) {
  dist_mat <- vegdist(mat, method = "bray")
  pcoa <- cmdscale(dist_mat, k = 2, eig = TRUE)
  eig <- pcoa$eig
  # Set negative eigenvalues to 0
  eig[eig < 0] <- 0
  var1 <- eig[1] / sum(eig) * 100
  var2 <- eig[2] / sum(eig) * 100
  cat(sprintf("%s: PC1 = %.1f%%, PC2 = %.1f%%, 累计 = %.1f%%\n",
              label, var1, var2, var1 + var2))
}

# Prepare matrices for ARGs, MGEs, VFs (same as the first half of process_genefunc)
prep_genefunc_mat <- function(df, samples) {
  mat <- df %>%
    unite("Feature", Type, Subtype, sep = "|") %>%
    select(Feature, all_of(samples)) %>%
    column_to_rownames("Feature") %>%
    t() %>%
    as.data.frame()
  mat[, colSums(mat, na.rm = TRUE) > 0, drop = FALSE]
}

arg_mat <- prep_genefunc_mat(ARGs, common_pm)
mge_mat <- prep_genefunc_mat(MGEs, common_pm)
vf_mat  <- prep_genefunc_mat(VFs, common_pm)
otu_mat <- otus[, common_pm, drop = FALSE] %>% t()
otu_mat <- otu_mat[, colSums(otu_mat, na.rm = TRUE) > 0, drop = FALSE]

check_pcoa(arg_mat, "ARGs")
check_pcoa(mge_mat, "MGEs")
check_pcoa(vf_mat,  "VFs")
check_pcoa(otu_mat, "OTUs")

cat("=====================================\n")


# ---------- 4. Compute each indicator ----------
arg_df <- process_genefunc(ARGs, common_pm)
mge_df <- process_genefunc(MGEs, common_pm)
vf_df  <- process_genefunc(VFs, common_pm)
otu_df <- process_otus(otus, common_pm)

# ---------- 5. Merge into a sample × indicator matrix ----------
indicators <- arg_df %>%
  rename(ARG_Total  = Total, ARG_PCoA1 = PCoA1, ARG_PCoA2 = PCoA2) %>%
  inner_join(
    mge_df %>% rename(MGE_Total  = Total, MGE_PCoA1 = PCoA1, MGE_PCoA2 = PCoA2),
    by = "Sample"
  ) %>%
  inner_join(
    vf_df %>% rename(VF_Total   = Total, VF_PCoA1  = PCoA1, VF_PCoA2  = PCoA2),
    by = "Sample"
  ) %>%
  inner_join(
    otu_df %>% rename(OTU_Shannon = Shannon, OTU_PCoA1 = PCoA1, OTU_PCoA2 = PCoA2),
    by = "Sample"
  )

# Check the results
head(indicators)
########################################################Environmental factors
# 1. Read the environmental-factor data (assuming the sample-name column is "Sample" or similar)
env_data <- read_excel("../GLMM.xlsx", sheet = "前期")

# 2. Check env_data column names and the sample-name column (important)
colnames(env_data)          # Check all columns to confirm T, TDS, A, D, E, H and the sample-identifier column are present
head(env_data)              # Check the first few rows to find the column that corresponds to sample names

# Assume the sample-name column is "Sample"; adjust as needed
sample_col <- "ID"      # If the column name differs, replace it

# 3. Select the needed columns from env_data (sample name + 6 environmental factors)
env_sub <- env_data %>%
  select(all_of(sample_col), T, TDS, A, D, E, H)

# 4. Merge into indicators by sample name (left join, keep all indicator samples)
indicators <- indicators %>%
  left_join(env_sub, by = c("Sample" = sample_col))

# 5. Check the merge result
head(indicators)
tail(indicators)

########################################################F_INT 
WVSF_F <- read.csv(
  file = "../前期WVSFB_suorce - 副本.csv",
  row.names = 1,       # Key: use the first column as row names
  check.names = FALSE,  # Prevent special symbols in column names from being auto-modified
  encoding = "UTF-8"    # Fix the Chinese-character encoding (garbled text) issue
)
# Your data --------------------------
WVSF_F  

F_mean <- data.frame(mean = rowMeans(WVSF_F , na.rm = TRUE))
F_mean <- data.frame(Sample = rownames(WVSF_F), F_mean = rowMeans(WVSF_F, na.rm = TRUE))
indicators <- left_join(indicators, F_mean, by = "Sample")
################PLS-PM#################
# Use the Sample column as row names and drop it
df <- indicators %>%
  column_to_rownames("Sample")
df[is.na(df)] <- 0
# Ensure all columns are numeric
df[] <- lapply(df, function(x) as.numeric(as.character(x)))

# Standardize (mean 0, SD 1)
dat <- scale(df)
dat_blocks <- list(
  F_int   = "F_mean"        ,
  P_Env   = c("T","TDS")    ,
  N_Env   = c("A","D","E")  ,
  Bacteria= c("OTU_Shannon","OTU_PCoA1","OTU_PCoA2") ,
  ARGs    = c("ARG_Total","ARG_PCoA1","ARG_PCoA2") ,
  MGEs    = c("MGE_Total","MGE_PCoA1","MGE_PCoA2") ,
  VFs     = c("VF_Total","VF_PCoA1","VF_PCoA2")
)
dat_blocks

F_int      = c(0	,0	,0	,0	,0	,0, 0) 
P_Env      = c(0	,0	,0	,0	,0	,0, 0)
N_Env      = c(0	,0	,0	,0	,0	,0, 0)
Bacteria   = c(1	,1	,1	,0	,0	,0, 0)
MGEs       = c(1	,1	,1	,1	,0	,0, 0)
VFs        = c(1	,1	,1	,1	,1	,0, 0)
ARGs       = c(1	,1	,1	,1	,1	,1, 0) 


dat_path <- rbind(F_int   , 
                  P_Env   ,
                  N_Env   ,
                  Bacteria,
                  MGEs    ,
                  VFs     ,
                  ARGs    )
colnames(dat_path) <- rownames(dat_path)
dat_path
dat_modes <- rep("A",7)
dat_modes
dat_pls <- plspm(dat,dat_path,dat_blocks,modes=dat_modes)

dat_pls
summary(dat_pls)





# Load packages
library(ggplot2)
library(dplyr)
library(tidyr)

# =============================================
# 1. Input new data (path pointing to ARGs)
# =============================================
df_eff <- data.frame(
  path = c("F_int → ARGs", "P_Env → ARGs", "N_Env → ARGs",
           "Bacteria → ARGs", "MGEs → ARGs", "VFs → ARGs"),
  direct = c(0.0308, -0.0511, -0.0513, -0.1445, 1.043, 0.0772),
  p_val  = c("0.132", "0.034", "0.065", "0.018", "3.72E-18", "0.146"),
  indirect = c(0.2424, 0.4715, -0.6026, 0.8085, 0.0236, 0),
  total = c(0.2732, 0.4204, -0.654, 0.664, 1.0666, 0.0772)
)

# Keep the path order
df_eff <- df_eff %>%
  mutate(path = factor(path, levels = path))

# =============================================
# 2. Convert to long format (direct, indirect, total effects)
# =============================================
eff_long <- df_eff %>%
  select(path, direct, indirect, total) %>%
  pivot_longer(cols = c(direct, indirect, total),
               names_to = "type", values_to = "effect") %>%
  mutate(type = factor(type, levels = c("direct", "indirect", "total"),
                       labels = c("直接效应", "间接效应", "总效应")))

# =============================================
# 3. Prepare significance annotation (direct effects only)
# =============================================
get_signif <- function(p) {
  p_num <- as.numeric(p)
  if (is.na(p_num)) return("")
  if (p_num < 0.001) "***"
  else if (p_num < 0.01) "**"
  else if (p_num < 0.05) "*"
  else ""
}

signif_df <- df_eff %>%
  mutate(signif = sapply(p_val, get_signif),
         type = "直接效应",
         ypos = ifelse(direct > 0, direct + 0.08, direct - 0.08))  # Annotation offset

# =============================================
# 4. Draw a vertical bar plot (no grid, no border, bars without outline)
# =============================================
p <- ggplot(eff_long, aes(x = path, y = effect, fill = type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6,
           color = NA) +   # No bar outline
  geom_text(data = signif_df, aes(x = path, y = ypos, label = signif),
            position = position_dodge(width = 0.7),
            size = 5, fontface = "bold", color = "black") +
  scale_fill_manual(values = c("直接效应" = "#FB8072",
                               "间接效应" = "#8DD3C7",
                               "总效应" = "#FDB462")) +
  geom_hline(yintercept = 0, linetype = "solid", linewidth = 0.5) +
  labs(x = NULL, y = "Effect size",
       title = "指向 ARGs 的直接、间接和总效应") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),        # No grid
   # panel.border = element_blank(),      # No plot-area border
    legend.position = "top",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

print(p)







