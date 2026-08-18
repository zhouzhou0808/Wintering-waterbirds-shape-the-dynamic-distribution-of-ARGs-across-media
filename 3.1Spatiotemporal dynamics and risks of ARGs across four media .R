library(readxl)
# ========== 1. Read and organize the SARG subtype profile ==========
ARGs <- read.delim("./SARG/SARG.subtype.profile.xls", sep = "\t", check.names = FALSE)
#Late-winter sediment
ARGs_ND <- ARGs %>%
  select(Type, Subtype, contains("ND"))
#Late-winter lake water
ARGs_NW <- ARGs %>%
  select(Type, Subtype, contains("NW"))
##Late-winter feathers
ARGs_NHF <- ARGs %>%
  select(Type, Subtype, contains("NHF"))
ARGs_NHA <- ARGs %>%
  select(Type, Subtype, contains("NHA"))
##Late-winter feces
ARGs_NFF <- ARGs %>%
  select(Type, Subtype, contains("NFF"))
ARGs_NFA <- ARGs %>%
  select(Type, Subtype, contains("NFA"))



#######################################Calculate the abundance and number of ARGs##############################################
pm_cols <- str_subset(colnames(ARGs), "NW")
pf_cols <- str_subset(colnames(ARGs), "ND")
fpfd_cols <- str_subset(colnames(ARGs), "NFA|NFF")
hfhd_cols <- str_subset(colnames(ARGs), "NHA|NHF")

calc_stat <- function(cols){
  # Change this to your actual column name Subtype
  dt <- ARGs %>% select(Type, Subtype, all_of(cols))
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
sample_cols <- grep("PM|NW", names(ARGs), value = TRUE, ignore.case = TRUE)
sample_cols <- grep("PF|ND", names(ARGs), value = TRUE, ignore.case = TRUE)



arg_long <- ARGs %>%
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
sample_cols <- grep("HFB|HFD|NHA|NHF", names(ARGs), value = TRUE, ignore.case = TRUE)

arg_long <- ARGs %>%
  select(Type, Subtype, all_of(sample_cols)) %>%
  pivot_longer(cols = -c(Type, Subtype), 
               names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Group = case_when(
      str_detect(Sample, regex("HFB|HFD", ignore_case = TRUE)) ~ "FAECES",
      str_detect(Sample, regex("NHA|NHF", ignore_case = TRUE)) ~ "FEATHER",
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
  group1 = "FAECES", group2 = "FEATHER",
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
  scale_color_manual(values = c("FAECES" = "#FB8072", "FEATHER" = "#8DD3C7")) +
  labs(x = "Group", y = "Value") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

print(p)
ggsave("FAECES_vs_FEATHER_Boxplot.pdf", width = 8, height = 5)
#######################################Geographic variation of ARG abundance in water and sediment#########################################
pm_groups <- list(
  PM1  = c("NW1-1", "NW1-2", "NW1-3"),
  PM2  = c("NW2-1", "NW2-2", "NW2-3"),
  PM3  = c("NW3-1", "NW3-2", "NW3-3"),
  PM4  = c("NW4-1", "NW4-2", "NW4-3"),
  PM5  = c("NW5-1", "NW5-2", "NW5-3"),
  PM6  = c("NW6-1", "NW6-2", "NW6-3"),
  PM7  = c("NW7-1", "NW7-2", "NW7-3"),
  PM8  = c("NW8-1", "NW8-2", "NW8-3"),
  PM9  = c("NW9-1", "NW9-2", "NW9-3"),
  PM10 = c("NW10-1", "NW10-2", "NW10-3"),
  PM11 = c("NW11-1", "NW11-2", "NW11-3"),
  PM12 = c("NW12-1", "NW12-2", "NW12-3"),
  PM13 = c("NW13-1", "NW13-2", "NW13-3")
)
library(tidyverse)

# ---------- Manually defined groups (as requested)----------
pm_groups <- list(
  PM1  = c("PM1-1", "PM1-2", "PM1-3"),
  PM2  = c("PM2-1", "PM2-2", "PM2-3"),
  PM3  = c("PM3-1", "PM3-2", "PM3-3"),
  PM4  = c("PM4-1", "PM4-2", "PM4-3"),
  PM5  = c("PM5-1", "PM5-2", "PM5-3"),
  PM6  = c("PM6-1", "PM6-2", "PM6-3"),
  PM7  = c("PM7-1", "PM7-2", "PM7-3"),
  PM8  = c("PM8-1", "PM8-2", "PM8-3"),
  PM9  = c("PM9-1", "PM9-2", "PM9-3"),
  PM10 = c("PM10-4", "PM10-5", "PM10-6"),
  PM11 = c("PM10-7", "PM10-8", "PM10-9"),
  PM12 = c("PM11-1", "PM11-2", "PM11-3"),
  PM13 = c("PM12-1", "PM12-2", "PM12-3")
)

# ---------- Calculate the mean total abundance for each PM ----------
# For each group, extract its corresponding columns, compute the total abundance of each sample, then take the mean
pm_avg <- map_dfr(pm_groups, function(cols) {
  # Select these columns and compute the total abundance of each column (sum of all ARG abundances)
  totals <- ARGs %>%
    select(all_of(cols)) %>%
    summarise(across(everything(), ~ sum(.x, na.rm = TRUE))) %>%
    unlist()
  # Return the mean total abundance of the group
  data.frame(mean_abund = mean(totals))
}, .id = "PM") %>%
  mutate(PM_num = 1:13)   # Add a numeric index for plotting
# ---------- 1. Fit a polynomial regression (quadratic)----------
fit_poly <- lm(mean_abund ~ poly(PM_num,3, raw = TRUE), data = pm_avg)
# Extract the overall model significance p-value
fstat <- summary(fit_poly)$fstatistic
pval <- pf(fstat[1], fstat[2], fstat[3], lower.tail = FALSE)
r2 <- summary(fit_poly)$r.squared

# Construct the annotation text
label_text <- paste0("R² = ", round(r2, 3), "\nP = ", signif(pval, 3))

# ---------- 2. Plot ----------
p <- ggplot(pm_avg, aes(x = PM_num, y = mean_abund)) +
  # Use geom_smooth to draw the polynomial regression curve + confidence band
  geom_smooth(method = "lm", formula = y ~ poly(x, 2, raw = TRUE),
              se = TRUE, color = "#FB8072", fill = "#FFD3CB", linewidth = 0.8) +
  geom_point(size = 3, color = "#FB8072") +
 
  annotate("text", x = 2, y = max(pm_avg$mean_abund) * 0.95,
           label = label_text, hjust = 0, size = 4, fontface = "italic") +
  scale_x_continuous(breaks = 1:13, labels = paste0("PM", 1:13)) +
  labs(x = NULL, y = "Mean total ARG abundance") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)
# ---------- Point-line plot ----------
p <- ggplot(pm_avg, aes(x = PM_num, y = mean_abund)) +
  geom_point(size = 3, color = "#FB8072") +
  geom_line(color = "#FB8072", linewidth = 1) +
  scale_x_continuous(breaks = 1:13, labels = paste0("PM", 1:13)) +
  labs(x = NULL, y = "Mean total ARG abundance") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)
####################
library(tidyverse)

# Two sets of group definitions
pm_groups_old <- list(
  PM1  = c("PM1-1", "PM1-2", "PM1-3"),
  PM2  = c("PM2-1", "PM2-2", "PM2-3"),
  PM3  = c("PM3-1", "PM3-2", "PM3-3"),
  PM4  = c("PM4-1", "PM4-2", "PM4-3"),
  PM5  = c("PM5-1", "PM5-2", "PM5-3"),
  PM6  = c("PM6-1", "PM6-2", "PM6-3"),
  PM7  = c("PM7-1", "PM7-2", "PM7-3"),
  PM8  = c("PM8-1", "PM8-2", "PM8-3"),
  PM9  = c("PM9-1", "PM9-2", "PM9-3"),
  PM10 = c("PM10-4", "PM10-5", "PM10-6"),
  PM11 = c("PM10-7", "PM10-8", "PM10-9"),
  PM12 = c("PM11-1", "PM11-2", "PM11-3"),
  PM13 = c("PM12-1", "PM12-2", "PM12-3")
)

pm_groups_nw <- list(
  PM1  = c("NW1-1", "NW1-2", "NW1-3"),
  PM2  = c("NW2-1", "NW2-2", "NW2-3"),
  PM3  = c("NW3-1", "NW3-2", "NW3-3"),
  PM4  = c("NW4-1", "NW4-2", "NW4-3"),
  PM5  = c("NW5-1", "NW5-2", "NW5-3"),
  PM6  = c("NW6-1", "NW6-2", "NW6-3"),
  PM7  = c("NW7-1", "NW7-2", "NW7-3"),
  PM8  = c("NW8-1", "NW8-2", "NW8-3"),
  PM9  = c("NW9-1", "NW9-2", "NW9-3"),
  PM10 = c("NW10-1", "NW10-2", "NW10-3"),
  PM11 = c("NW11-1", "NW11-2", "NW11-3"),
  PM12 = c("NW12-1", "NW12-2", "NW12-3"),
  PM13 = c("NW13-1", "NW13-2", "NW13-3")
)

# Generic statistics function
cal_mean <- function(groups, group_tag) {
  map_dfr(groups, function(cols) {
    totals <- ARGs %>%
      select(all_of(cols)) %>%
      summarise(across(everything(), ~ sum(.x, na.rm=T))) %>%
      unlist()
    tibble(mean_abund = mean(totals))
  }, .id = "PM") %>%
    mutate(PM_num = 1:13, Group = group_tag)
}

# Compute the two datasets separately
df_old <- cal_mean(pm_groups_old, "PM")
df_nw  <- cal_mean(pm_groups_nw, "NW")

# Combine the plotting datasets
plot_df <- bind_rows(df_old, df_nw)

# Two-line point-line plot
ggplot(plot_df, aes(x = PM_num, y = mean_abund, color = Group, shape = Group)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = 1:13, labels = paste0("PM", 1:13)) +
  scale_color_manual(values = c("PM" = "#FB8072", "NW" = "#377EB8")) +
  scale_shape_manual(values = c("PM" = 16, "NW" = 17)) +
  labs(x = NULL, y = "Mean total ARG abundance", color = "Group") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
#########
library(tidyverse)

# ---------- 1. Group list (unchanged)----------
pm_groups_old <- list(
  PM1  = c("PM1-1", "PM1-2", "PM1-3"),
  PM2  = c("PM2-1", "PM2-2", "PM2-3"),
  PM3  = c("PM3-1", "PM3-2", "PM3-3"),
  PM4  = c("PM4-1", "PM4-2", "PM4-3"),
  PM5  = c("PM5-1", "PM5-2", "PM5-3"),
  PM6  = c("PM6-1", "PM6-2", "PM6-3"),
  PM7  = c("PM7-1", "PM7-2", "PM7-3"),
  PM8  = c("PM8-1", "PM8-2", "PM8-3"),
  PM9  = c("PM9-1", "PM9-2", "PM9-3"),
  PM10 = c("PM10-4", "PM10-5", "PM10-6"),
  PM11 = c("PM10-7", "PM10-8", "PM10-9"),
  PM12 = c("PM11-1", "PM11-2", "PM11-3"),
  PM13 = c("PM12-1", "PM12-2", "PM12-3")
)

pm_groups_nw <- list(
  PM1  = c("NW1-1", "NW1-2", "NW1-3"),
  PM2  = c("NW2-1", "NW2-2", "NW2-3"),
  PM3  = c("NW3-1", "NW3-2", "NW3-3"),
  PM4  = c("NW4-1", "NW4-2", "NW4-3"),
  PM5  = c("NW5-1", "NW5-2", "NW5-3"),
  PM6  = c("NW6-1", "NW6-2", "NW6-3"),
  PM7  = c("NW7-1", "NW7-2", "NW7-3"),
  PM8  = c("NW8-1", "NW8-2", "NW8-3"),
  PM9  = c("NW9-1", "NW9-2", "NW9-3"),
  PM10 = c("NW10-1", "NW10-2", "NW10-3"),
  PM11 = c("NW11-1", "NW11-2", "NW11-3"),
  PM12 = c("NW12-1", "NW12-2", "NW12-3"),
  PM13 = c("NW13-1", "NW13-2", "NW13-3")
)


pm_groups_pf <- lapply(pm_groups_nw, function(x) gsub("NW", "PF", x))
# Replace NW with ND
pm_groups_nd <- lapply(pm_groups_nw, function(x) gsub("NW", "ND", x))


# ---------- 2. Compute mean abundance (unchanged)----------
cal_mean <- function(groups, group_tag) {
  map_dfr(groups, function(cols) {
    totals <- ARGs %>%
      select(all_of(cols)) %>%
      summarise(across(everything(), ~ sum(.x, na.rm = TRUE))) %>%
      unlist()
    tibble(mean_abund = mean(totals))
  }, .id = "PM") %>%
    mutate(PM_num = 1:13, Group = group_tag)
}

df_old <- cal_mean(pm_groups_pf, "PM")
df_nw  <- cal_mean(pm_groups_nd, "NW")
plot_df <- bind_rows(df_old, df_nw)

# ---------- 3. Cubic regression statistics (unchanged)----------
fit_pm3 <- lm(mean_abund ~ poly(PM_num, 2, raw = TRUE), data = df_old)
r2_pm3 <- summary(fit_pm3)$r.squared
f_pm <- summary(fit_pm3)$fstatistic
p_pm3 <- pf(f_pm[1], f_pm[2], f_pm[3], lower.tail = FALSE)

fit_nw3 <- lm(mean_abund ~ poly(PM_num, 2, raw = TRUE), data = df_nw)
r2_nw3 <- summary(fit_nw3)$r.squared
f_nw <- summary(fit_nw3)$fstatistic
p_nw3 <- pf(f_nw[1], f_nw[2], f_nw[3], lower.tail = FALSE)

label_pm <- paste0("PM: R² = ", round(r2_pm3, 3), ", P = ", signif(p_pm3, 3))
label_nw <- paste0("NW: R² = ", round(r2_nw3, 3), ", P = ", signif(p_nw3, 3))

y_max <- max(plot_df$mean_abund)
y_min <- min(plot_df$mean_abund)
y_range <- y_max - y_min
ann_y_pm <- y_max - 0.1 * y_range
ann_y_nw <- y_max - 0.25 * y_range

# ---------- 4. Plot (only the se parameter is modified)----------
ggplot(plot_df, aes(x = PM_num, y = mean_abund, color = Group, shape = Group)) +
  # Add the cubic regression curve and confidence interval; note the fill = Group mapping
  geom_smooth(method = "lm", formula = y ~ poly(x, 3, raw = TRUE),
              aes(fill = Group),                  # Fill the confidence interval by group
              level = 0.95, alpha = 0.3,          # alpha controls transparency; adjust as needed
              linewidth = 0.8) +
  geom_point(size = 3) +
  annotate("text", x = 2, y = ann_y_pm, label = label_pm,
           hjust = 0, size = 3.8, color = "#FB8072", fontface = "italic") +
  annotate("text", x = 2, y = ann_y_nw, label = label_nw,
           hjust = 0, size = 3.8, color = "#ADC299", fontface = "italic") +
  scale_x_continuous(breaks = 1:13, labels = paste0("PM", 1:13)) +
  # Line color
  scale_color_manual(values = c("PM" = "#FB8072", "NW" = "#ADC299")) +
  # Confidence interval fill color (use light colors)
  scale_fill_manual(values = c("PM" = "#FDE0DD",   # Light pink for the PM group
                               "NW" = "#E5F0D9"),  # Light green for the NW group
                    guide = "none") +              # Hide the fill legend to avoid duplication
  scale_shape_manual(values = c("PM" = 16, "NW" = 17)) +
  labs(x = NULL, y = "Mean total ARG abundance") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")
plot_sub <- filter(plot_df, PM_num >= 3)

ggplot(plot_df, aes(x = PM_num, y = mean_abund)) +
  # Cubic regression curve + confidence band (original)
  geom_smooth(aes(color = Group, fill = Group),
              method = "lm", formula = y ~ poly(x, 3, raw = TRUE),
              level = 0.95, alpha = 0.2, linewidth = 0.8) +
  # Data points
  geom_point(aes(color = Group, shape = Group), size = 3) +
  # 95% confidence ellipse (outline only, no fill, points PM3~PM13)
  stat_ellipse(data = plot_sub,
               aes(group = Group, color = Group),  # Distinguish outlines by color only
               fill = NA,                # No fill
               geom = "path",           # Draw a path (circle)
               level = 0.95,
               type = "t",
               linewidth = 0.8,
               linetype = "dashed") +   # Optional dashed line
  # Manually expand the y-axis range so the ellipse is fully shown
  coord_cartesian(ylim = c(min(plot_df$mean_abund) * 0.9,
                           max(plot_df$mean_abund) * 1.2)) +  # Adjust the multiplier based on actual values
  # Annotate statistics (precomputed label_pm, label_nw and positions)
  annotate("text", x = 2, y = ann_y_pm, label = label_pm,
           hjust = 0, size = 3.8, color = "#FB8072", fontface = "italic") +
  annotate("text", x = 2, y = ann_y_nw, label = label_nw,
           hjust = 0, size = 3.8, color = "#ADC299", fontface = "italic") +
  scale_x_continuous(breaks = 1:13, labels = paste0("PM", 1:13)) +
  scale_color_manual(values = c("PM" = "#FB8072", "NW" = "#ADC299")) +
  scale_fill_manual(values = c("PM" = "#FB8072", "NW" = "#ADC299"), guide = "none") +
  scale_shape_manual(values = c("PM" = 16, "NW" = 17)) +
  labs(x = NULL, y = "Mean total ARG abundance") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

###########################ARG type composition and abundance across media in early and late winter############################################
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)

# ---------- 1. Data preprocessing (as before)----------
target_keywords <- c("PM", "PF", "FPB", "FPD", "HFB", "HFD")
sample_cols <- names(ARGs)[-(1:2)]

ordered_samples <- map(target_keywords, ~ grep(.x, sample_cols, value = TRUE)) %>% unlist()
if (length(ordered_samples) == 0) stop("No sample columns matched!")

ARGs_sub <- ARGs %>% select(Type, Subtype, all_of(ordered_samples))

library(tidyr)
library(dplyr)

# Convert to long format
long_data <- ARGs_sub %>%
  pivot_longer(cols = -c(Type, Subtype), names_to = "Sample", values_to = "TPM") %>%
  mutate(TPM = as.numeric(TPM)) # Just ensure numeric type; no need to handle ND

# ---------- 2. Select the Types to display ----------
type_stats <- long_data %>%
  group_by(Type) %>%
  summarise(
    Total_abundance = sum(TPM),
    Subtype_n = n_distinct(Subtype),
    .groups = "drop"
  )

top5_abund <- type_stats %>% slice_max(Total_abundance, n = 5) %>% pull(Type)
top5_div   <- type_stats %>% slice_max(Subtype_n, n = 5) %>% pull(Type)

show_types <- union(top5_abund, top5_div)

long_data <- long_data %>%
  mutate(Type_plot = if_else(Type %in% show_types, Type, "Other"))

# ---------- 3. Type-level matrix ----------
type_mat <- long_data %>%
  group_by(Type_plot, Sample) %>%
  summarise(Abundance = sum(TPM), .groups = "drop") %>%
  pivot_wider(names_from = Sample, values_from = Abundance, values_fill = 0) %>%
  column_to_rownames("Type_plot")
type_mat <- type_mat[, ordered_samples]

# ---------- 4. Log transform + 0-1 normalization ----------
type_mat_log <- log10(type_mat + 1)
type_mat_norm <- (type_mat_log - min(type_mat_log)) / (max(type_mat_log) - min(type_mat_log))
type_mat_norm <- as.matrix(type_mat_norm)

# ---------- 5. Build the row order ----------
abund_ordered <- type_stats %>%
  filter(Type %in% top5_abund) %>%
  arrange(desc(Total_abundance)) %>%
  pull(Type)

div_ordered <- type_stats %>%
  filter(Type %in% top5_div, !Type %in% abund_ordered) %>%
  arrange(desc(Subtype_n)) %>%
  pull(Type)

ordered_rows <- c(abund_ordered, div_ordered, "Other")
# Ensure all ordered_rows are among the matrix row names ("Other" is certainly there)
ordered_rows <- intersect(ordered_rows, rownames(type_mat_norm))

# Reorder the matrix rows to our specified order
type_mat_norm <- type_mat_norm[ordered_rows, , drop = FALSE]

# ---------- 6. Recompute subtype counts directly from long_data in ordered_rows order ----------
# Note: the subtype count of "Other" is the deduplicated total of Subtypes across all original Types classified as Other
subtype_count_vec <- sapply(ordered_rows, function(tp) {
  if (tp == "Other") {
    # Other includes all Types outside show_types
    n_distinct(long_data$Subtype[long_data$Type_plot == "Other"])
  } else {
    n_distinct(long_data$Subtype[long_data$Type_plot == tp])
  }
})

# Debug check: print row names and the corresponding subtype counts
print("Row names in heatmap:")
print(ordered_rows)
print("Subtype counts (same order):")
print(subtype_count_vec)

# ---------- 7. Top annotation (group color bar)----------
group <- ordered_samples %>%
  str_extract(paste(target_keywords, collapse = "|")) %>%
  factor(levels = target_keywords)

group_colors <- c("PM"  = "#E0BBD0", "PF"  =  "#CBD7FD",
                  "FPB" = "#FDCABF", "FPD" = "#EFC99B",
                  "HFB" = "#CBDDDB", "HFD" = "#bed2c5")
#'Feces (white-fronted goose)' = "#FDCABF", 'Feces (bean goose)' = "#EFC99B", 'Feather (white-fronted goose)' ="#CBDDDB",'Feather (bean goose)' ="#bed2c5", 'Sediment' = "#CBD7FD",'Water' = "#E0BBD0"
top_anno <- HeatmapAnnotation(
  Group = group,
  col = list(Group = group_colors),
  show_legend = TRUE,
  annotation_name_side = "left",
  annotation_legend_param = list(
    title = "Sample group",
    nrow = 1,
    title_position = "topcenter"
  ),
  height = unit(0.35, "cm")
)

# ---------- 8. Right barplot annotation (using the vector computed above)----------
right_anno <- rowAnnotation(
  `Subtype count` = anno_barplot(subtype_count_vec,
                                 border = FALSE,
                                 gp = gpar(fill = "#AABCDB", col = NA),
                                 width = unit(2.5, "cm")),
  annotation_label = "Subtype count",
  annotation_name_side = "top"
)

# ---------- 9. Heatmap (column names hidden)----------
col_fun <- colorRamp2(
  breaks = c(0, 0.5, 1),
  colors = c("white","#FDCABF", "#FB8072")
)

ht <- Heatmap(
  type_mat_norm,
  name = "Log10 scaled\nabundance",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_order = ordered_rows,           # Explicitly specify the row order
  column_order = ordered_samples,
  top_annotation = top_anno,
  right_annotation = right_anno,
  row_names_side = "left",
  show_column_names = FALSE,
  border = "gray80",
  heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter"),
  cell_fun = NULL
)

# ---------- 10. Display and save ----------
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")

###############################################################
# ---------- 1. Data preprocessing (as before)----------
target_keywords <- c("NW", "ND", "NFA", "NFF", "NHA", "NHF")
sample_cols <- names(ARGs)[-(1:2)]

ordered_samples <- map(target_keywords, ~ grep(.x, sample_cols, value = TRUE)) %>% unlist()
if (length(ordered_samples) == 0) stop("No sample columns matched!")

ARGs_sub <- ARGs %>% select(Type, Subtype, all_of(ordered_samples))

library(tidyr)
library(dplyr)

# Convert to long format
long_data <- ARGs_sub %>%
  pivot_longer(cols = -c(Type, Subtype), names_to = "Sample", values_to = "TPM") %>%
  mutate(TPM = as.numeric(TPM)) # Just ensure numeric type; no need to handle ND

# ---------- 2. Select the Types to display ----------
type_stats <- long_data %>%
  group_by(Type) %>%
  summarise(
    Total_abundance = sum(TPM),
    Subtype_n = n_distinct(Subtype),
    .groups = "drop"
  )

top5_abund <- type_stats %>% slice_max(Total_abundance, n = 5) %>% pull(Type)
top5_div   <- type_stats %>% slice_max(Subtype_n, n = 5) %>% pull(Type)

show_types <- union(top5_abund, top5_div)

#show_types <- c("multidrug","polymyxin","bacitracin","beta_lactam","rifamycin","aminoglycoside",
#"MLS","tetracycline","chloramphenicol","rifamycin")


long_data <- long_data %>%
  mutate(Type_plot = if_else(Type %in% show_types, Type, "Other"))

# ---------- 3. Type-level matrix ----------
type_mat <- long_data %>%
  group_by(Type_plot, Sample) %>%
  summarise(Abundance = sum(TPM), .groups = "drop") %>%
  pivot_wider(names_from = Sample, values_from = Abundance, values_fill = 0) %>%
  column_to_rownames("Type_plot")
type_mat <- type_mat[, ordered_samples]

# ---------- 4. Log transform + 0-1 normalization ----------
type_mat_log <- log10(type_mat + 1)
type_mat_norm <- (type_mat_log - min(type_mat_log)) / (max(type_mat_log) - min(type_mat_log))
type_mat_norm <- as.matrix(type_mat_norm)

# ---------- 5. Build the row order ----------
abund_ordered <- type_stats %>%
  filter(Type %in% top5_abund) %>%
  arrange(desc(Total_abundance)) %>%
  pull(Type)

div_ordered <- type_stats %>%
  filter(Type %in% top5_div, !Type %in% abund_ordered) %>%
  arrange(desc(Subtype_n)) %>%
  pull(Type)

ordered_rows <- c(abund_ordered, div_ordered, "Other")
# Ensure all ordered_rows are among the matrix row names ("Other" is certainly there)
ordered_rows <- intersect(ordered_rows, rownames(type_mat_norm))

# Reorder the matrix rows to our specified order
type_mat_norm <- type_mat_norm[ordered_rows, , drop = FALSE]

# ---------- 6. Recompute subtype counts directly from long_data in ordered_rows order ----------
# Note: the subtype count of "Other" is the deduplicated total of Subtypes across all original Types classified as Other
subtype_count_vec <- sapply(ordered_rows, function(tp) {
  if (tp == "Other") {
    # Other includes all Types outside show_types
    n_distinct(long_data$Subtype[long_data$Type_plot == "Other"])
  } else {
    n_distinct(long_data$Subtype[long_data$Type_plot == tp])
  }
})

# Debug check: print row names and the corresponding subtype counts
print("Row names in heatmap:")
print(ordered_rows)
print("Subtype counts (same order):")
print(subtype_count_vec)

# ---------- 7. Top annotation (group color bar)----------
group <- ordered_samples %>%
  str_extract(paste(target_keywords, collapse = "|")) %>%
  factor(levels = target_keywords)

group_colors <- c("NW"  = "#E0BBD0", "ND"  =  "#CBD7FD",
                  "NFA" = "#FDCABF", "NFF" = "#EFC99B",
                  "NHA" = "#CBDDDB", "NHF" = "#bed2c5")
#"NW", "ND", "NFA", "NFF", "NHA", "NHF"
#'Feces (white-fronted goose)' = "#FDCABF", 'Feces (bean goose)' = "#EFC99B", 'Feather (white-fronted goose)' ="#CBDDDB",'Feather (bean goose)' ="#bed2c5", 'Sediment' = "#CBD7FD",'Water' = "#E0BBD0"
top_anno <- HeatmapAnnotation(
  Group = group,
  col = list(Group = group_colors),
  show_legend = TRUE,
  annotation_name_side = "left",
  annotation_legend_param = list(
    title = "Sample group",
    nrow = 1,
    title_position = "topcenter"
  ),
  height = unit(0.35, "cm")
)

# ---------- 8. Right barplot annotation (using the vector computed above)----------
right_anno <- rowAnnotation(
  `Subtype count` = anno_barplot(subtype_count_vec,
                                 border = FALSE,
                                 gp = gpar(fill = "#AABCDB", col = NA),
                                 width = unit(2.5, "cm")),
  annotation_label = "Subtype count",
  annotation_name_side = "top"
)

# ---------- 9. Heatmap (column names hidden)----------
col_fun <- colorRamp2(
  breaks = c(0, 0.5, 1),
  colors = c("white","#FDCABF", "#FB8072")
)

ht <- Heatmap(
  type_mat_norm,
  name = "Log10 scaled\nabundance",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_order = ordered_rows,           # Explicitly specify the row order
  column_order = ordered_samples,
  top_annotation = top_anno,
  right_annotation = right_anno,
  row_names_side = "left",
  show_column_names = FALSE,
  border = "gray80",
  heatmap_legend_param = list(direction = "horizontal", title_position = "topcenter"),
  cell_fun = NULL
)

# ---------- 10. Display and save ----------
draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")

###################################Venn diagram of ARG subtypes##########################################################
# Load packages
library(tidyverse)
library(ggvenn)          # Replacement for ggVennDiagram; supports custom set fill

# Define the four groups and their sample-column keywords
groups <- list(
  "PM"      = "PM",
  "PF"      = "PF",
  "FPB+FPD" = c("FPB", "FPD"),
  "HFB+HFD" = c("HFB", "HFD")
)

# Extract the subtypes present in each group (TPM > 0)
venn_list <- map(groups, function(keys) {
  ARGs %>%
    select(Type, Subtype, matches(keys)) %>%
    pivot_longer(-c(Type, Subtype), values_to = "TPM") %>%
    filter(TPM > 0) %>%
    pull(Subtype) %>%
    unique()
})

# Specify fill colors for the four groups
custom_colors <- c("PM"       = "#E0BBD0",
                   "PF"       = "#CBD7FD",
                   "FPB+FPD"  = "#EFC99B",
                   "HFB+HFD"  = "#BED2C5")

# Draw the Venn diagram (ggvenn uses the custom colors directly)
ggvenn(
  data = venn_list,
  fill_color = custom_colors,
  stroke_size = 0,
  stroke_color = NA,      # Remove the border color
  set_name_size = 4
)
########LWP
groups <- list(
  "NW"   = "NW",
  "ND"      = "ND",
  "NFA+NFF" = c("NFA", "NFF"),
  "NHA+NHF" = c("NHA", "NHF")
)

# Extract the subtypes present in each group (TPM > 0)
venn_list <- map(groups, function(keys) {
  ARGs %>%
    select(Type, Subtype, matches(keys)) %>%
    pivot_longer(-c(Type, Subtype), values_to = "TPM") %>%
    filter(TPM > 0) %>%
    pull(Subtype) %>%
    unique()
})

# Specify fill colors for the four groups
custom_colors <- c("NW"       = "#E0BBD0",
                   "ND"       = "#CBD7FD",
                   "NFA+NFF"  = "#EFC99B",
                   "NHA+NHF"  = "#BED2C5")

# Draw the Venn diagram (ggvenn uses the custom colors directly)
ggvenn(
  data = venn_list,
  fill_color = custom_colors,
  stroke_size = 0,
  stroke_color = NA,      # Remove the border color
  set_name_size = 4
)
##############################################Differential ARGs#####################################################
# Required packages
library(DESeq2)
library(tidyverse)
# ========== 1. Extract PM / NW columns ==========
sample_cols <- names(ARGs)[-(1:2)]

# Four early-winter groups
early_cols <- unlist(list(
  grep("PM", sample_cols, value = TRUE),
  grep("PF", sample_cols, value = TRUE),
  grep("FPB|FPD", sample_cols, value = TRUE),
  grep("HFB|HFD", sample_cols, value = TRUE)
))
late_cols <- unlist(list(
  grep("NW", sample_cols, value = TRUE),
  grep("ND", sample_cols, value = TRUE),
  grep("NFA|NFF", sample_cols, value = TRUE),
  grep("NHA|NHF", sample_cols, value = TRUE)
))

cat("Early winter samples:", length(early_cols),
    "\nLate winter samples:", length(late_cols), "\n")
# Check the number of samples in each group


# ========== 2. Build the integer count matrix ==========
count_mat <- ARGs %>%
  select(Subtype, all_of(c(early_cols, late_cols))) %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), ~ as.integer(round(.)))) %>%   # Ensure integers
  as.matrix()

# ========== 3. Group information ==========
coldata <- data.frame(
  row.names = colnames(count_mat),
  condition = factor(c(rep("PM", length(early_cols)), 
                       rep("NW", length(late_cols))))
)

# ========== 4. DESeq2 analysis ==========
dds <- DESeqDataSetFromMatrix(countData = count_mat,
                              colData = coldata,
                              design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "PM", "NW")) %>%
  as.data.frame() %>%
  rownames_to_column("Subtype") %>%
  filter(!is.na(padj))

# ========== 5. Filter significantly up-regulated (PM > NW)==========
up_sig <- res %>%
  filter(padj < 0.05, log2FoldChange > 0) %>%
  arrange(desc(log2FoldChange))

# Check the number of results
cat("Significantly up-regulated ARGs:", nrow(up_sig), "\n")

# ========== 6. Bar plot (top 25)==========
dat <- res %>%
  filter(!is.na(padj)) %>%
  mutate(
    absFC  = abs(log2FoldChange),
    group  = if_else(log2FoldChange > 0, "PM", "NW"),  # Determine the up-regulation direction
    stars  = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  ) %>%
  filter(padj < 0.05) %>%
  slice_max(absFC, n = 10)                # Show the top 30 by absolute value (adjustable)

# 2. Plot -------------------------------------------
ggplot(dat, aes(x = absFC, y = reorder(Subtype, absFC))) +
  geom_col(aes(fill = group), width = 0.7) +
  geom_text(aes(label = stars, x = absFC + max(absFC)*0.02),  # Asterisks at the bar tops
            size = 4, hjust = 0) +
  scale_fill_manual(values = c("PM" ="#FB8072", "NW" = "#8DD3C7"),
                    labels = c("PM"="PM (early winter)","NW"= "NW (late winter)")) +
  labs(x = expression("|" * log[2] * " Fold Change |"),
       y = "ARG subtype",
       title = "Differentially abundant ARGs in water (PM vs NW)") +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(face = "bold"),
    legend.position = c(0.85, 0.15),
    legend.justification = c(1, 0)
  )


# ========== Extract early- vs late-winter water columns PM vs NW ==========
sample_cols <- names(ARGs)[-(1:2)]
pm_cols <- grep("PM", sample_cols, value = TRUE)
nw_cols <- grep("NW", sample_cols, value = TRUE)

# Check the column counts (should be about 39 each)
cat("PM samples:", length(pm_cols), "\nNW samples:", length(nw_cols), "\n")

# ========== 2. Build the integer count matrix ==========
count_mat <- ARGs %>%
  select(Subtype, all_of(c(pm_cols, nw_cols))) %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), ~ as.integer(round(.)))) %>%   # Ensure integers
  as.matrix()

# ========== 3. Group information ==========
coldata <- data.frame(
  row.names = colnames(count_mat),
  condition = factor(c(rep("PM", length(pm_cols)), 
                       rep("NW", length(nw_cols))))
)

# ========== 4. DESeq2 analysis ==========
dds <- DESeqDataSetFromMatrix(countData = count_mat,
                              colData = coldata,
                              design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "PM", "NW")) %>%
  as.data.frame() %>%
  rownames_to_column("Subtype") %>%
  filter(!is.na(padj))

# ========== 5. Filter significantly up-regulated (PM > NW)==========
up_sig <- res %>%
  filter(padj < 0.05, log2FoldChange > 0) %>%
  arrange(desc(log2FoldChange))

# Check the number of results
cat("Significantly up-regulated ARGs:", nrow(up_sig), "\n")

# ========== 6. Bar plot (top 25)==========
dat <- res %>%
  filter(!is.na(padj)) %>%
  mutate(
    absFC  = abs(log2FoldChange),
    group  = if_else(log2FoldChange > 0, "PM", "NW"),  # Determine the up-regulation direction
    stars  = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  ) %>%
  filter(padj < 0.05) %>%
  slice_max(absFC, n = 10)                # Show the top 30 by absolute value (adjustable)

# 2. Plot -------------------------------------------
ggplot(dat, aes(x = absFC, y = reorder(Subtype, absFC))) +
  geom_col(aes(fill = group), width = 0.7) +
  geom_text(aes(label = stars, x = absFC + max(absFC)*0.02),  # Asterisks at the bar tops
            size = 4, hjust = 0) +
  scale_fill_manual(values = c("PM" ="#FB8072", "NW" = "#8DD3C7"),
                    labels = c("PM (early winter)", "NW (late winter)")) +
  labs(x = expression("|" * log[2] * " Fold Change |"),
       y = "ARG subtype",
       title = "Differentially abundant ARGs in water (PM vs NW)") +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(face = "bold"),
    legend.position = c(0.85, 0.15),
    legend.justification = c(1, 0)
  )
# ========== Extract early- vs late-winter sediment columns PF vs ND ==========
sample_cols <- names(ARGs)[-(1:2)]
pm_cols <- grep("PF", sample_cols, value = TRUE)
nw_cols <- grep("ND", sample_cols, value = TRUE)

# Check the column counts (should be about 39 each)
cat("PM samples:", length(pm_cols), "\nNW samples:", length(nw_cols), "\n")

# ========== 2. Build the integer count matrix ==========
count_mat <- ARGs %>%
  select(Subtype, all_of(c(pm_cols, nw_cols))) %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), ~ as.integer(round(.)))) %>%   # Ensure integers
  as.matrix()

# ========== 3. Group information ==========
coldata <- data.frame(
  row.names = colnames(count_mat),
  condition = factor(c(rep("PM", length(pm_cols)), 
                       rep("NW", length(nw_cols))))
)

# ========== 4. DESeq2 analysis ==========
dds <- DESeqDataSetFromMatrix(countData = count_mat,
                              colData = coldata,
                              design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "PM", "NW")) %>%
  as.data.frame() %>%
  rownames_to_column("Subtype") %>%
  filter(!is.na(padj))

# ========== 5. Filter significantly up-regulated (PM > NW)==========
up_sig <- res %>%
  filter(padj < 0.05, log2FoldChange > 0) %>%
  arrange(desc(log2FoldChange))

# Check the number of results
cat("Significantly up-regulated ARGs:", nrow(up_sig), "\n")

# ========== 6. Bar plot (top 25)==========
dat <- res %>%
  filter(!is.na(padj)) %>%
  mutate(
    absFC  = abs(log2FoldChange),
    group  = if_else(log2FoldChange > 0, "PM", "NW"),  # Determine the up-regulation direction
    stars  = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  ) %>%
  filter(padj < 0.05) %>%
  slice_max(absFC, n = 10)                # Show the top 30 by absolute value (adjustable)

# 2. Plot -------------------------------------------
ggplot(dat, aes(x = absFC, y = reorder(Subtype, absFC))) +
  geom_col(aes(fill = group), width = 0.7) +
  geom_text(aes(label = stars, x = absFC + max(absFC)*0.02),  # Asterisks at the bar tops
            size = 4, hjust = 0) +
  scale_fill_manual(values = c("PM" ="#FB8072", "NW" = "#8DD3C7"),
                    labels = c("PM (early winter)", "NW (late winter)")) +
  labs(x = expression("|" * log[2] * " Fold Change |"),
       y = "ARG subtype",
       title = "Differentially abundant ARGs in water (PM vs NW)") +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(face = "bold"),
    legend.position = c(0.85, 0.15),
    legend.justification = c(1, 0)
  )
# ========== Early- vs late-winter feces=========
sample_cols <- names(ARGs)[-(1:2)]

# Four early-winter groups
early_cols <- unlist(list(
  grep("FPB", sample_cols, value = TRUE),
  grep("FPD", sample_cols, value = TRUE)
))
late_cols <- unlist(list(
  grep("NFA", sample_cols, value = TRUE),
  grep("NFF", sample_cols, value = TRUE)
))

cat("Early winter samples:", length(early_cols),
    "\nLate winter samples:", length(late_cols), "\n")
# Check the number of samples in each group


# ========== 2. Build the integer count matrix ==========
count_mat <- ARGs %>%
  select(Subtype, all_of(c(early_cols, late_cols))) %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), ~ as.integer(round(.)))) %>%   # Ensure integers
  as.matrix()

# ========== 3. Group information ==========
coldata <- data.frame(
  row.names = colnames(count_mat),
  condition = factor(c(rep("PM", length(early_cols)), 
                       rep("NW", length(late_cols))))
)

# ========== 4. DESeq2 analysis ==========
dds <- DESeqDataSetFromMatrix(countData = count_mat,
                              colData = coldata,
                              design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "PM", "NW")) %>%
  as.data.frame() %>%
  rownames_to_column("Subtype") %>%
  filter(!is.na(padj))

# ========== 5. Filter significantly up-regulated (PM > NW)==========
up_sig <- res %>%
  filter(padj < 0.05, log2FoldChange > 0) %>%
  arrange(desc(log2FoldChange))

# Check the number of results
cat("Significantly up-regulated ARGs:", nrow(up_sig), "\n")

# ========== 6. Bar plot (top 25)==========
dat <- res %>%
  filter(!is.na(padj)) %>%
  mutate(
    absFC  = abs(log2FoldChange),
    group  = if_else(log2FoldChange > 0, "PM", "NW"),  # Determine the up-regulation direction
    stars  = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  ) %>%
  filter(padj < 0.05) %>%
  slice_max(absFC, n = 10)                # Show the top 30 by absolute value (adjustable)

# 2. Plot -------------------------------------------
ggplot(dat, aes(x = absFC, y = reorder(Subtype, absFC))) +
  geom_col(aes(fill = group), width = 0.7) +
  geom_text(aes(label = stars, x = absFC + max(absFC)*0.02),  # Asterisks at the bar tops
            size = 4, hjust = 0) +
  scale_fill_manual(values = c("PM" ="#FB8072", "NW" = "#8DD3C7"),
                    labels = c("PM (early winter)", "NW (late winter)")) +
  labs(x = expression("|" * log[2] * " Fold Change |"),
       y = "ARG subtype",
       title = "Differentially abundant ARGs in water (PM vs NW)") +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(face = "bold"),
    legend.position = c(0.85, 0.15),
    legend.justification = c(1, 0)
  )
# ========== Early- vs late-winter feathers=========
sample_cols <- names(ARGs)[-(1:2)]

# Four early-winter groups
early_cols <- unlist(list(
  grep("HFB", sample_cols, value = TRUE),
  grep("HFD", sample_cols, value = TRUE)
))
late_cols <- unlist(list(
  grep("NHA", sample_cols, value = TRUE),
  grep("NHF", sample_cols, value = TRUE)
))

cat("Early winter samples:", length(early_cols),
    "\nLate winter samples:", length(late_cols), "\n")
# Check the number of samples in each group


# ========== 2. Build the integer count matrix ==========
count_mat <- ARGs %>%
  select(Subtype, all_of(c(early_cols, late_cols))) %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), ~ as.integer(round(.)))) %>%   # Ensure integers
  as.matrix()

# ========== 3. Group information ==========
coldata <- data.frame(
  row.names = colnames(count_mat),
  condition = factor(c(rep("PM", length(early_cols)), 
                       rep("NW", length(late_cols))))
)

# ========== 4. DESeq2 analysis ==========
dds <- DESeqDataSetFromMatrix(countData = count_mat,
                              colData = coldata,
                              design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "PM", "NW")) %>%
  as.data.frame() %>%
  rownames_to_column("Subtype") %>%
  filter(!is.na(padj))

# ========== 5. Filter significantly up-regulated (PM > NW)==========
up_sig <- res %>%
  filter(padj < 0.05, log2FoldChange > 0) %>%
  arrange(desc(log2FoldChange))

# Check the number of results
cat("Significantly up-regulated ARGs:", nrow(up_sig), "\n")

# ========== 6. Bar plot (top 25)==========
dat <- res %>%
  filter(!is.na(padj)) %>%
  mutate(
    absFC  = abs(log2FoldChange),
    group  = if_else(log2FoldChange > 0, "PM", "NW"),  # Determine the up-regulation direction
    stars  = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ ""
    )
  ) %>%
  filter(padj < 0.05) %>%
  slice_max(absFC, n = 10)                # Show the top 30 by absolute value (adjustable)

# 2. Plot -------------------------------------------
ggplot(dat, aes(x = absFC, y = reorder(Subtype, absFC))) +
  geom_col(aes(fill = group), width = 0.7) +
  geom_text(aes(label = stars, x = absFC + max(absFC)*0.02),  # Asterisks at the bar tops
            size = 4, hjust = 0) +
  scale_fill_manual(values = c("PM" ="#FB8072", "NW" = "#8DD3C7"),
                    labels = c("PM (early winter)", "NW (late winter)")) +
  labs(x = expression("|" * log[2] * " Fold Change |"),
       y = "ARG subtype",
       title = "Differentially abundant ARGs in water (PM vs NW)") +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(face = "bold"),
    legend.position = c(0.85, 0.15),
    legend.justification = c(1, 0)
  )
###########################################NMDS analysis of PM vs NW ############################################
# ============================================================
# NMDS analysis of PM vs NW (Bray-Curtis) + PERMANOVA (9999 permutations)
# ============================================================
library(tidyverse)
library(vegan)
amplicon

# 1. Extract sample columns ------------------------------------------------
sample_cols <- names(ARGs)[-(1:2)]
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
pm_cols <- unlist(list(
  grep("HFB", sample_cols, value = TRUE),
  grep("HFD", sample_cols, value = TRUE)
))
nw_cols <- unlist(list(
  grep("NHA", sample_cols, value = TRUE),
  grep("NHF", sample_cols, value = TRUE)
))

# 2. Build the community matrix (samples × subtypes)-----------------------------------
comm <- ARGs %>%
  select(Subtype, all_of(c(pm_cols, nw_cols))) %>%
  column_to_rownames("Subtype") %>%
  t() %>%
  as.data.frame() %>%
  mutate(across(everything(), as.numeric))

# 3. Grouping ------------------------------------------------------
group <- factor(c(rep("PM", length(pm_cols)), rep("NW", length(nw_cols))))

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
  scale_color_manual(values = c("PM" = "#FB8072", "NW" = "#80B1D3")) +
  labs(
    x = "NMDS1", y = "NMDS2",
    title = "NMDS of ARG profiles (PM vs NW, Bray-Curtis)",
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

# ---------- 1. Ensure original column names are unique (prevent accidental duplication) ----------------
names(ARGs) <- make.unique(names(ARGs))
sample_cols <- names(ARGs)[-(1:2)]

# ---------- 2. Define early/late keywords and extract column names ---------------
early_keys <- c("PM", "PF", "FPB", "FPD", "HFB", "HFD")
late_keys  <- c("NW", "ND", "NFA", "NFF", "NHA", "NHF")

# Match separately to obtain the original column-name vectors
early_orig <- sample_cols[grepl(paste(early_keys, collapse = "|"), sample_cols)]
late_orig  <- sample_cols[grepl(paste(late_keys, collapse = "|"), sample_cols)]

# ---------- 3. Construct new column names (add prefixes) ---------------------------
early_new <- paste0("E_", early_orig)
late_new  <- paste0("L_", late_orig)

# ---------- 4. Build the combined data frame (Subtype + sample columns, with unique column names) ----
df_early <- ARGs %>%
  select(Subtype, all_of(early_orig)) %>%
  rename_with(~ early_new, all_of(early_orig))

df_late <- ARGs %>%
  select(Subtype, all_of(late_orig)) %>%
  rename_with(~ late_new, all_of(late_orig))

# Combine early and late (aligned by Subtype)
df_combined <- inner_join(df_early, df_late, by = "Subtype")

# ---------- 5. Generate the community matrix (samples × Subtype) ------------------
comm <- df_combined %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix() %>%
  t() %>%
  as.data.frame()

# ---------- 6. Sample information table --------------------------------------
sample_info <- data.frame(
  Sample = c(early_new, late_new),
  Period = factor(c(rep("Early", length(early_new)), rep("Late", length(late_new)))),
  Medium = factor(c(
    # Determine the medium by keyword (simplified: classify by matching the corresponding keyword)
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

# Ensure the comm row order matches sample_info
comm <- comm[sample_info$Sample, ]

# ---------- 7. Bray-Curtis distance matrix & PERMANOVA ----------------
bc_dist <- vegdist(comm, method = "bray")
set.seed(123)
permanova_res <- adonis2(bc_dist ~ sample_info$Period, permutations = 9999)
p_val <- permanova_res$`Pr(>F)`[1]
print(permanova_res)

# ---------- 8. NMDS ordination ---------------------------------------
set.seed(123)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 20, autotransform = FALSE)
stress <- round(nmds$stress, 3)

scores <- as.data.frame(scores(nmds, display = "sites"))
colnames(scores) <- c("NMDS1", "NMDS2")
scores$Sample <- rownames(scores)
scores <- left_join(scores, sample_info, by = "Sample")

# ---------- 9. Shape & color mapping --------------------------------
medium_shapes_fill <- c("Water" = 21, "Sediment" = 22, "Feces" = 23, "Feather" = 24)
medium_base_colors <- c("Water" = "#377EB8", "Sediment" = "#8DD3C7",
                        "Feces" = "#FB8072", "Feather" = "#BC80DB")

scores <- scores %>%
  mutate(
    PointColor = if_else(Period == "Early",
                         medium_base_colors[Medium],
                         lighten(medium_base_colors[Medium], amount = 0.4))
  )

# ---------- 10. Draw the NMDS plot -----------------------------------
ggplot(scores, aes(x = NMDS1, y = NMDS2)) +
  # Ellipses: no fill, colored border
  geom_mark_ellipse(aes(colour = Period, label = Period),
                    fill = NA, alpha = 1, show.legend = FALSE,
                    expand = unit(2, "mm"), label.fontsize = 0) +
  # Sample points: fill = PointColor, dark gray outline
  geom_point(aes(shape = Medium, fill = PointColor),
             color = "#D9D9D9", size = 3, stroke = 0.4) +
  scale_shape_manual(values = medium_shapes_fill) +
  scale_fill_identity() +
  scale_colour_manual(values = c("Early" = "#AA3A49", "Late" = "#487DB2")) +
  # ★ Fix the axis ranges
  xlim(-3, 5) + ylim(-2.5, 2.5) +
  labs(
    x = "NMDS1", y = "NMDS2",
    title = "NMDS of ARG profiles (Early vs Late winter)",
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
#################################################Niche breadth################################################
# ============================================================
# Niche breadth: PM vs NW (boxplot + radar chart)
# ============================================================
library(tidyverse)
library(vegan)      # Optional; only basic functions are used here
library(fmsb)       # Radar chart
library(ggpubr)     # Add p-values to the boxplot

# 1. Extract PM and NW sample columns ---------------------------------------
sample_cols <- names(ARGs)[-(1:2)]
##
pm_cols <- grep("PF", sample_cols, value = TRUE)
nw_cols <- grep("ND", sample_cols, value = TRUE)
##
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
##
pm_cols <- unlist(list(
  grep("PM", sample_cols, value = TRUE),
  grep("PF", sample_cols, value = TRUE),
  grep("FPB", sample_cols, value = TRUE),
  grep("FPD", sample_cols, value = TRUE),
  grep("HFB", sample_cols, value = TRUE),
  grep("HFD", sample_cols, value = TRUE)
))
nw_cols <- unlist(list(
  grep("NW", sample_cols, value = TRUE),
  grep("ND", sample_cols, value = TRUE),
  grep("NHA", sample_cols, value = TRUE),
  grep("NHF", sample_cols, value = TRUE),
  grep("NFA", sample_cols, value = TRUE),
  grep("NFF", sample_cols, value = TRUE)
))

# 2. Define the Levins standardized niche-breadth function ---------------------------
# Input: numeric vector x (abundance of a subtype across samples)
# Returns: standardized Levins index (0~1)
levins_std <- function(x) {
  if (all(x == 0)) return(0)
  p <- x / sum(x)                # Abundance proportions across samples
  B <- 1 / sum(p^2)              # Raw Levins index
  n <- length(x)
  (B - 1) / (n - 1)              # Standardize to 0-1
}

# 3. Build matrices and compute the niche breadth of each subtype in PM and NW -----------
# PM matrix (subtypes × samples)
pm_mat <- ARGs %>%
  select(Subtype, all_of(pm_cols)) %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

# NW matrix
nw_mat <- ARGs %>%
  select(Subtype, all_of(nw_cols)) %>%
  column_to_rownames("Subtype") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

# Compute breadth
pm_width <- apply(pm_mat, 1, levins_std)
nw_width <- apply(nw_mat, 1, levins_std)

# Combine into a data frame for plotting
width_df <- bind_rows(
  tibble(Subtype = names(pm_width), Width = pm_width, Group = "PM"),
  tibble(Subtype = names(nw_width), Width = nw_width, Group = "NW")
)

# 4. Boxplot + Wilcoxon test -------------------------------------

# Compute the mean and standard error (for error bars)
summary_df <- width_df %>%
  group_by(Group) %>%
  summarise(
    mean_width = mean(Width, na.rm = TRUE),
    se = sd(Width, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )






#library(tidyverse)
#library(ggpubr)
#library(fmsb)
#library(patchwork)        # Combine plots
#library(ggplotify)        # Convert a base graphic to ggplot

# ---------- 1. Bar plot (consistent with your code)----------
p_bar <- ggplot(summary_df, aes(x = Group, y = mean_width, color = Group)) +
  geom_col(fill = NA, width = 0.5, linewidth = 1) +
  geom_errorbar(aes(ymin = mean_width - se, ymax = mean_width + se),
                width = 0.1, linewidth = 0.8) +
  stat_compare_means(data = width_df, 
                     aes(x = Group, y = Width),
                     method = "wilcox.test", 
                     label = "p.format", 
                     label.x = 1.5, label.y = 0.175,        # Adjust the p-value position to fit the 0.4 upper limit
                     size = 4, inherit.aes = FALSE) +
  scale_color_manual(values = c("PM" = "#FB8072", "NW" = "#80B1D3")) +
  coord_cartesian(ylim = c(0, 0.2)) +                    # ★ Fixed y-axis range
  labs(x = "", y = "Standardized Levins niche breadth (mean ± SE)",
       title = "ARG subtype niche breadth") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        axis.line = element_line(color = "black"),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold"))
# ---------- 2. Radar chart (first wrap the drawing in a function, then convert)----------
# Select the top-8 subtypes by PM breadth
top8_pm <- names(sort(pm_width, decreasing = TRUE))[1:8]

# Radar chart data
radar_data <- rbind(
  rep(1, 8),                    # Maximum value (1 after standardization)
  rep(0, 8),                    # Minimum value
  pm_width[top8_pm],
  nw_width[top8_pm]
) %>% as.data.frame()
rownames(radar_data) <- c("Max", "Min", "PM", "NW")
colnames(radar_data) <- top8_pm

# Wrap the radarchart drawing in a function for as.ggplot
radar_grob <- as.ggplot(function() {
  radarchart(radar_data,
             pcol = c("#FB8072", "#80B1D3"),
             pfcol = c(scales::alpha("#FB8072", 0.3), scales::alpha("#80B1D3", 0.3)),
             plwd = 2,
             cglcol = "grey60", cglty = 1, axislabcol = "grey30",
             caxislabels = seq(0, 1, 0.25), vlcex = 0.8)
  legend("topright", legend = c("PM", "NW"), 
         col = c("#FB8072", "#80B1D3"), lwd = 2, bty = "n")
})

# ---------- 3. Combine: bar plot + radar chart (left-right)-------------------
combined_plot <- p_bar + radar_grob + plot_layout(widths = c(0.5, 1))
print(combined_plot)

# Save (optional)
ggsave("niche_breadth_combined.pdf", combined_plot, width = 10, height = 5)


############################################ARG source-tracking analysis######################################################

# ====================================================================
# Based on your original code, only sample filtering is added (NW as source, NFA+NFF as sink)
# Other filtering, loops, and FEAST calls are unchanged
# ====================================================================

library(readxl)
library(tibble)
library(vegan)

# -------------------- Read data --------------------
metadata <- read_excel("./溯源分析数据和代码/metadata.xlsx")
metadata <- column_to_rownames(metadata, var = colnames(metadata)[1])


# ==================================================

otus1 <- read_excel("./溯源分析数据和代码/SubTypeSARG.SubType.profile.xlsx")
otus1 <- column_to_rownames(otus1, var = colnames(otus1)[1])  # Rows are subtypes, columns are samples

# -------------------- The original code below is fully retained (only the filtering condition is modified as per your request) --------------------
otus <- otus1[, rownames(metadata)]    # metadata now contains only the target samples
colnames(otus)


otus <- otus[rowSums(otus > 1) >= ceiling(ncol(otus) * 0.001), ]   # Your filtering condition
colnames(otus)
#otus1 <- t(otus1)

###########
otus <- t(as.matrix(otus))
EM_iterations = 1000 #default 1000
different_sources_flag = 0

source("./溯源分析数据和代码/src.R") 

# Extract only those samples in common between the two tables
common.sample.ids <- intersect(rownames(metadata), rownames(otus))
otus <- otus[common.sample.ids,]
metadata <- metadata[common.sample.ids,]
if(length(common.sample.ids) <= 1) {
  message <- paste(sprintf('Error: there are %d sample ids in common '),
                   'between the metadata file and data table')
  stop(message)
}

if(different_sources_flag == 0){
  metadata$id[metadata$SourceSink == 'Source'] = NA
  metadata$id[metadata$SourceSink == 'Sink'] = c(1:length(which(metadata$SourceSink == 'Sink')))
}

envs <- metadata$Env
Ids <- na.omit(unique(metadata$id))
Proportions_est <- list()

for(it in 1:length(Ids)){
  if(different_sources_flag == 1){
    train.ix <- which(metadata$SourceSink=='Source' & metadata$id == Ids[it])
    test.ix <- which(metadata$SourceSink=='Sink' & metadata$id == Ids[it])
  } else {
    train.ix <- which(metadata$SourceSink=='Source')
    test.ix <- which(metadata$SourceSink=='Sink' & metadata$id == Ids[it])
  }
  print( train.ix )
  print(test.ix)
  num_sources <- length(train.ix)
  COVERAGE =  min(rowSums(otus[c(train.ix, test.ix),])) 
  str(COVERAGE)
  
  sources <- as.data.frame(as.matrix(rarefy(as.data.frame(otus[train.ix,]), COVERAGE)))
  sinks <- as.data.frame(as.matrix(rarefy(as.data.frame(t(as.matrix(otus[test.ix,]))), COVERAGE)))
  
  print(paste("Number of OTUs in the sink sample = ",length(which(sinks > 0))))
  print(paste("Seq depth in the sources and sink samples = ",COVERAGE))
  print(paste("The sink is:", envs[test.ix]))
  
  FEAST_output<-FEAST(source=sources, sinks = t(sinks), env = envs[train.ix], em_itr = EM_iterations, COVERAGE = COVERAGE)
  Proportions_est[[it]] <- FEAST_output$data_prop[,1]
  
  names(Proportions_est[[it]]) <- c(as.character(envs[train.ix]), "unknown")
  
  if(length(Proportions_est[[it]]) < num_sources +1){
    tmp = Proportions_est[[it]]
    Proportions_est[[it]][num_sources] = NA
    Proportions_est[[it]][num_sources+1] = tmp[num_sources]
  }
  
  print("Source mixing proportions")
  print(Proportions_est[[it]])
}

write.csv(Proportions_est, file = "./溯源分析数据和代码/FAECEs1_AGRs_FEAST_results.csv", quote = F)
#################################Plotting
library(readxl)
library(ggplot2)
library(ggbreak)

data <- read_excel("source.faeces1.xlsx")
point_names <- data[[1]]
mean_vals <- rowMeans(data[, -1], na.rm = TRUE)

plot_df <- data.frame(Point = factor(point_names, levels = point_names),
                      Value = mean_vals)

#break_start <- 0.02
#break_end   <- 0.0625

p <- ggplot(plot_df, aes(x = Point, y = Value)) +
  geom_segment(aes(xend = Point, yend = 0), color ="#CA81A9", size = 0.5) +
  geom_point(aes(color = Value), alpha = 0.9, size = 5) +
  scale_color_gradient(low ="#FFD3CB", high ="#FB8072") +
  scale_y_continuous(limits = c(0, 0.1)) +      # Your actual range
  # scale_y_break(c(break_start, break_end)) +      # Break point
  labs(x = "采样点", y = "溯源比例均值") +
  theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    # The three lines below remove the right y-axis
    axis.line.y.right  = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.text.y.right  = element_blank()
  )

print(p)
ggsave("Lollipop_BrokenAxis.pdf", width = 8, height = 6)
################ARG risk assessment#######################################################################
ARGs_rank <- read.delim("SARG/SARG.Rank.profile.xls", sep = "\t", check.names = FALSE)

# ============================================================
# Grouped boxplot of ARG Rank abundance (I~IV)
# Groups: PM, PF, HFB+HFD, FPB+FPD
# ============================================================

library(tidyverse)
library(rstatix)
library(ggpubr)

# ---------- 1. Read data ----------
ARGs_rank <- read.delim("SARG/SARG.Rank.profile.xls", 
                         sep = "\t", check.names = FALSE)

# Check the structure of the first few columns (optional)
# head(ARGs_rank[, 1:5])

# ---------- 2. Define sample groups ----------
# Extract group information from column names (sample names)
extract_group <- function(sample_names) {
  group <- case_when(
    grepl("NW", sample_names, ignore.case = TRUE)                ~ "NW",
    grepl("ND", sample_names, ignore.case = TRUE)                ~ "ND",
    grepl("NFA|NFF", sample_names, ignore.case = TRUE)           ~ "NFA+NFF",
    grepl("NHA|NHF", sample_names, ignore.case = TRUE)           ~ "NHA+NHF",
    TRUE                                                          ~ NA_character_
  )
  return(group)
}

# Extract sample columns (all except the first Rank column)
sample_cols <- colnames(ARGs_rank)[-1]
group_df <- data.frame(
  Sample = sample_cols,
  Group  = extract_group(sample_cols)
) %>% 
  filter(!is.na(Group))   # Remove samples that do not belong to these four groups

# ---------- 3. Convert to long format and add groups ----------
long_data <- ARGs_rank %>%
  pivot_longer(cols = all_of(group_df$Sample),
               names_to = "Sample", values_to = "Abundance") %>%
  left_join(group_df, by = "Sample") %>%
  filter(Rank %in% c("I", "II", "III", "IV")) %>%   # Keep only I~IV
  mutate(Rank = factor(Rank, levels = c("I", "II", "III", "IV")),
         Group = factor(Group, levels = c("NW", "ND", "NFA+NFF", "NHA+NHF")))

# ---------- 4. Statistical test (performed separately for each Rank) ----------
# Use Kruskal-Wallis + Dunn post-hoc test; keep only significant comparisons
stat_test <- long_data %>%
  group_by(Rank) %>%
  dunn_test(Abundance ~ Group, p.adjust.method = "BH") %>%
  filter(p.adj < 0.05) %>%          # Keep only significant results
  add_xy_position(x = "Group")      # Automatically determine annotation positions
# ---------- Plot boxplots separately by Rank ----------
# long_data and stat_test must already exist (from the previous data processing)

long_data <- long_data %>% 
  mutate(Abundance_log = log10(Abundance + 1))

# ---------- 3. Perform significance testing on log-transformed abundance ----------
stat_test_log <- long_data %>%
  group_by(Rank) %>%
  dunn_test(Abundance_log ~ Group, p.adjust.method = "BH") %>%
  filter(p.adj < 0.05) %>%
  add_xy_position(x = "Group")

# ---------- 4. Loop over four independent plots ----------
rank_list <- c("I", "II", "III", "IV")

for (rk in rank_list) {
  sub_data <- long_data %>% filter(Rank == rk)
  sub_stat <- stat_test_log %>% filter(Rank == rk)
  
  p <- ggplot(sub_data, aes(x = Group, y = Abundance_log, fill = Group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.5) +
    scale_fill_manual(values = c("NW" = "#F8766D", 
                                 "ND" = "#7CAE00",
                                 "NFA+NFF" = "#00BFC4",
                                 "NHA+NHF" = "#C77CFF")) +
    stat_pvalue_manual(sub_stat, label = "p.adj.signif", 
                       hide.ns = TRUE, tip.length = 0.01) +
    labs(x = NULL, 
         y = "log10(Abundance + 1)",
         title = paste0("ARGs abundance (Rank ", rk, ") - log10 scale")) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),            # Remove all gridlines
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  print(p)   # Display the plot
  # ggsave(paste0("Rank_", rk, "_log10.pdf"), p, width = 6, height = 5)
}
#$###############
library(patchwork)

plot_list <- list()

for (i in seq_along(rank_list)) {
  rk <- rank_list[i]
  sub_data <- long_data %>% filter(Rank == rk)
  sub_stat <- stat_test_log %>% filter(Rank == rk)
  
  p <- ggplot(sub_data, aes(x = Group, y = Abundance_log)) +
    # Box: border in Group color, white (or transparent) inside, no outliers shown
    geom_boxplot(aes(color = Group), fill = "white", 
                 outlier.shape = NA, alpha = 0.6) +
    # Points: Group color, solid circle, semi-transparent
    geom_jitter(aes(color = Group), width = 0.15, size = 1.5, 
                alpha = 0.5, shape = 16) +
    # Define the color of each group (border and point colors match)
    scale_color_manual(values = c("NW" = "#8DD3C7", 
                                  "ND" = "#FB8072",
                                  "NFA+NFF" = "#BC80DB",
                                  "NHA+NHF" = "#FDB462")) +
    stat_pvalue_manual(sub_stat, label = "p.adj.signif", 
                       hide.ns = TRUE, tip.length = 0.01) +
    labs(x = NULL, 
         y = "log10(Abundance + 1)",
         title = paste0("Rank ", rk)) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )
  
  plot_list[[i]] <- p
}
combined_plot <- wrap_plots(plot_list, nrow = 1)
print(combined_plot)
###########################################EWP VS LWP
#PM/NW,PF/ND,FPB+FPD/NHA+NHF,HFB+HFD/NHA+NHF
# ============================================================
# Two-group comparison boxplot of ARG Rank I~IV: PM vs NW
# ============================================================
library(tidyverse)
library(rstatix)
library(ggpubr)
library(patchwork)

# ---------- 1. Read data (assuming ARGs_rank is already loaded) ----------
# ARGs_rank <- read.delim("SARG/SARG.Rank.profile.xls", sep = "\t", check.names = FALSE)

# ---------- 2. Extract sample groups: use keywords directly from column names ----------
# Define the two groups to compare
group1_keyword <- "PF"
group2_keyword <- "ND"

# Filter the two sample groups from column names
sample_cols <- colnames(ARGs_rank)[-1]   # Drop the first Rank column
pm_samples <- sample_cols[grepl(group1_keyword, sample_cols, ignore.case = TRUE)]
nw_samples <- sample_cols[grepl(group2_keyword, sample_cols, ignore.case = TRUE)]

# Check whether samples were found
if (length(pm_samples) == 0 | length(nw_samples) == 0) {
  stop("未找到 PM 或 NW 样本，请检查关键词")
}

# Create the group data frame
group_df <- data.frame(
  Sample = c(pm_samples, nw_samples),
  Group  = c(rep("PF", length(pm_samples)), rep("ND", length(nw_samples)))
) %>%
  mutate(Group = factor(Group, levels = c("PF", "ND")))

# ---------- 3. Convert data to long format and apply a log10 transform ----------
long_data <- ARGs_rank %>%
  select(Rank, all_of(group_df$Sample)) %>%
  pivot_longer(cols = -Rank, names_to = "Sample", values_to = "Abundance") %>%
  left_join(group_df, by = "Sample") %>%
  filter(Rank %in% c("I", "II", "III", "IV")) %>%
  mutate(Rank = factor(Rank, levels = c("I", "II", "III", "IV")),
         Abundance_log = log10(Abundance + 1))

# ---------- 4. Statistical test (within each Rank, compare the two groups with the Wilcoxon rank-sum test) ----------
stat_test <- long_data %>%
  group_by(Rank) %>%
  wilcox_test(Abundance_log ~ Group) %>%
  add_significance() %>%
  add_xy_position(x = "Group")

# ---------- 5. Loop over boxplots for the four Ranks ----------
rank_list <- c("I", "II", "III", "IV")
plot_list <- list()

for (i in seq_along(rank_list)) {
  rk <- rank_list[i]
  sub_data <- long_data %>% filter(Rank == rk)
  sub_stat <- stat_test %>% filter(Rank == rk)
  
  # Dynamic y-axis range to leave room for p-value annotation
  y_range <- range(sub_data$Abundance_log, na.rm = TRUE)
  data_range <- diff(y_range)
  if (data_range == 0) { data_range <- 1; extra <- 2/3 }
  else { extra <- (2/3) * data_range }
  y_limits <- c(y_range[1] - 0.05 * data_range, y_range[2] + extra)
  
  if (nrow(sub_stat) > 0) {
    sub_stat <- sub_stat %>% mutate(y.position = y_range[2] + extra/2)
  }
  
  p <- ggplot(sub_data, aes(x = Group, y = Abundance_log)) +
    geom_boxplot(aes(color = Group), fill = "white", outlier.shape = NA, width = 0.6) +
    geom_jitter(aes(color = Group), width = 0.15, size = 1.5, alpha = 0.5, shape = 16) +
    scale_color_manual(values = c("PF" = "#FB8072", "ND" = "#8DD3C7")) +
    stat_pvalue_manual(sub_stat, label = "p.signif", hide.ns = TRUE, tip.length = 0.01) +
    scale_y_continuous(limits = y_limits) +
    labs(x = NULL, y = "log10(Abundance + 1)", title = paste("Rank", rk, ": PM vs NW")) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(size = 11)
    )
  
  plot_list[[i]] <- p
}

# ---------- 6. Combine four panels (one row, add abcd tags) ----------
combined_plot <- wrap_plots(plot_list, nrow = 1) +
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(face = "bold", size = 14))

print(combined_plot)


###################
library(tidyverse)
library(rstatix)
library(ggpubr)
library(patchwork)

# ---------- 1. Read data (assuming ARGs_rank is already loaded) ----------
# ARGs_rank <- read.delim("SARG/SARG.Rank.profile.xls", sep = "\t", check.names = FALSE)

# ---------- 2. Extract sample groups (PF and ND) ----------
group1_keyword <- "PF"
group2_keyword <- "ND"

sample_cols <- colnames(ARGs_rank)[-1]   # Drop the first Rank column
pf_samples <- sample_cols[grepl(group1_keyword, sample_cols, ignore.case = TRUE)]
nd_samples <- sample_cols[grepl(group2_keyword, sample_cols, ignore.case = TRUE)]

if (length(pf_samples) == 0 | length(nd_samples) == 0) {
  stop("未找到 PF 或 ND 样本，请检查关键词")
}

group_df <- data.frame(
  Sample = c(pf_samples, nd_samples),
  Group  = c(rep("PF", length(pf_samples)), rep("ND", length(nd_samples)))
) %>%
  mutate(Group = factor(Group, levels = c("PF", "ND")))

# ---------- 3. Convert data to long format, keep only Rank I and II ----------
long_data <- ARGs_rank %>%
  select(Rank, all_of(group_df$Sample)) %>%
  pivot_longer(cols = -Rank, names_to = "Sample", values_to = "Abundance") %>%
  left_join(group_df, by = "Sample") %>%
  filter(Rank %in% c("I", "II")) %>%                 # Keep only Rank I and II
  mutate(Abundance_log = log10(Abundance + 1))

# ---------- 4. Statistical test (compare PF and ND on pooled I+II) ----------
stat_test <- long_data %>%
  wilcox_test(Abundance_log ~ Group) %>%
  add_significance() %>%
  add_xy_position(x = "Group")

# ---------- 5. Draw the pooled boxplot ----------
# Dynamically adjust the y-axis range to leave room for p-value annotation
y_range <- range(long_data$Abundance_log, na.rm = TRUE)
data_range <- diff(y_range)
if (data_range == 0) data_range <- 1
extra <- (2/3) * data_range
y_limits <- c(y_range[1] - 0.05 * data_range, y_range[2] + extra)

# Adjust the p-value annotation position
if (nrow(stat_test) > 0) {
  stat_test <- stat_test %>% mutate(y.position = y_range[2] + extra/2)
}

p <- ggplot(long_data, aes(x = Group, y = Abundance_log)) +
  geom_boxplot(aes(color = Group), fill = "white", outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(color = Group), width = 0.15, size = 1.5, alpha = 0.5, shape = 16) +
  scale_color_manual(values = c("PF" = "#FB8072", "ND" = "#8DD3C7")) +
  stat_pvalue_manual(stat_test, label = "p.signif", hide.ns = TRUE, tip.length = 0.01) +
  scale_y_continuous(limits = y_limits) +
  labs(x = NULL, y = "log10(Abundance + 1)", 
       title = "Comparison of Rank I+II between PF and ND") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 11)
  )

# ---------- 6. Output ----------
print(p)

# Optional: save the plot
ggsave("PF_ND_RankI_II_boxplot.pdf", p, width = 5, height = 6)
library(tidyverse)
library(rstatix)
library(ggpubr)
library(patchwork)

# ---------- 1. Read data (assuming ARGs_rank is already loaded) ----------
# ARGs_rank <- read.delim("SARG/SARG.Rank.profile.xls", sep = "\t", check.names = FALSE)

# ---------- 2. Extract sample groups (PM and NW) ----------
group1_keyword <- "PM"
group2_keyword <- "NW"

sample_cols <- colnames(ARGs_rank)[-1]   # Drop the first Rank column
pm_samples <- sample_cols[grepl(group1_keyword, sample_cols, ignore.case = TRUE)]
nw_samples <- sample_cols[grepl(group2_keyword, sample_cols, ignore.case = TRUE)]

if (length(pm_samples) == 0 | length(nw_samples) == 0) {
  stop("未找到 PM 或 NW 样本，请检查关键词")
}

group_df <- data.frame(
  Sample = c(pm_samples, nw_samples),
  Group  = c(rep("PM", length(pm_samples)), rep("NW", length(nw_samples)))
) %>%
  mutate(Group = factor(Group, levels = c("PM", "NW")))

# ---------- 3. Convert data to long format, keep only Rank I and II ----------
long_data <- ARGs_rank %>%
  select(Rank, all_of(group_df$Sample)) %>%
  pivot_longer(cols = -Rank, names_to = "Sample", values_to = "Abundance") %>%
  left_join(group_df, by = "Sample") %>%
  filter(Rank %in% c("I", "II")) %>%                 # Keep only Rank I and II
  mutate(Abundance_log = log10(Abundance + 1))

# ---------- 4. Statistical test (compare PM and NW on pooled I+II) ----------
stat_test <- long_data %>%
  wilcox_test(Abundance_log ~ Group) %>%
  add_significance() %>%
  add_xy_position(x = "Group")

# ---------- 5. Draw the pooled boxplot ----------
# Dynamically adjust the y-axis range to leave room for p-value annotation
y_range <- range(long_data$Abundance_log, na.rm = TRUE)
data_range <- diff(y_range)
if (data_range == 0) data_range <- 1
extra <- (2/3) * data_range
y_limits <- c(y_range[1] - 0.05 * data_range, y_range[2] + extra)

# Adjust the p-value annotation position
if (nrow(stat_test) > 0) {
  stat_test <- stat_test %>% mutate(y.position = y_range[2] + extra/2)
}

p <- ggplot(long_data, aes(x = Group, y = Abundance_log)) +
  geom_boxplot(aes(color = Group), fill = "white", outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(color = Group), width = 0.15, size = 1.5, alpha = 0.5, shape = 16) +
  scale_color_manual(values = c("PM" = "#FB8072", "NW" = "#8DD3C7")) +  # Colors can be customized
  stat_pvalue_manual(stat_test, label = "p.signif", hide.ns = TRUE, tip.length = 0.01) +
  scale_y_continuous(limits = y_limits) +
  labs(x = NULL, y = "log10(Abundance + 1)", 
       title = "Comparison of Rank I+II between PM and NW") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 11)
  )

# ---------- 6. Output ----------
print(p)

# Optional: save the plot
ggsave("PM_NW_RankI_II_boxplot.pdf", p, width = 5, height = 6)
###################
# Save (optional)
# ggsave("ARGs_PM_vs_NW.pdf", combined_plot, width = 14, height = 4.5)
###########
# ============================================================
# Two-group comparison boxplot of ARG Rank I~IV: PFB/PFD vs NFA/NFF
# ============================================================
library(tidyverse)
library(rstatix)
library(ggpubr)
library(patchwork)

# ---------- 1. Read data (assuming ARGs_rank is already loaded) ----------
# ARGs_rank <- read.delim("SARG/SARG.Rank.profile.xls", sep = "\t", check.names = FALSE)

# ---------- 2. Define the two group keywords to compare ----------
# Group 1: sample names containing FPB or FPD
# Group 2: sample names containing NFA or NFF
group1_kw <- "HFB|HFD"
group2_kw <- "NHA|NHF"

# Filter from column names
sample_cols <- colnames(ARGs_rank)[-1]
g1_samples <- sample_cols[grepl(group1_kw, sample_cols, ignore.case = TRUE)]
g2_samples <- sample_cols[grepl(group2_kw, sample_cols, ignore.case = TRUE)]

# Check
if (length(g1_samples) == 0 | length(g2_samples) == 0) {
  stop("未找到匹配的样本，请检查关键词")
}

# Set group names (customizable)
name1 <- "HFB+HFD"
name2 <- "NHA+NHF"

group_df <- data.frame(
  Sample = c(g1_samples, g2_samples),
  Group  = c(rep(name1, length(g1_samples)), rep(name2, length(g2_samples)))
) %>%
  mutate(Group = factor(Group, levels = c(name1, name2)))

# ---------- 3. Convert data to long format with a log10 transform ----------
long_data <- ARGs_rank %>%
  select(Rank, all_of(group_df$Sample)) %>%
  pivot_longer(cols = -Rank, names_to = "Sample", values_to = "Abundance") %>%
  left_join(group_df, by = "Sample") %>%
  filter(Rank %in% c("I", "II", "III", "IV")) %>%
  mutate(Rank = factor(Rank, levels = c("I", "II", "III", "IV")),
         Abundance_log = log10(Abundance + 1))

# ---------- 4. Statistical test (Wilcoxon test within each Rank) ----------
stat_test <- long_data %>%
  group_by(Rank) %>%
  wilcox_test(Abundance_log ~ Group) %>%
  add_significance() %>%
  add_xy_position(x = "Group")

# ---------- 5. Loop over boxplots for the four Ranks ----------
rank_list <- c("I", "II", "III", "IV")
plot_list <- list()

for (i in seq_along(rank_list)) {
  rk <- rank_list[i]
  sub_data <- long_data %>% filter(Rank == rk)
  sub_stat <- stat_test %>% filter(Rank == rk)
  
  # Dynamic y-axis to leave room for p-values
  y_range <- range(sub_data$Abundance_log, na.rm = TRUE)
  data_range <- diff(y_range)
  if (data_range == 0) { data_range <- 1; extra <- 2/3 }
  else { extra <- (2/3) * data_range }
  y_limits <- c(y_range[1] - 0.05 * data_range, y_range[2] + extra)
  
  if (nrow(sub_stat) > 0) {
    sub_stat <- sub_stat %>% mutate(y.position = y_range[2] + extra/2)
  }
  
  p <- ggplot(sub_data, aes(x = Group, y = Abundance_log)) +
    geom_boxplot(aes(color = Group), fill = "white", outlier.shape = NA, width = 0.6) +
    geom_jitter(aes(color = Group), width = 0.15, size = 1.5, alpha = 0.5, shape = 16) +
    scale_color_manual(values = setNames(c("#FB8072", "#8DD3C7"), c(name1, name2))) +
    stat_pvalue_manual(sub_stat, label = "p.signif", hide.ns = TRUE, tip.length = 0.01) +
    scale_y_continuous(limits = y_limits) +
    labs(x = NULL, y = "log10(Abundance + 1)", title = paste("Rank", rk, ":", name1, "vs", name2)) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold"),
      axis.text.x = element_text(size = 10)
    )
  
  plot_list[[i]] <- p
}

# ---------- 6. Combine four panels (one row, add abcd tags) ----------
combined_plot <- wrap_plots(plot_list, nrow = 1) +
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(face = "bold", size = 14))

print(combined_plot)

# Save (file name can be changed)
# ggsave("ARGs_PFB+PFD_vs_NFA+NFF.pdf", combined_plot, width = 14, height = 4.5)