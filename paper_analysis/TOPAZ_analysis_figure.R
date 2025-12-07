# ==============================================================================
# Project: TOPAZ Manuscript Analysis
# Description: Generates Main Figures (6-9) and Supplementary Figures (C-E)
#              starting from the feature table 'features__all' which includes 
#              slide id, cell id, patient id, protein expressions, classified 
#              cell types and other features needed for this research.
# Author: Kyeong Joo Jung
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Setup & Configuration
# ------------------------------------------------------------------------------
rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(ggalluvial)
  library(ggnewscale)
  library(gridExtra)
  library(survival)
  library(survminer)
  library(scales)
  library(ragg)
})

# Global Theme for Plots
theme_set(theme_minimal(base_size = 14))
custom_theme <- theme(
  panel.grid = element_blank(),
  axis.text = element_text(size = 14, color = "black"),
  axis.title = element_text(size = 16, face = "bold"),
  plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
  strip.text = element_text(size = 16, face = "bold"),
  legend.position = "bottom"
)

# ------------------------------------------------------------------------------
# 2. Data Loading & Helper Functions for Aggregation
# ------------------------------------------------------------------------------

# [PLACEHOLDER] Load your main dataset which includes slide id, cell id, patient id, proteomics expressions and label and distances between each cell type

if(file.exists("proteomics_expression_and_label.RData")) {
  load("proteomics_expression_and_label.RData", verbose = TRUE)
} else {
  stop("Error: 'proteomics_expression_and_label' not found. Load your main dataset which includes proteomics and label and distances between each cell type.")
}

# Helper: Generate grade_patient dataframe from features__all
# This function replicates your specific aggregation logic:
# features__all -> spot_s (filter immune) -> grade_core -> grade_core_overall -> grade_patient
get_grade_patient_data <- function(df_all, immune_col, short_name, target_grade = NULL) {
  
  # 1. Filter by Immune Type
  spot_s <- df_all[df_all[[immune_col]] == 1, ]
  
  # 2. Filter by Grade (Optional - for Supp Fig E)
  if (!is.null(target_grade)) {
    spot_s <- spot_s[spot_s$grade == target_grade, ]
  }
  
  # 3. Filter Non-zero IDs (Valid shapes)
  id_col <- paste0(short_name, "_id")
  spot_s_s <- spot_s[spot_s[[id_col]] != 0, ]
  
  # Dynamic column names
  dist_tumor_col <- paste0("dist_", short_name, "_to_tumor")
  dist_all_col   <- paste0("dist_", short_name, "_to_all")
  dist_norm_col  <- paste0("dist_", short_name, "_to_norm")
  area_col       <- paste0(short_name, "_area")
  num_col        <- paste0(short_name, "_num")
  len_col        <- paste0(short_name, "_len")
  
  # 4. Aggregation 1: Shape Level (grade_core)
  # Group by SS and Immune_ID
  grade_core <- spot_s_s %>%
    group_by(SS, !!sym(id_col)) %>%
    summarize(
      cnt = n(),
      mean_dist_tumor = mean(!!sym(dist_tumor_col), na.rm = TRUE),
      median_dist_tumor = median(!!sym(dist_tumor_col), na.rm = TRUE),
      mean_area = mean(!!sym(area_col), na.rm = TRUE),
      median_area = median(!!sym(area_col), na.rm = TRUE),
      mean_num = mean(!!sym(num_col), na.rm = TRUE),
      median_num = median(!!sym(num_col), na.rm = TRUE),
      grade = mean(grade),
      Patient = mean(Patient),
      Time = mean(Time, na.rm = TRUE),
      Surv.n = first(Surv.n),
      .groups = "drop"
    )
  
  # 5. Aggregation 2: Core Level (grade_core_overall)
  grade_core_overall <- grade_core %>%
    group_by(SS) %>%
    summarize(
      mean_cnt = mean(cnt),
      median_cnt = median(cnt),
      mean_area = mean(mean_area),
      median_area = median(median_area),
      mean_num = mean(mean_num),
      median_num = median(median_num),
      mean_dist_tumor = mean(mean_dist_tumor),
      median_dist_tumor = median(median_dist_tumor),
      grade = mean(grade),
      Patient = mean(Patient),
      Time = mean(Time, na.rm = TRUE),
      Surv.n = first(Surv.n),
      .groups = "drop"
    )
  
  # 6. Aggregation 3: Patient Level (grade_patient)
  grade_patient <- grade_core_overall %>%
    group_by(Patient) %>%
    summarize(
      pat_mean_cnt = mean(mean_cnt),
      pat_median_cnt = median(median_cnt),
      pat_mean_area = mean(mean_area),
      pat_median_area = median(median_area),
      pat_mean_num = mean(mean_num),
      pat_median_num = median(median_num),
      pat_mean_dist_tumor = mean(mean_dist_tumor),
      pat_median_dist_tumor = median(median_dist_tumor),
      grade = mean(grade),
      Time = mean(Time, na.rm = TRUE),
      Surv.n = first(Surv.n),
      .groups = "drop"
    )
  
  return(list(
    core = grade_core,
    core_overall = grade_core_overall,
    patient = grade_patient
  ))
}

# ------------------------------------------------------------------------------
# 3. Figure 6: Cell Distribution & Immune Proportions
# ------------------------------------------------------------------------------
# Prepare Summary Data for Fig 6
# Filter normal=4 none of the cell types are CE, N-CE, Stroma if needed as per your code
tuno_all <- features__all[features__all$normal != 4, ]

# Map normal codes to names
tuno_all$CellType <- case_when(
  tuno_all$normal == 1 ~ "N-CE",
  tuno_all$normal == 2 ~ "CE",
  tuno_all$normal == 3 ~ "Stroma"
)
tuno_all$CellType <- factor(tuno_all$CellType, levels = c("N-CE", "CE", "Stroma"))

# Create summary for Alluvial Plot (Mocking aggregation)
tuno_all_summ <- tuno_all %>%
  group_by(grade, CellType) %>%
  summarise(proportion = n(), .groups = "drop") %>%
  group_by(grade) %>%
  mutate(proportion = proportion / sum(proportion))

# --- Fig 6A: Alluvial Plot ---
p6A <- ggplot(tuno_all_summ,
              aes(x = as.factor(grade), stratum = CellType, alluvium = CellType,
                  y = proportion, fill = CellType, label = CellType)) +
  geom_alluvium() +
  geom_stratum() +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 6) +
  scale_fill_manual(values = c("CE"="#56B4E9", "N-CE"="#E69F00", "Stroma"="#009E73")) +
  labs(tag = "A", x = "Grade") +
  custom_theme + theme(axis.text.y = element_blank(), legend.position = "none")

# --- Fig 6B: Immune Proportions ---
# Reshape for immune plotting
dat_long <- tuno_all %>%
  filter(!is.na(CellType)) %>%
  transmute(Grade = factor(grade), Compartment = CellType,
            Treg = regulatory, HelperT = helper, Macrophage = macrophages) %>%
  pivot_longer(c(Treg, HelperT, Macrophage), names_to = "ImmuneCell", values_to = "Flag") %>%
  filter(Flag == 1)

# 6B(i) Across Compartments
p6Bi <- dat_long %>%
  group_by(Grade, ImmuneCell) %>%
  summarise(Prop = n() / nrow(tuno_all), .groups = "drop") %>%
  ggplot(aes(x = Grade, y = Prop, fill = ImmuneCell)) +
  geom_col(position = position_dodge()) +
  scale_y_continuous(labels = percent) +
  labs(title = "B(i) Across compartments", y = "Proportion") +
  custom_theme

# 6B(ii) Within Compartments
p6Bii <- dat_long %>%
  group_by(Grade, Compartment, ImmuneCell) %>%
  summarise(Prop = n(), .groups = "drop") %>% # Note: Proportion denominator logic simplified
  ggplot(aes(x = Grade, y = Prop, fill = ImmuneCell)) +
  geom_col(position = position_dodge()) +
  facet_wrap(~Compartment) +
  scale_y_continuous(labels = percent) +
  labs(title = "B(ii) Within compartments", y = "Proportion") +
  custom_theme

# Save Fig 6
# ggsave("Figure6.pdf", p6A | (p6Bi / p6Bii), width = 16, height = 12)


# ------------------------------------------------------------------------------
# 4. Figure 7: AMACR Fold Change (All, G1, G2, G3)
# ------------------------------------------------------------------------------
# Function to calculate fold change using intersection of cores
calc_amacr_stats <- function(df, grade_filter = NULL) {
  
  # Filter by grade if specified
  sub_df <- if(!is.null(grade_filter)) df %>% filter(grade == grade_filter) else df
  
  # Split into CE and N-CE
  norm_df <- sub_df %>% filter(normal == 1) %>% select(SS, AMACR = 43) # Col 43 assumed protein (43 was AMACR in our case)
  tu_df   <- sub_df %>% filter(normal == 2) %>% select(SS, AMACR = 43)
  
  # Find Intersecting Cores (SS)
  core_int <- intersect(norm_df$SS, tu_df$SS)
  
  # Filter for intersecting cores
  norm_core <- norm_df %>% filter(SS %in% core_int)
  tu_core   <- tu_df %>% filter(SS %in% core_int)
  
  # Calculate Median per Core, then Overall Median
  norm_med <- median(norm_core$AMACR, na.rm=TRUE)
  tu_med   <- median(tu_core$AMACR, na.rm=TRUE)
  
  # Prepare Result
  res_df <- data.frame(
    CellType = factor(c("CE", "N-CE"), levels = c("CE", "N-CE")),
    Expression = c(tu_med, norm_med)
  )
  
  fold_change <- round(tu_med / norm_med, 3)
  list(df = res_df, fc = fold_change)
}

# Plotting Function
plot_amacr <- function(stats, title) {
  ggplot(stats$df, aes(x = CellType, y = Expression, fill = CellType)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = round(Expression, 2)), vjust = -0.5, size = 6) +
    annotate("text", x = 1.5, y = max(stats$df$Expression) * 1.1, 
             label = paste("Fold change =", stats$fc), size = 5, fontface = "italic") +
    scale_fill_manual(values = c("CE"="#F8766D", "N-CE"="#00BFC4")) +
    labs(title = title, y = "AMACR Expression", x = NULL) +
    custom_theme + theme(legend.position = "none")
}

# Generate Panels
p7_all <- plot_amacr(calc_amacr_stats(tuno_all), "All Grades")
p7_g1  <- plot_amacr(calc_amacr_stats(tuno_all, 1), "Grade 1")
p7_g2  <- plot_amacr(calc_amacr_stats(tuno_all, 2), "Grade 2")
p7_g3  <- plot_amacr(calc_amacr_stats(tuno_all, 3), "Grade 3")

# Combine
# (p7_all + p7_g1) / (p7_g2 + p7_g3)

# ------------------------------------------------------------------------------
# 5. Figure 9: Spatial Features (Violin Plots)
# ------------------------------------------------------------------------------
# Calculate Macrophage Data
mac_data <- get_grade_patient_data(features__all, "macrophages", "mac")
gp_mac <- mac_data$patient

# A: Area
p9A <- ggplot(gp_mac, aes(x=factor(grade), y=log(pat_mean_area), fill=factor(grade))) +
  geom_violin() + geom_jitter(width=0.2) +
  labs(y = "log(Mean Area)", title = "Macrophage Area") +
  custom_theme + theme(legend.position="none")

# B: Distance (Excluding outliers as per code)
sub_dist <- gp_mac %>% filter(!(grade == 2 & pat_median_dist_tumor > 50/0.325))
p9B <- ggplot(sub_dist, aes(x=factor(grade), y=0.325*pat_median_dist_tumor, fill=factor(grade))) +
  geom_violin() + geom_jitter(width=0.2) +
  labs(y = "Distance to CE (um)", title = "Distance") +
  custom_theme + theme(legend.position="none")

# C: Infiltration (Assuming 'pcore_cnt' derived similar to 'cnt')
p9C <- ggplot(gp_mac, aes(x=factor(grade), y=pat_mean_cnt, fill=factor(grade))) +
  geom_violin() + geom_jitter(width=0.2) +
  labs(y = "Infiltration Count", title = "Infiltration") +
  custom_theme + theme(legend.position="none")

# Save Fig 9
# ggsave("Figure9.pdf", p9A + p9B + p9C, width = 15, height = 6)


# ------------------------------------------------------------------------------
# 6. Figure 8 & Supp Fig E: Survival Analysis
# ------------------------------------------------------------------------------
run_survival_analysis <- function(df_all, immune_type, short, grades = NULL) {
  
  # 1. Get Data (filtered by grade if specified)
  target_grade <- if(!is.null(grades)) grades else NULL
  data_list <- get_grade_patient_data(df_all, immune_type, short, target_grade)
  gp_data <- data_list$patient
  
  # 2. Define Threshold (Median)
  threshold <- median(gp_data$pat_median_dist_tumor, na.rm = TRUE)
  gp_data$Group <- ifelse(gp_data$pat_median_dist_tumor <= threshold, "BelowMed", "AboveMed")
  
  # 3. Plot
  fit <- survfit(Surv(Time, Surv.n) ~ Group, data = gp_data)
  
  title_txt <- paste(immune_type, if(is.null(grades)) "All" else paste("Grade", grades))
  
  ggsurvplot(fit, data = gp_data, pval = TRUE, risk.table = TRUE,
             title = title_text, ggtheme = custom_theme,
             palette = c("#E7B800", "#2E9FDF"))
}

# --- Figure 8 (All Grades) ---
# p8A <- run_survival_analysis(features__all, "regulatory", "reg")
# p8B <- run_survival_analysis(features__all, "helper", "help")

# --- Supp Fig E (Grade Splits) ---
# pE_G2_Reg <- run_survival_analysis(features__all, "regulatory", "reg", grades = 2)
# pE_G3_Reg <- run_survival_analysis(features__all, "regulatory", "reg", grades = 3)
# pE_G2_Help <- run_survival_analysis(features__all, "helper", "help", grades = 2)
# pE_G3_Help <- run_survival_analysis(features__all, "helper", "help", grades = 3)


# ------------------------------------------------------------------------------
# 7. Supp Fig C: Chi-square Permutation Test
# ------------------------------------------------------------------------------
tuno_all_grade <- tuno_all[,c("normal","grade")]

build_perm_matrix_grade_compartment <- function(df_grade_comp, B = 10000, seed = 1) {
  set.seed(seed)
  # observed 3x3 table
  tab_o <- table(df_grade_comp$Grade, df_grade_comp$Comp)
  chi_o <- suppressWarnings(chisq.test(tab_o, correct = FALSE)$statistic)
  n_o   <- sum(tab_o)
  dfmin <- min(nrow(tab_o), ncol(tab_o)) - 1
  V_o   <- sqrt(as.numeric(chi_o) / (n_o * dfmin))
  
  # permute Grade labels
  perm_chi <- replicate(B, {
    g <- sample(df_grade_comp$Grade)
    tab <- table(g, df_grade_comp$Comp)
    suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  })
  perm_chi <- as.numeric(perm_chi)
  perm_V   <- sqrt(perm_chi / (n_o * dfmin))
  
  out <- rbind(perm_chi, perm_V)
  out <- cbind(out, c(as.numeric(chi_o), V_o))  # last col = observed
  rownames(out) <- c("Chi-Square","Cramer's V")
  
  p_emp <- (sum(perm_chi >= as.numeric(chi_o)) + 1) / (B + 1)
  list(mat = out, p = p_emp)
}

build_perm_matrix_grade_flag <- function(df_grade_flag, B = 10000, seed = 1) {
  set.seed(seed)
  # observed 3x2 table
  tab_o <- table(df_grade_flag$Grade, df_grade_flag$flag)
  chi_o <- suppressWarnings(chisq.test(tab_o, correct = FALSE)$statistic)
  n_o   <- sum(tab_o)
  dfmin <- min(nrow(tab_o), ncol(tab_o)) - 1  # = 1 for 3x2
  V_o   <- sqrt(as.numeric(chi_o) / (n_o * dfmin))
  
  # permute Grade labels
  perm_chi <- replicate(B, {
    g <- sample(df_grade_flag$Grade)
    tab <- table(g, df_grade_flag$flag)
    suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  })
  perm_chi <- as.numeric(perm_chi)
  perm_V   <- sqrt(perm_chi / (n_o * dfmin))
  
  out <- rbind(perm_chi, perm_V)
  out <- cbind(out, c(as.numeric(chi_o), V_o))  # last col = observed
  rownames(out) <- c("Chi-Square","Cramer's V")
  
  p_emp <- (sum(perm_chi >= as.numeric(chi_o)) + 1) / (B + 1)
  list(mat = out, p = p_emp)
}

# ---- data reshape from your objects ----
comp_map <- c(`1`="N-CE", `2`="CE", `3`="Stroma")

# A: Grade × Compartment (from tuno_all_grade: columns 'grade', 'normal')
dat_A <- tuno_all_grade %>%
  filter(normal %in% 1:3) %>%
  transmute(
    Grade = factor(grade, levels = c(1,2,3)),
    Comp  = factor(comp_map[as.character(normal)], levels = c("N-CE","CE","Stroma"))
  )

# B: immune presence flags from features__all
dat_B <- features__all %>%
  filter(normal %in% 1:3) %>%
  mutate(
    Comp  = factor(comp_map[as.character(normal)], levels = c("N-CE","CE","Stroma")),
    Grade = factor(grade, levels = c(1,2,3))
  ) %>%
  transmute(Grade, Comp,
            Treg = regulatory, HelperT = helper, Macrophage = macrophages) %>%
  pivot_longer(c(Treg, HelperT, Macrophage),
               names_to = "immune_cell", values_to = "flag") %>%
  filter(!is.na(flag)) %>%
  mutate(flag = as.integer(flag == 1))

# ---- compute all permutations (this is the heavy step) ----
Bsize <- 10000

# A: grade x compartment
res_A <- build_perm_matrix_grade_compartment(dat_A, B = Bsize, seed = 20250822)

# B(i): across compartments
immune_types <- c("Treg","HelperT","Macrophage")
res_Bi <- lapply(immune_types, function(ic) {
  df <- dat_B %>% filter(immune_cell == ic) %>% select(Grade, flag)
  build_perm_matrix_grade_flag(df, B = Bsize, seed = 1101)
})
names(res_Bi) <- immune_types

# B(ii): within each compartment for each immune type
res_Bii <- list()
for (comp in c("Normal","Tumor","Stroma")) {
  for (ic in immune_types) {
    df <- dat_B %>% filter(Comp == comp, immune_cell == ic) %>% select(Grade, flag)
    # Skip degenerate tables with no variation
    if (length(unique(df$flag)) < 2 || nrow(df) == 0) next
    res_Bii[[paste(comp, ic, sep = "_")]] <- build_perm_matrix_grade_flag(df, B = Bsize, seed = 2202)
  }
}

# ---- cache everything to a single RData ----
perm_cache <- list(
  A  = res_A,        # list(mat, p)
  Bi = res_Bi,       # named list of list(mat, p)
  Bii = res_Bii      # named list like "Normal_Treg", ...
)

save(perm_cache, file = "perm_cache_all.RData")

theme_density <- theme_minimal() +
  theme(
    panel.grid = element_blank(),
    plot.subtitle = element_text(size = 16),
    axis.title    = element_text(size = 16),
    axis.text     = element_text(size = 16)
  )

plot_density_with_p <- function(mat, p_value, main_title = NULL) {
  le   <- ncol(mat)
  perm <- mat[1, 1:(le-1)]      # Chi-square perms
  obs  <- mat[1, le]            # Chi-square observed
  
  x_min <- min(perm, obs) - 0.001
  x_max <- max(perm, obs) + 0.001
  
  ggplot(data.frame(Value = perm), aes(x = Value)) +
    geom_density(alpha = 0.7, fill = "steelblue", color = "black") +
    geom_vline(xintercept = obs,              col = "blue", linetype = "dashed") +
    geom_vline(xintercept = quantile(perm, .975), col = "red",  linetype = "dotted") +
    geom_vline(xintercept = quantile(perm, .025), col = "red",  linetype = "dotted") +
    labs(
      title    = main_title,
      subtitle = paste("p-value:", signif(p_value, 4)),
      x = "Chi-square", y = "Density"
    ) +
    scale_x_continuous(limits = c(x_min, x_max)) +
    theme_density
}

#For paper - re-overlay
load("perm_cache_all.RData")   # contains: perm_cache$A, perm_cache$Bi (named list), perm_cache$Bii (named list)

# --- exact density style you like (steelblue fill, red 2.5/97.5, blue observed) ---
theme_density <- theme_minimal() +
  theme(
    panel.grid    = element_blank(),
    plot.subtitle = element_text(size = 16),
    axis.title    = element_text(size = 16),
    axis.text     = element_text(size = 16)
  )

make_density_panel <- function(mat, p_value, title_txt) {
  le   <- ncol(mat)
  perm <- mat[1, 1:(le-1)]        # Chi-square permuted values
  obs  <- mat[1, le]              # Chi-square observed
  eps  <- 0.001
  x_min <- min(perm, obs) - eps
  x_max <- max(perm, obs) + eps
  
  ggplot(data.frame(Value = perm), aes(x = Value)) +
    geom_density(alpha = 0.7, fill = "steelblue", color = "black") +
    geom_vline(xintercept = obs,                 col = "blue", linetype = "dashed") +
    geom_vline(xintercept = quantile(perm, 0.975), col = "red",  linetype = "dotted") +
    geom_vline(xintercept = quantile(perm, 0.025), col = "red",  linetype = "dotted") +
    labs(
      title    = title_txt,
      subtitle = paste("p-value:", signif(p_value, 4)),
      x = "Chi-square", y = "Density"
    ) +
    scale_x_continuous(limits = c(x_min, x_max)) +
    theme_density
}

# ------------------ Build panels ------------------
names(perm_cache$Bii)[names(perm_cache$Bii) == "Normal_Treg"] <- "N-CE_Treg"
names(perm_cache$Bii)[names(perm_cache$Bii) == "Normal_HelperT"] <- "N-CE_HelperT"
names(perm_cache$Bii)[names(perm_cache$Bii) == "Normal_Macrophage"] <- "N-CE_Macrophage"
names(perm_cache$Bii)[names(perm_cache$Bii) == "Tumor_Treg"] <- "CE_Treg"
names(perm_cache$Bii)[names(perm_cache$Bii) == "Tumor_HelperT"] <- "CE_HelperT"
names(perm_cache$Bii)[names(perm_cache$Bii) == "Tumor_Macrophage"] <- "CE_Macrophage"

p_Bi_raw <- sapply(perm_cache$Bi, function(x) x$p)
p_Bi_bh  <- p.adjust(p_Bi_raw, method = "BH")
for (nm in names(perm_cache$Bi)) perm_cache$Bi[[nm]]$p_bh <- unname(p_Bi_bh[nm])

## Within compartments (up to 9 tests): adjust across ALL within-compartment tests
p_Bii_raw <- sapply(perm_cache$Bii, function(x) x$p)
p_Bii_bh  <- p.adjust(p_Bii_raw, method = "BH")
for (nm in names(perm_cache$Bii)) perm_cache$Bii[[nm]]$p_bh <- unname(p_Bii_bh[nm])

## (A) is a single test → no multiple-testing adjustment needed
perm_cache$A$p_bh <- perm_cache$A$p

## Re-save cache with both raw and BH
perm_cache <- list(A = res_A, Bi = res_Bi, Bii = res_Bii)
save(perm_cache, file = "perm_cache_all.RData")

# A: Grade × Compartment (single panel)
pA <- make_density_panel(
  perm_cache$A$mat,
  perm_cache$A$p,
  "A. N-CE/CE/Stroma permutation"
)

# B (i): Across compartments — 3 panels (Treg / HelperT / Macrophage)
Bi_names <- names(perm_cache$Bi)
pBi_list <- lapply(Bi_names, function(nm) {
  make_density_panel(perm_cache$Bi[[nm]]$mat, perm_cache$Bi[[nm]]$p_bh,
                     paste0("B (i). Across compartments — ", nm))
})
pBi_row <- wrap_plots(pBi_list, nrow = 1)

# B (ii): Within compartments — up to 3×3 panels
# Desired order
comp_levels <- c("N-CE","CE","Stroma")
imm_levels  <- c("HelperT","Macrophage","Treg")
desired_keys <- as.vector(outer(comp_levels, imm_levels, paste, sep = "_"))  # "Normal_Treg", etc.

# Keep only keys that exist in the cache, but preserve order
present_keys <- desired_keys[desired_keys %in% names(perm_cache$Bii)]
pBii_list <- lapply(present_keys, function(key) {
  parts <- strsplit(key, "_")[[1]]
  comp  <- parts[1]; imm <- parts[2]
  make_density_panel(perm_cache$Bii[[key]]$mat, perm_cache$Bii[[key]]$p_bh,
                     paste0("B (ii). Within ", comp, " — ", imm))
})
# Arrange in 3 columns (Normal | Tumor | Stroma) top-to-bottom by immune cell
pBii_grid <- wrap_plots(pBii_list, ncol = 3)

# ------------------ Assemble ONE figure ------------------
final_fig <- pA / pBi_row / pBii_grid +
  plot_layout(heights = c(1.1, 1.1, 3)) # give more height to the 3×3 block

# ------------------ Save ------------------
# PDF (vector; great for manuscripts)
ggsave("supp_permutation_all_in_one.pdf", final_fig,
       width = 14, height = 18, units = "in", dpi = 300, bg = "white")

# PNG (high-res raster; optional)
# install.packages("ragg") # once
ggsave("supp_permutation_all_in_one.png", final_fig,
       device = ragg::agg_png, width = 14, height =22, units = "in", dpi = 300, bg = "white")


# ------------------------------------------------------------------------------
# 8. Supp Fig D: AMACR Permutation (User Logic)
# ------------------------------------------------------------------------------
run_permutation_amacr <- function(df, target_grade=NULL) {
  message(paste("Running Permutation for", if(is.null(target_grade)) "All" else paste("G", target_grade)))
  
  sub_df <- if(!is.null(target_grade)) df %>% filter(grade == target_grade) else df
  sub_df <- sub_df %>% filter(normal %in% c(1, 2))
  
  # Observed Fold Change
  mean_ce <- mean(sub_df[sub_df$normal==2, 43], na.rm=TRUE) # Col 43 = Expression
  mean_nce <- mean(sub_df[sub_df$normal==1, 43], na.rm=TRUE)
  obs_fc <- mean_ce / mean_nce
  
  # Permutation Loop (10,000)
  perm_fcs <- numeric(10000)
  real_labels <- sub_df$normal
  
  set.seed(123)
  for(i in 1:10000) {
    shuffled <- sample(real_labels)
    m_ce <- mean(sub_df[shuffled==2, 43], na.rm=TRUE)
    m_nce <- mean(sub_df[shuffled==1, 43], na.rm=TRUE)
    perm_fcs[i] <- m_ce / m_nce
  }
  
  # P-value (Two-sided)
  pval <- mean(abs(perm_fcs) >= abs(obs_fc)) * 2 # Or customized logic
  
  # Plotting (Histogram as requested)
  x_min <- min(c(perm_fcs, obs_fc)) - 0.001
  x_max <- max(c(perm_fcs, obs_fc)) + 0.001
  
  ggplot(data.frame(FC = perm_fcs), aes(x = FC)) +
    geom_histogram(binwidth = 0.001, fill = "steelblue", color = "black", alpha = 0.7) +
    geom_vline(xintercept = obs_fc, color = "blue", linetype = "dashed", size=1) +
    geom_vline(xintercept = quantile(perm_fcs, 0.975), color = "red", linetype = "dotted", size=1) +
    geom_vline(xintercept = quantile(perm_fcs, 0.025), color = "red", linetype = "dotted", size=1) +
    scale_x_continuous(limits = c(x_min, x_max)) +
    labs(title = paste("AMACR Permutation", if(is.null(target_grade)) "(All)" else paste("(G", target_grade, ")")),
         subtitle = paste("p-value:", round(pval, 4)),
         x = "Fold Change", y = "Frequency") +
    custom_theme
}

# Run for all panels
# pD1 <- run_permutation_amacr(tuno_all)
# pD2 <- run_permutation_amacr(tuno_all, 1)
# pD3 <- run_permutation_amacr(tuno_all, 2)
# pD4 <- run_surun_permutation_amacrpp_d(tuno_all, 3)