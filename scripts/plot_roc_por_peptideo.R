library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(pROC)

# 1. Load dataset
setwd("/home/mateo/Downloads")
dados <- read_csv("immrep2025_boltz_metrics.csv", show_col_types = FALSE)

# 2. Extract peptide identifier from complex name
# Naming scheme: complex_XXXXX_MHC_PEPTIDE_lbX
dados <- dados %>%
  filter(!is.na(label), !is.na(iptm)) %>%
  mutate(
    peptide = sapply(strsplit(complex, "_"), function(x) x[4])
  )

cat("Total valid complexes:", nrow(dados), "\n")
cat("Total unique peptides found:", n_distinct(dados$peptide), "\n")

# 3. Filter viable peptides for ROC analysis
# Statistical criteria: presence of both classes (n_pos >= 5, n_neg >= 5) and sample size (n_total >= 30)
viable_peptides <- dados %>%
  group_by(peptide) %>%
  summarise(
    n_total = n(),
    n_pos = sum(label == 1),
    n_neg = sum(label == 0),
    .groups = "drop"
  ) %>%
  filter(n_pos >= 5, n_neg >= 5, n_total >= 30) %>%
  arrange(desc(n_total))

cat("\nViable peptides selected for ROC analysis (N >= 30, with positives and negatives):\n")
print(viable_peptides)

# 4. Compute AUC, Wilcoxon p-value, significance stars, and ROC coordinates
auc_records <- list()
df_roc_list <- list()

for (pep in viable_peptides$peptide) {
  sub_data <- dados %>% filter(peptide == pep)
  
  # ROC calculation
  roc_pep <- roc(
    response = sub_data$label, 
    predictor = sub_data$iptm, 
    direction = "<", 
    quiet = TRUE
  )
  
  auc_val <- as.numeric(auc(roc_pep))
  
  # Wilcoxon rank-sum test (exact statistical test for AUC != 0.500)
  w_test <- wilcox.test(iptm ~ label, data = sub_data, exact = FALSE)
  p_val <- w_test$p.value
  
  # Assign significance stars
  sig_stars <- ""
  if (p_val < 0.001) {
    sig_stars <- "***"
  } else if (p_val < 0.01) {
    sig_stars <- "**"
  } else if (p_val < 0.05) {
    sig_stars <- "*"
  }
  
  # Legend label with sample size, AUC, and significance marker
  lbl <- sprintf("%s (N=%d, AUC=%.3f)%s", pep, nrow(sub_data), auc_val, sig_stars)
  
  auc_records[[pep]] <- data.frame(
    Peptide = pep,
    N_Total = nrow(sub_data),
    Positives = sum(sub_data$label == 1),
    Negatives = sum(sub_data$label == 0),
    AUC_ipTM = round(auc_val, 3),
    P_Value = p_val,
    Significance = ifelse(sig_stars == "", "ns", sig_stars)
  )
  
  # Extract ROC coordinates for plotting
  coords_pep <- coords(roc_pep, "all", ret = c("specificity", "sensitivity"), transpose = FALSE) %>%
    mutate(FPR = 1 - specificity, Peptide_Label = lbl)
  
  df_roc_list[[pep]] <- coords_pep
}

auc_table <- bind_rows(auc_records) %>% arrange(desc(AUC_ipTM))
df_curves <- bind_rows(df_roc_list)

cat("\n=== Peptide-Specific AUC Ranking (ipTM) with Statistical Significance ===\n")
print(auc_table)

# Export summary table to CSV
write_csv(auc_table, "auc_by_peptide_immrep2025.csv")

# 5. Generate ROC Curves plot
lbl_rand <- "Random Chance (AUC = 0.500)"

peptide_roc_plot <- ggplot() +
  # Random chance diagonal reference
  geom_segment(
    aes(x = 0, y = 0, xend = 1, yend = 1, linetype = lbl_rand),
    color = "#ef4444",
    linewidth = 0.8
  ) +
  # Peptide-specific ROC curves
  geom_line(
    data = df_curves,
    aes(x = FPR, y = sensitivity, color = Peptide_Label),
    linewidth = 1.0,
    alpha = 0.85
  ) +
  scale_linetype_manual(name = NULL, values = setNames("dotdash", lbl_rand)) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1.02), expand = c(0.01, 0.01), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "ROC Curves by Peptide: Boltz-2 ipTM on IMMREP 2025",
    subtitle = "Statistical significance vs random chance: * p < 0.05, ** p < 0.01, *** p < 0.001",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)",
    color = "Epitope (Sample Size, AUC)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0),
    plot.subtitle = element_text(color = "grey35", size = 10, margin = margin(b = 10)),
    axis.title = element_text(face = "bold", size = 11),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey20", fill = NA, linewidth = 0.8),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8.5)
  )

# 6. Save publication-grade figure (300 DPI)
ggsave(
  filename = "roc_curve_by_peptide_immrep2025.png",
  plot = peptide_roc_plot,
  width = 10,
  height = 6.5,
  dpi = 300
)

message("Analysis complete! Figure saved as 'roc_curve_by_peptide_immrep2025.png' and summary table as 'auc_by_peptide_immrep2025.csv'.")