library(readr)
library(dplyr)
library(ggplot2)
library(pROC)

# 1. Carregar os dados consolidados do IMMREP 2025
caminho_dados <- "immrep2025_boltz_metrics.csv"
dados <- read_csv(caminho_dados, show_col_types = FALSE)

# Filtrar eventuais valores nulos
dados <- dados %>%
  filter(!is.na(label), !is.na(iptm), !is.na(ptm), !is.na(confidence_score))

n_total <- format(nrow(dados), big.mark = ",")

# 2. Calcular curvas ROC e extrair valores de AUC
# direction = "<" garante que notas maiores predizem ligantes verdadeiros (label = 1)
roc_iptm <- roc(response = dados$label, predictor = dados$iptm, direction = "<", quiet = TRUE)
roc_ptm  <- roc(response = dados$label, predictor = dados$ptm,  direction = "<", quiet = TRUE)
roc_conf <- roc(response = dados$label, predictor = dados$confidence_score, direction = "<", quiet = TRUE)

auc_iptm <- sprintf("%.3f", auc(roc_iptm))
auc_ptm  <- sprintf("%.3f", auc(roc_ptm))
auc_conf <- sprintf("%.3f", auc(roc_conf))

lbl_iptm <- paste0("ipTM (AUC = ", auc_iptm, ")")
lbl_ptm  <- paste0("pTM (AUC = ", auc_ptm, ")")
lbl_conf <- paste0("Confidence Score (AUC = ", auc_conf, ")")
lbl_rand <- "Random Chance (AUC = 0.500)"

# 3. Extrair coordenadas e combinar em um único data frame
df_roc <- bind_rows(
  coords(roc_iptm, "all", ret = c("specificity", "sensitivity"), transpose = FALSE) %>%
    mutate(FPR = 1 - specificity, Metric = lbl_iptm),
  coords(roc_ptm, "all", ret = c("specificity", "sensitivity"), transpose = FALSE) %>%
    mutate(FPR = 1 - specificity, Metric = lbl_ptm),
  coords(roc_conf, "all", ret = c("specificity", "sensitivity"), transpose = FALSE) %>%
    mutate(FPR = 1 - specificity, Metric = lbl_conf)
)

# Definir a ordem dos fatores na legenda
ordem_metricas <- c(lbl_iptm, lbl_ptm, lbl_conf, lbl_rand)
df_roc$Metric <- factor(df_roc$Metric, levels = ordem_metricas)

# 4. Gerar o gráfico no padrão visual idêntico
grafico_roc <- ggplot() +
  # Linha diagonal de referência aleatória
  geom_segment(
    aes(x = 0, y = 0, xend = 1, yend = 1, color = lbl_rand, linetype = lbl_rand),
    linewidth = 0.9
  ) +
  # Curvas ROC do Boltz-2
  geom_line(
    data = df_roc,
    aes(x = FPR, y = sensitivity, color = Metric, linetype = Metric),
    linewidth = 1.1
  ) +
  scale_color_manual(
    name = NULL,
    values = c(
      setNames("#2563eb", lbl_iptm),
      setNames("#10b981", lbl_ptm),
      setNames("#f59e0b", lbl_conf),
      setNames("#ef4444", lbl_rand)
    )
  ) +
  scale_linetype_manual(
    name = NULL,
    values = c(
      setNames("solid", lbl_iptm),
      setNames("dashed", lbl_ptm),
      setNames("dotted", lbl_conf),
      setNames("dotdash", lbl_rand)
    )
  ) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0.01), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1.02), expand = c(0.01, 0.01), breaks = seq(0, 1, 0.2)) +
  labs(
    title = paste0("ROC Curves: Boltz-2 Metrics on TCR–pMHC Complexes (N=", n_total, ")"),
    subtitle = "Discriminative capacity evaluation between true binders and negative controls",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0),
    plot.subtitle = element_text(color = "grey35", size = 11, margin = margin(b = 12)),
    axis.title = element_text(face = "bold", size = 12),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey20", fill = NA, linewidth = 0.8),
    legend.position = c(0.72, 0.22),
    legend.background = element_rect(fill = alpha("white", 0.9), color = "grey80"),
    legend.key = element_blank(),
    legend.text = element_text(size = 10, face = "bold"),
    legend.margin = margin(6, 10, 6, 10)
  )

# 5. Salvar a figura em alta resolução (300 DPI)
ggsave(
  filename = "roc_curve_boltz2_immrep2025.png",
  plot = grafico_roc,
  width = 8,
  height = 7,
  dpi = 300
)

message("Figura salva com sucesso como 'roc_curve_boltz2_immrep2025.png'!")