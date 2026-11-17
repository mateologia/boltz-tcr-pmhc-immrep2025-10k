library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(pROC)
library(scales)

# 1. Carregar os dados
setwd("/home/mateo/Downloads")
dados <- read_csv("immrep2025_boltz_metrics.csv", show_col_types = FALSE)

# 2. Extrair peptídeo a partir do nome do complexo
dados <- dados %>%
  filter(!is.na(label)) %>%
  mutate(
    peptide = sapply(strsplit(complex, "_"), function(x) x[4])
  )

# 3. Filtrar peptídeos viáveis (positivos >= 5, negativos >= 5, N >= 30)
peptideos_viaveis <- dados %>%
  group_by(peptide) %>%
  summarise(
    n_total = n(),
    n_pos = sum(label == 1),
    n_neg = sum(label == 0),
    .groups = "drop"
  ) %>%
  filter(n_pos >= 5, n_neg >= 5, n_total >= 30) %>%
  pull(peptide)

# Nomes limpos para as métricas (sem underscore)
metricas <- c("iptm", "ptm", "confidence_score")
nomes_metricas <- c(
  "iptm" = "ipTM", 
  "ptm" = "pTM", 
  "confidence_score" = "Confidence Score"
)

# Limiar de Bonferroni
n_testes <- length(peptideos_viaveis) * length(metricas)
p_corte <- 0.05 / n_testes
cat(sprintf("Significance threshold with Bonferroni correction: p < %.5f (%d tests)\n", p_corte, n_testes))

# 4. Função auxiliar para calcular AUC e p-valor (Wilcoxon)
calcular_stats <- function(sub_df, metrica) {
  v_score <- sub_df[[metrica]]
  v_label <- sub_df$label
  
  valido <- !is.na(v_score)
  v_score <- v_score[valido]
  v_label <- v_label[valido]
  
  roc_obj <- roc(response = v_label, predictor = v_score, direction = "<", quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  p_val <- wilcox.test(v_score ~ v_label, exact = FALSE)$p.value
  
  return(c(auc = auc_val, pval = p_val))
}

# 5. Iterar sobre todos os peptídeos viáveis
lista_resultados <- list()

for (pep in peptideos_viaveis) {
  sub_df <- dados %>% filter(peptide == pep)
  
  for (m in metricas) {
    res <- calcular_stats(sub_df, m)
    lista_resultados[[length(lista_resultados) + 1]] <- data.frame(
      peptide = pep,
      metric = nomes_metricas[m],
      auc = res["auc"],
      pval = res["pval"]
    )
  }
}

# 6. Adicionar a linha "ALL (global)"
for (m in metricas) {
  res_global <- calcular_stats(dados, m)
  lista_resultados[[length(lista_resultados) + 1]] <- data.frame(
    peptide = "ALL (global)",
    metric = nomes_metricas[m],
    auc = res_global["auc"],
    pval = res_global["pval"]
  )
}

df_heatmap <- bind_rows(lista_resultados)

# Adicionar formatação de texto com asterisco (*) para significância
df_heatmap <- df_heatmap %>%
  mutate(
    sig_star = ifelse(pval < p_corte, "*", ""),
    label_txt = sprintf("%.2f%s", auc, sig_star)
  )

# 7. Ordenação: Peptídeos ordenados pelo AUC de ipTM com "ALL (global)" no topo
ranking_pep <- df_heatmap %>%
  filter(metric == "ipTM", peptide != "ALL (global)") %>%
  arrange(auc) %>%
  pull(peptide)

ordem_final_y <- c(ranking_pep, "ALL (global)")
df_heatmap$peptide <- factor(df_heatmap$peptide, levels = ordem_final_y)
df_heatmap$metric <- factor(df_heatmap$metric, levels = c("ipTM", "pTM", "Confidence Score"))

# 8. Plotar o Heatmap ajustado
grafico_heatmap <- ggplot(df_heatmap, aes(x = metric, y = peptide, fill = auc)) +
  geom_tile(color = "grey80", linewidth = 0.5) +
  geom_text(aes(label = label_txt), size = 3.8, fontface = "bold", color = "grey15") +
  scale_fill_gradient2(
    low = "#2166ac",
    mid = "#f7f7f7",
    high = "#b2182b",
    midpoint = 0.50,
    limits = c(0.30, 0.70),
    oob = squish,
    name = "ROC-AUC"
  ) +
  labs(
    title = "Boltz-2: confidence metrics vs. binding, by peptide (IMMREP 2025)",
    subtitle = sprintf("Cell = ROC-AUC (0.50 = chance). * = significant at p < %.4f (Bonferroni, %d tests).", p_corte, n_testes),
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5, hjust = 0),
    plot.subtitle = element_text(color = "grey35", size = 10.5, margin = margin(b = 12)),
    axis.text.x = element_text(face = "bold", size = 11, color = "black", margin = margin(t = 6)),
    axis.text.y = element_text(face = "bold", size = 9.5, color = "black"),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9.5),
    legend.key.height = unit(1.4, "cm"),
    plot.margin = margin(t = 15, r = 20, b = 15, l = 15)
  )

# 9. Salvar figura com largura e altura calculadas para não cortar nenhum elemento
ggsave(
  filename = "heatmap_auc_by_peptide_immrep2025.png",
  plot = grafico_heatmap,
  width = 8.0,
  height = 9.5,
  dpi = 300
)

message("Heatmap atualizado e salvo com sucesso como 'heatmap_auc_by_peptide_immrep2025.png'!")