# Benchmark Estrutural Boltz-2: Dataset IMMREP2025 (10.000 Complexos TCR-pMHC)

Avaliação em larga escala da capacidade discriminativa do **Boltz-2** na predição de interação **TCR-pMHC Classe I** utilizando **10.000 complexos pentaméricos** do benchmark **IMMREP2025**.

---

## 1. Visão Geral & Arquitetura Pentamérica

Cada complexo do conjunto IMMREP2025 foi modelado como um pentâmero completo ($\text{MHC-I } \alpha_1\alpha_2\alpha_3 + \beta_2\text{M} + \text{Peptídeo} + \text{TCR}\alpha + \text{TCR}\beta$) para avaliar o desempenho das métricas estruturais nativas (`ipTM`, `pTM`, `confidence_score`, `complex_plddt`, `complex_ipde`) na distinção entre pares TCR-pMHC ligantes (`label = 1`) e não-ligantes (`label = 0`).

---

## 2. Estrutura do Repositório

```text
boltz-tcr-pmhc-immrep2025-10k/
├── scripts/
│   ├── analysis_roc_immrep2025.R     # Cálculo de curvas ROC-AUC globais e estratificadas por peptídeo
│   └── plot_heatmap_immrep2025.R     # Geração de heatmaps comparativos das métricas por peptídeo
├── data/
│   ├── sample_immrep2025_input.csv   # Amostra da tabela de sequências de entrada (5 exemplos)
│   ├── immrep2025_boltz_metrics.csv  # Métricas estruturais consolidadas dos 10.000 complexos
│   └── auc_by_peptide_immrep2025.csv # Resumo tabular de AUC e intervalos de confiança por peptídeo
├── figures/
│   ├── roc_curve_boltz2_immrep2025.png       # Curva ROC global comparando métricas do Boltz-2
│   ├── roc_curve_by_peptide_immrep2025.png   # Curvas ROC individuais por peptídeo antigênico
│   └── heatmap_auc_by_peptide_immrep2025.png # Heatmap de desempenho (AUC) por métrica e peptídeo
└── README.md
```

---

## 3. Resultados Principais

### Desempenho Discriminativo Global (ROC-AUC)
![Curva ROC Global IMMREP2025](figures/roc_curve_boltz2_immrep2025.png)

### Desempenho Estratificado por Peptídeo Antigênico
![Heatmap AUC por Peptídeo](figures/heatmap_auc_by_peptide_immrep2025.png)

---

## 4. Como Reproduzir as Análises Estatísticas

### Requisitos (R $\ge$ 4.2)
```r
install.packages(c("tidyverse", "pROC", "ggplot2", "viridis", "scales"))
```

### Execução dos Scripts
Execute a partir da pasta `data/` (ou copie os scripts para o mesmo diretório dos CSVs) para gerar as curvas ROC e os heatmaps:
```bash
cd data/
Rscript ../scripts/analysis_roc_immrep2025.R
Rscript ../scripts/plot_heatmap_immrep2025.R
```

---

## 5. Série de Repositórios Boltz-2 TCR-pMHC

1. **Instalação & Primeiro Teste (Lisozima):** [`mateologia/boltz2-guide`](https://github.com/mateologia/boltz2-guide)
2. **Protótipo Pentamérico & Domínio $\alpha_3$ (5 Complexos):** [`mateologia/Boltz-2-protein-modeling-guide`](https://github.com/mateologia/Boltz-2-protein-modeling-guide)
3. **Benchmark IMMREP2025 (10.000 Complexos):** `mateologia/boltz-tcr-pmhc-immrep2025-10k` *(este repositório)*
4. **Pipeline SLURM / GPU em Larga Escala (11.000 Complexos):** [`mateologia/boltz-tcr-pmhc-11k`](https://github.com/mateologia/boltz-tcr-pmhc-11k)