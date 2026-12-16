# Pipeline Boltz-2: Benchmark Estrutural TCR-pMHC — Dataset IMMREP2025 (10.000 Complexos)

Pipeline automatizado e reproduzível para geração de manifestos YAML de 4 cadeias (domínios $\alpha_1/\alpha_2$ da fenda do MHC), inferência estrutural via **SLURM** utilizando alinhamento múltiplo de sequências (`--use_msa_server`), extração de métricas de confiança (`ipTM`, `pTM`, `confidence_score`) e avaliação estatística ROC-AUC por peptídeo para os **10.000 complexos** do benchmark **IMMREP2025** usando **Boltz-2**.

---

## 1. Arquitetura Molecular do Complexo (4 Cadeias)

Cada complexo TCR-pMHC Classe I do conjunto `immrep2025_complete_extended.csv` é modelado com 4 subunidades proteicas e suporte evolutivo gerado via `--use_msa_server`:

| Cadeia | Componente | Coluna de Origem no CSV |
| :---: | :--- | :--- |
| **A** | **MHC Classe I (Domínios $\alpha_1/\alpha_2$ da Fenda)** | `MHC_seq` |
| **B** | **Peptídeo Antigênico** | `peptide` |
| **C** | **TCR $\alpha$ (Domínio Variável)** | `TCR_A_full_variable_seq` |
| **D** | **TCR $\beta$ (Domínio Variável)** | `TCR_B_full_variable_seq` |

---

## 2. Estrutura do Repositório

```text
boltz-tcr-pmhc-immrep2025-10k/
├── examples/
│   ├── sample_input.csv                      # Amostra da tabela de entrada (5 complexos)
│   ├── complex_00001.yaml                    # Exemplo real de manifesto YAML gerado
│   └── complex_00002.yaml                    # Segundo exemplo real de manifesto YAML gerado
├── scripts/
│   ├── immrep2025_boltz_metrics.csv.R        # Cálculo de curvas ROC-AUC globais
│   ├── plot_heatmap_immrep2025.R             # Heatmap ROC-AUC por peptídeo com correção de Bonferroni
│   └── plot_roc_por_peptideo.R               # Curvas ROC estratificadas por epítopo
├── figures/
│   ├── roc_curve_boltz2_immrep2025.png       # Curva ROC global (ipTM, pTM e Confidence Score)
│   ├── heatmap_auc_by_peptide_immrep2025.png  # Heatmap de desempenho AUC por peptídeo
│   └── roc_curve_by_peptide_immrep2025.png   # Painel de curvas ROC por peptídeo
├── gerar_yamls_immrep.py                     # Converte immrep2025_complete_extended.csv em 10.000 YAMLs
├── run_boltz_immrep_gpu0.sh                  # Script SLURM para execução na gpu0 com --use_msa_server
├── extrair_metricas_immrep.py                # Extrai ipTM, pTM e confidence_score dos JSONs de saída
├── immrep2025_boltz_metrics.csv              # Tabela consolidada das métricas estruturais (10.000 complexos)
├── auc_by_peptide_immrep2025.csv             # Resumo estatístico de AUC por peptídeo
└── README.md
```

---

## 3. Resultados Principais (Benchmark IMMREP2025)

### Desempenho Discriminativo Global (ROC-AUC)
![Curva ROC IMMREP2025](figures/roc_curve_boltz2_immrep2025.png)

### Desempenho Estratificado por Peptídeo Antigênico
![Heatmap AUC por Peptídeo IMMREP2025](figures/heatmap_auc_by_peptide_immrep2025.png)

---

## 4. Fluxo de Execução Utilizado

### Pré-requisitos
```bash
conda create -n boltz_env python=3.10 -y
conda activate boltz_env
pip install boltz pandas pyyaml
```

### Etapa 1: Geração dos 10.000 Manifestos YAML
```bash
python gerar_yamls_immrep.py
```

### Etapa 2: Inferência Estrutural via SLURM (`gpu0`)
```bash
sbatch run_boltz_immrep_gpu0.sh
```
Parâmetros principais utilizados na predição:
* `--use_msa_server`
* `--diffusion_samples 1`
* `--recycling_steps 1`
* `--sampling_steps 25`

### Etapa 3: Extração das Métricas e Análise Estatística
```bash
python extrair_metricas_immrep.py
Rscript scripts/plot_heatmap_immrep2025.R
```

---

## 5. Série de Repositórios Boltz-2 TCR-pMHC

1. **Instalação & Primeiro Teste (Lisozima):** [`mateologia/boltz2-guide`](https://github.com/mateologia/boltz2-guide)
2. **Protótipo Pentamérico & Domínio $\alpha_3$ (5 Complexos):** [`mateologia/Boltz-2-protein-modeling-guide`](https://github.com/mateologia/Boltz-2-protein-modeling-guide)
3. **Dataset Immunity — Com MSA (1.782 Complexos):** [`mateologia/boltz-tcr-pmhc-immunity-with-msa`](https://github.com/mateologia/boltz-tcr-pmhc-immunity-with-msa)
4. **Dataset Immunity — Sem MSA (1.782 Complexos):** [`mateologia/boltz-tcr-pmhc-immunity-no-msa`](https://github.com/mateologia/boltz-tcr-pmhc-immunity-no-msa)
5. **Benchmark IMMREP2025 (10.000 Complexos):** `mateologia/boltz-tcr-pmhc-immrep2025-10k` *(este repositório)*
6. **Pipeline SLURM / GPU em Larga Escala (11.000 Complexos):** [`mateologia/boltz-tcr-pmhc-11k`](https://github.com/mateologia/boltz-tcr-pmhc-11k)
