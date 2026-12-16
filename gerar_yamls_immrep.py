import os
import re
import pandas as pd

# 1. Configurações de caminhos
CSV_PATH = "immrep2025_complete_extended.csv"
OUTPUT_DIR = "yamls_immrep2025_alpha1_alpha2"

os.makedirs(OUTPUT_DIR, exist_ok=True)

# 2. Carregar o dataset
print(f"Lendo dataset: {CSV_PATH}...")
df = pd.read_csv(CSV_PATH)
total_linhas = len(df)
print(f"Total de complexos a processar: {total_linhas}")

# 3. Gerar arquivos YAML com 4 entidades (MHC fenda, Peptídeo, TCR-A, TCR-B)
for idx, row in df.iterrows():
  # Identificador único e seguro para o nome do arquivo
  label = int(row['label'])
  pep = str(row['peptide']).strip()
  mhc_raw = (
      str(row['MHC'])
      .replace('*', '')
      .replace(':', '')
      .replace('HLA-', '')
      .strip()
  )

  # Nome formatado: complexo_00001_A0201_PEPTIDEO_lb1.yaml
  yaml_name = f"complex_{idx+1:05d}_{mhc_raw}_{pep}_lb{label}.yaml"
  yaml_path = os.path.join(OUTPUT_DIR, yaml_name)

  seq_mhc = str(row['MHC_seq']).strip()
  seq_pep = pep
  seq_tcra = str(row['TCR_A_full_variable_seq']).strip()
  seq_tcrb = str(row['TCR_B_full_variable_seq']).strip()

  yaml_content = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {seq_mhc}
  - protein:
      id: B
      sequence: {seq_pep}
  - protein:
      id: C
      sequence: {seq_tcra}
  - protein:
      id: D
      sequence: {seq_tcrb}
"""

  with open(yaml_path, 'w') as f:
    f.write(yaml_content)

  if (idx + 1) % 2000 == 0 or (idx + 1) == total_linhas:
    print(f"Processados {idx + 1}/{total_linhas} YAMLs...")

print(
    f"\nConcluído com sucesso! 10.000 arquivos gerados em: '{OUTPUT_DIR}/'"
)
