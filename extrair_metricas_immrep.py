import glob
import json
import os
import re
import pandas as pd

RESULTS_DIR = os.path.expanduser(
    "~/boltz_results_immrep2025/boltz_results_yamls_immrep2025_alpha1_alpha2/predictions"
)
OUTPUT_CSV = "immrep2025_boltz_metrics.csv"

json_files = glob.glob(
    os.path.join(RESULTS_DIR, "**/*confidence*.json"), recursive=True
)
print(f"Total de arquivos JSON encontrados: {len(json_files)}")

records = []
for jf in json_files:
  try:
    with open(jf, "r") as f:
      data = json.load(f)

    # Extrai o rótulo (_lb0 ou _lb1)
    match_label = re.search(r"_lb([01])", jf)
    label = int(match_label.group(1)) if match_label else None

    # Nome da pasta do complexo
    complex_name = os.path.basename(os.path.dirname(jf))

    records.append({
        "complex": complex_name,
        "label": label,
        "iptm": data.get("iptm", None),
        "ptm": data.get("ptm", None),
        "confidence_score": data.get("confidence_score", None),
    })
  except Exception as e:
    continue

df = pd.DataFrame(records)
df.to_csv(OUTPUT_CSV, index=False)

print(f"\nFinalizado!")
print(f"Planilha '{OUTPUT_CSV}' criada com {len(df)} linhas.")
print("\nContagem por classe (label):")
print(df["label"].value_counts(dropna=False))
