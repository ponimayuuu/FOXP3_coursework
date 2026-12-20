"""Fig. 3: FOXP3 expression - GTEx v8 tissues (A) and HPA blood cell types (B).
Run from coursework/scripts:  python3 fig3_expression.py
Input: ../data/database_snapshot_2026-12-20.json  Output: ../fig3_FOXP3_expression.png
"""
import json, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = pathlib.Path(__file__).resolve().parent
snap = json.loads((here / "../data/database_snapshot_2026-12-20.json").read_text())

gtex = {k: v for k, v in snap["gtex_v8_median_TPM"].items() if isinstance(v, (int, float))}
gtex = dict(sorted(gtex.items(), key=lambda kv: kv[1]))
labels = [k.replace("_", " ") for k in gtex]

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.5), gridspec_kw={"width_ratios": [1, 1]})
a.barh(labels, list(gtex.values()), color="#4c72b0")
a.set_xlabel("median TPM (GTEx v8)")
a.set_title("A  FOXP3 in bulk tissues", loc="left", fontweight="bold")

# HPA v26.0 blood cell atlas (HPA dataset), 18 cell types + total PBMC
hpa = dict(sorted(snap["hpa_blood_cell_nTPM_HPA_dataset"].items(), key=lambda kv: kv[1]))
b.barh(list(hpa), list(hpa.values()), color=["#c44e52" if k == "T-reg" else "#999999" for k in hpa])
b.set_xlabel("nTPM (HPA v26.0, blood cell atlas)")
b.set_title("B  FOXP3 in blood cell types", loc="left", fontweight="bold")

for ax in (a, b):
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(here / "../fig3_FOXP3_expression.png", dpi=300)
print("saved", (here / "../fig3_FOXP3_expression.png").resolve())
