"""Figura principal do manuscrito: AUROC por gene com IC por posição, e AUROC estratificado (results/preprint_*.tsv)."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
g = pd.read_csv(ROOT / "results/preprint_auroc_cluster.tsv", sep="\t")
s = pd.read_csv(ROOT / "results/preprint_estratificado.tsv", sep="\t")
GENES = ["pncA", "rpoB", "gyrA", "gyrB", "embB"]
SHOW = [("ESM-2 150M", "#b0b0b0"), ("ESM-2 650M", "#222222"), ("Evo 2 7B", "#777777"), ("Evo 2 40B", "#444444"), ("entropia 650M", "#000000")]
LABEL = {"entropia 650M": "Position only (ESM-2 650M entropy)"}

fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw=dict(width_ratios=[2.6, 1]))
w = 0.8 / len(SHOW)
for i, (m, c) in enumerate(SHOW):
    d = g[g.medida == m].set_index("gene").loc[GENES]
    x = np.arange(len(GENES)) + i * w
    a.bar(x, d.AUROC, w, color=c, label=LABEL.get(m, m))
    a.errorbar(x, d.AUROC, yerr=[d.AUROC - d.IC_lo, d.IC_hi - d.AUROC], fmt="none", ecolor="k", lw=0.8, capsize=1.5)
a.axhline(0.5, color="grey", lw=0.8, ls="--")
a.set_xticks(np.arange(len(GENES)) + 0.4 - w / 2)
nn = g[g.medida == "ESM-2 150M"].set_index("gene").loc[GENES]
a.set_xticklabels([f"{x}\n{int(nn.nR[x])} R / {int(nn.nS[x])} S" for x in GENES], fontsize=8)
a.set_ylabel("AUROC, resistant vs susceptible"); a.set_ylim(0, 1.05); a.set_title("a  Per gene (95% CI, bootstrap over positions)", loc="left", fontsize=9)
a.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)

order = ["ESM-2 8M", "ESM-2 35M", "ESM-2 150M", "ESM-2 650M", "Evo 2 7B", "Evo 2 40B", "entropia 650M"]
d = s.set_index("medida").loc[order]
cols = ["#e6e6e6", "#cfcfcf", "#b0b0b0", "#222222", "#777777", "#444444", "#000000"]
y = np.arange(len(order))[::-1]
b.barh(y, d.AUROC_estratificado, color=cols)
b.errorbar(d.AUROC_estratificado, y, xerr=[d.AUROC_estratificado - d.IC_lo, d.IC_hi - d.AUROC_estratificado], fmt="none", ecolor="k", lw=0.8, capsize=1.5)
b.axvline(0.5, color="grey", lw=0.8, ls="--"); b.set_yticks(y); b.set_yticklabels([LABEL.get(o, o).replace("Position only (ESM-2 650M entropy)", "Position only") for o in order], fontsize=8)
b.set_xlim(0, 1.02); b.set_xlabel("Gene-stratified AUROC"); b.set_title("b  Within-gene pairs only", loc="left", fontsize=9)
fig.tight_layout()
fig.savefig(ROOT / "figures/fig5_main.png", dpi=200)
print("ok")
