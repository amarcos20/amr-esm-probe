"""AUROC por gene e modelo no benchmark da OMS (resistente = grau 1/2; sensível = grau 4/5)."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
d = pd.read_csv(ROOT / "results/who_scores.tsv", sep="\t")
rng = np.random.default_rng(2026)


def auc(y, s):
    r = stats.rankdata(s); n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def boot(y, s, n=2000):
    i1, i0 = np.where(y == 1)[0], np.where(y == 0)[0]; v = []
    for _ in range(n):
        idx = np.r_[rng.choice(i1, len(i1)), rng.choice(i0, len(i0))]
        v.append(auc(y[idx], s[idx]))
    return np.percentile(v, [2.5, 97.5])


rows = []
feats = {"-LLR (ESM-2)": lambda g: -g.LLR, "-BLOSUM62": lambda g: -g.BLOSUM62, "entropia da posição": lambda g: g.entropia}
for (m, gene), g in d.groupby(["modelo", "gene"], sort=False):
    y = (g.classe == "R").astype(int).values
    for fn, f in feats.items():
        if fn != "-LLR (ESM-2)" and m != "ESM-2 150M":
            continue
        s = f(g).values; a = auc(y, s); lo, hi = boot(y, s)
        rows.append(dict(modelo=m if fn.startswith("-LLR") else "—", gene=gene, medida=fn, nR=int(y.sum()), nS=int((1 - y).sum()), AUROC=a, IC_lo=lo, IC_hi=hi,
                         p_MW=stats.mannwhitneyu(s[y == 1], s[y == 0]).pvalue))
# agrupado por mecanismo
mech = {"perda de função (pncA)": ["pncA"], "alvo do fármaco (rpoB, gyrA, gyrB, embB)": ["rpoB", "gyrA", "gyrB", "embB"]}
for m in d.modelo.unique():
    for k, gl in mech.items():
        g = d[(d.modelo == m) & d.gene.isin(gl)]
        y = (g.classe == "R").astype(int).values; s = (-g.LLR).values
        lo, hi = boot(y, s)
        rows.append(dict(modelo=m, gene=k, medida="-LLR (ESM-2)", nR=int(y.sum()), nS=int((1 - y).sum()), AUROC=auc(y, s), IC_lo=lo, IC_hi=hi, p_MW=stats.mannwhitneyu(s[y == 1], s[y == 0]).pvalue))
r = pd.DataFrame(rows); r.to_csv(ROOT / "results/who_auroc.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 200); print(r.round(3).to_string())

# figura 1: floresta de AUROC (-LLR) por gene
sel = r[(r.medida == "-LLR (ESM-2)")]
genes = ["pncA", "rpoB", "gyrA", "gyrB", "embB"]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [1.2, 1]})
for j, (m, c) in enumerate((("ESM-2 8M", "#9ecae1"), ("ESM-2 35M", "#4292c6"), ("ESM-2 150M", "#08519c"))):
    for i, g in enumerate(genes):
        x = sel[(sel.modelo == m) & (sel.gene == g)].iloc[0]
        ax[0].errorbar(x.AUROC, i + (j - 1) * .22, xerr=[[x.AUROC - x.IC_lo], [x.IC_hi - x.AUROC]], fmt="o", color=c, label=m if i == 0 else None, capsize=2, ms=5)
ax[0].axvline(.5, color="k", ls=":"); ax[0].set_yticks(range(len(genes))); ax[0].set_yticklabels([f"{g} (R {int(sel[sel.gene==g].nR.iloc[0])} / S {int(sel[sel.gene==g].nS.iloc[0])})" for g in genes], fontsize=8)
ax[0].set_xlabel("AUROC de −LLR para resistente vs sensível (IC 95 % por bootstrap)\n> 0,5: a resistência pontua como mais deletéria"); ax[0].legend(fontsize=7, frameon=False, loc="lower left"); ax[0].invert_yaxis()
g = d[d.modelo == "ESM-2 150M"]
for i, gene in enumerate(genes):
    for k, (cl, c) in enumerate((("R", "#d94801"), ("S", "#2b7a4b"))):
        v = g[(g.gene == gene) & (g.classe == cl)].LLR
        ax[1].scatter(v, np.full(len(v), i + (k - .5) * .3) + rng.uniform(-.06, .06, len(v)), s=10, c=c, alpha=.6, label={"R": "resistente (grau 1/2)", "S": "sensível (grau 4/5)"}[cl] if i == 0 else None)
ax[1].set_yticks(range(len(genes))); ax[1].set_yticklabels(genes); ax[1].invert_yaxis(); ax[1].set_xlabel("LLR masked (ESM-2 150M)"); ax[1].legend(fontsize=7, frameon=False)
plt.tight_layout(); plt.savefig(ROOT / "figures/fig3_oms_auroc.png", dpi=200); plt.close()
