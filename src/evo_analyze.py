"""Evo 2 (ΔlogP nucleotídico) vs ESM-2 (LLR) no benchmark da OMS: AUROC por gene, com IC bootstrap."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
rng = np.random.default_rng(2026)
bm = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
bm = bm.drop_duplicates(["gene", "pos_uniprot", "wt", "mut"])
bm["pos"] = bm.pos_uniprot.astype(int)
bm = bm[["gene", "pos", "wt", "mut", "classe"]]

esm = pd.concat([pd.read_csv(ROOT / f, sep="\t") for f in ("results/who_scores.tsv", "results/who_scores_650M.tsv") if (ROOT / f).exists()])
esm = esm.drop_duplicates(["modelo", "gene", "pos", "wt", "mut"])
cols = {}
for m, g in esm.groupby("modelo"): cols[m] = g.set_index(["gene", "pos", "wt", "mut"]).LLR  # maior LLR = menos deletéria
tab = bm.set_index(["gene", "pos", "wt", "mut"])
for m, s in cols.items(): tab["-LLR " + m] = -s
for f in sorted((ROOT / "results").glob("evo_scores_*.tsv")):
    e = pd.read_csv(f, sep="\t").set_index(["gene", "pos", "wt", "mut"])
    tab["-dlogP " + f.stem.replace("evo_scores_", "Evo 2 ")] = -e.dlogp
tab = tab.reset_index()
tab["y"] = (tab.classe == "R").astype(int)
feats = [c for c in tab.columns if c.startswith("-")]


def auc(y, s):
    r = stats.rankdata(s); n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def boot(y, s, n=1000):
    i1, i0 = np.where(y == 1)[0], np.where(y == 0)[0]; v = []
    for _ in range(n):
        idx = np.r_[rng.choice(i1, len(i1)), rng.choice(i0, len(i0))]; v.append(auc(y[idx], s[idx]))
    return np.percentile(v, [2.5, 97.5])


rows = []
for gene, g in list(tab.groupby("gene")) + [("todos", tab)]:
    for f in feats:
        x = g.dropna(subset=[f]); y = x.y.values
        if y.sum() < 3 or (1 - y).sum() < 3: continue
        s = x[f].values; lo, hi = boot(y, s)
        rows.append(dict(gene=gene, medida=f.lstrip("-"), nR=int(y.sum()), nS=int((1 - y).sum()), AUROC=auc(y, s), IC_lo=lo, IC_hi=hi))
res = pd.DataFrame(rows); res.to_csv(ROOT / "results/evo_auroc.tsv", sep="\t", index=False, float_format="%.3f")
print(res.pivot(index="gene", columns="medida", values="AUROC").round(2).to_string())
tab.to_csv(ROOT / "results/evo_vs_esm_juncao.tsv", sep="\t", index=False, float_format="%.4f")

# correlação entre modelos
ev = [c for c in feats if "Evo" in c]; es = [c for c in feats if "150M" in c]
if ev and es:
    x = tab.dropna(subset=[ev[0], es[0]]); print("Spearman Evo vs ESM-150M:", round(stats.spearmanr(x[ev[0]], x[es[0]])[0], 2), "n =", len(x))

pv = res.pivot(index="gene", columns="medida", values="AUROC")
fig, ax = plt.subplots(figsize=(7.5, 3.6)); w = 0.8 / len(pv.columns)
for i, c in enumerate(pv.columns): ax.bar(np.arange(len(pv)) + i * w, pv[c], w, label=c)
ax.axhline(0.5, color="grey", lw=0.8, ls="--"); ax.set_xticks(np.arange(len(pv)) + 0.4 - w / 2); ax.set_xticklabels(pv.index)
ax.set_ylabel("AUROC (resistente vs sensível)"); ax.legend(fontsize=7, ncol=2, frameon=False); fig.tight_layout()
fig.savefig(ROOT / "figures/fig4_evo2_vs_esm.png", dpi=160)
