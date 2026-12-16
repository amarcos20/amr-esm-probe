"""Análise final para o manuscrito: tudo sobre as 403 variantes únicas, com bootstrap por posição.

Porquê este script (e não só who_analyze/evo_analyze):
  1. As variantes de uma mesma posição não são independentes; o bootstrap por variante subestima a incerteza.
     Aqui reamostram-se posições (cluster bootstrap) dentro de cada gene.
  2. Um AUROC agrupado entre genes mede sobretudo o equilíbrio de classes de cada gene. A medida estratificada
     (pares concordantes só dentro do mesmo gene) elimina esse efeito.
  3. A pergunta do manuscrito é se o modelo acrescenta algo à posição. A comparação é feita com a entropia da
     previsão mascarada (feature só de posição) e com um teste pareado, por posição.
Saídas: results/preprint_auroc_cluster.tsv, preprint_estratificado.tsv, preprint_vs_entropia.tsv, preprint_mesma_posicao.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
B = 2000
rng = np.random.default_rng(2026)
KEY = ["gene", "pos", "wt", "mut"]

bm = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
bm["pos"] = bm.pos_uniprot.astype(int)
bm = bm.drop_duplicates(KEY)[KEY + ["classe"]].set_index(KEY)
assert len(bm) == 403, len(bm)

esm = pd.concat([pd.read_csv(ROOT / f, sep="\t") for f in ("results/who_scores.tsv", "results/who_scores_650M.tsv")])
esm = esm.drop_duplicates(["modelo", *KEY])
tab = bm.copy()
for m, g in esm.groupby("modelo"):
    g = g.set_index(KEY)
    tab["ESM-2 " + m.split()[-1]] = -g.LLR            # maior = mais deletéria
    if m.endswith("650M"):
        tab["entropia 650M"] = -g.entropia            # menos entropia = posição mais restrita = mais "resistente"
evo = pd.read_csv(ROOT / "results/evo_scores_evo2-7b.tsv", sep="\t").set_index(KEY)
tab["Evo 2 7B"] = -evo.dlogp
tab["Evo 2 40B"] = -pd.read_csv(ROOT / "results/evo_scores_evo2-40b.tsv", sep="\t").set_index(KEY).dlogp
tab = tab.reset_index()
tab["y"] = (tab.classe == "R").astype(int)
tab["grupo"] = tab.gene + ":" + tab.pos.astype(str)
MODELS = ["ESM-2 8M", "ESM-2 35M", "ESM-2 150M", "ESM-2 650M", "Evo 2 7B", "Evo 2 40B"]
assert tab[MODELS + ["entropia 650M"]].notna().all().all()
GENES = ["pncA", "rpoB", "gyrA", "gyrB", "embB"]


def auc(y, s):
    r = stats.rankdata(s); n1 = y.sum(); n0 = len(y) - n1
    return np.nan if n1 == 0 or n0 == 0 else (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def cluster_idx(df):
    """Um bootstrap por posição: devolve os índices (posicionais) de uma amostra de posições com reposição."""
    groups = [np.where(df.pos.values == p)[0] for p in np.unique(df.pos.values)]
    pick = rng.integers(0, len(groups), len(groups))
    return np.concatenate([groups[i] for i in pick])


def boot_stat(df, fn):
    out = []
    for _ in range(B):
        d = df.iloc[cluster_idx(df)]
        v = fn(d)
        if not np.isnan(v): out.append(v)
    return np.percentile(out, [2.5, 97.5]), len(out)


# --- 1. AUROC por gene, bootstrap por posição, tudo em unique variants
rows = []
for gene in GENES:
    g = tab[tab.gene == gene].reset_index(drop=True)
    for m in MODELS + ["entropia 650M"]:
        (lo, hi), n_ok = boot_stat(g, lambda d, m=m: auc(d.y.values, d[m].values))
        rows.append(dict(gene=gene, medida=m, nR=int(g.y.sum()), nS=int((1 - g.y).sum()), posicoes=g.pos.nunique(),
                         AUROC=auc(g.y.values, g[m].values), IC_lo=lo, IC_hi=hi))
r1 = pd.DataFrame(rows)
r1.to_csv(ROOT / "results/preprint_auroc_cluster.tsv", sep="\t", index=False, float_format="%.3f")

# --- 2. AUROC estratificado por gene (só pares dentro do mesmo gene)
def strat(d, m):
    conc = tot = 0.0
    for _, g in d.groupby("gene"):
        y = g.y.values; s = g[m].values
        if y.sum() == 0 or y.sum() == len(y): continue
        a = auc(y, s); w = y.sum() * (len(y) - y.sum()); conc += a * w; tot += w
    return conc / tot if tot else np.nan


def strat_boot(d, m):
    # bootstrap por posição dentro de cada gene
    parts = []
    for _, g in d.groupby("gene"):
        g = g.reset_index(drop=True); parts.append(g.iloc[cluster_idx(g)])
    return strat(pd.concat(parts), m)


rows = []
for m in MODELS + ["entropia 650M"]:
    vals = [strat_boot(tab, m) for _ in range(B)]
    rows.append(dict(medida=m, AUROC_estratificado=strat(tab, m), IC_lo=np.percentile(vals, 2.5), IC_hi=np.percentile(vals, 97.5)))
r2 = pd.DataFrame(rows)
r2.to_csv(ROOT / "results/preprint_estratificado.tsv", sep="\t", index=False, float_format="%.3f")

# --- 3. O modelo acrescenta algo à posição? diferença pareada AUROC(modelo) - AUROC(entropia), por posição
rows = []
for m in MODELS:
    for scope, sub in [("estratificado (5 genes)", tab), ("estratificado sem rpoB", tab[tab.gene != "rpoB"]), ("só pncA", tab[tab.gene == "pncA"])]:
        f = (lambda d, m=m: strat(d, m) - strat(d, "entropia 650M"))
        obs = f(sub)
        vals = []
        for _ in range(B):
            parts = []
            for _, g in sub.groupby("gene"):
                g = g.reset_index(drop=True); parts.append(g.iloc[cluster_idx(g)])
            vals.append(f(pd.concat(parts)))
        vals = np.array(vals)
        rows.append(dict(modelo=m, conjunto=scope, dif_AUROC=obs, IC_lo=np.percentile(vals, 2.5), IC_hi=np.percentile(vals, 97.5),
                         p_bootstrap_bilateral=min(1.0, 2 * min((vals <= 0).mean(), (vals >= 0).mean()))))
r3 = pd.DataFrame(rows)
r3.to_csv(ROOT / "results/preprint_vs_entropia.tsv", sep="\t", index=False, float_format="%.3f")

# --- 4. Mesma posição: o alelo resistente é mais deletério que o sensível na mesma posição?
rows = []
for m in MODELS:
    d = []
    for (g, p), x in tab.groupby(["gene", "pos"]):
        if x.y.nunique() == 2:
            d.append(x[x.y == 1][m].mean() - x[x.y == 0][m].mean())   # >0: resistente mais deletério
    d = np.array(d)
    # teste do sinal exato (mais robusto que Wilcoxon com poucas posições e empates)
    k = int((d > 0).sum()); n = int((d != 0).sum())
    rows.append(dict(modelo=m, posicoes_com_R_e_S=len(d), R_mais_deletério=k, p_sinal=stats.binomtest(k, n, 0.5).pvalue, mediana_dif=np.median(d)))
r4 = pd.DataFrame(rows)
r4.to_csv(ROOT / "results/preprint_mesma_posicao.tsv", sep="\t", index=False, float_format="%.3f")

pd.set_option("display.width", 200)
print("1. por gene (bootstrap por posição)"); print(r1.pivot(index="gene", columns="medida", values="AUROC").round(2).loc[GENES].to_string())
print(r1[r1.medida.isin(["ESM-2 650M", "Evo 2 7B", "Evo 2 40B", "entropia 650M"])].round(2).to_string(index=False))
print("2. estratificado"); print(r2.round(3).to_string(index=False))
print("3. modelo - entropia"); print(r3.round(3).to_string(index=False))
print("4. mesma posição"); print(r4.round(3).to_string(index=False))
