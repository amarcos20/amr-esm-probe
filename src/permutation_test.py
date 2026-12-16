"""Teste de permutação por posição: um modelo é melhor do que a baseline de posição (entropia ESM-2 650M)?

H0: o score do modelo e o da baseline são igualmente informativos sobre a classe. Sob H0 os dois scores são
trocáveis dentro de cada posição. Em cada permutação, cada posição (cluster) troca os dois scores com prob. 1/2
e recalcula-se a diferença de AUROC estratificado por gene. Trocar por posição (e não por variante) respeita a
correlação entre variantes da mesma posição. Os scores são convertidos em ranks percentuais dentro de cada gene,
para as duas escalas serem comparáveis.
Correção para comparações múltiplas: Holm sobre os 5 modelos (por conjunto de genes).
Saída: results/preprint_permutacao.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
P = 10000
rng = np.random.default_rng(2027)
KEY = ["gene", "pos", "wt", "mut"]

bm = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
bm["pos"] = bm.pos_uniprot.astype(int)
bm = bm.drop_duplicates(KEY)[KEY + ["classe"]].set_index(KEY)
esm = pd.concat([pd.read_csv(ROOT / f, sep="\t") for f in ("results/who_scores.tsv", "results/who_scores_650M.tsv")])
esm = esm.drop_duplicates(["modelo", *KEY])
tab = bm.copy()
for m, g in esm.groupby("modelo"):
    g = g.set_index(KEY)
    tab["ESM-2 " + m.split()[-1]] = -g.LLR
    if m.endswith("650M"):
        tab["base"] = -g.entropia
tab["Evo 2 7B"] = -pd.read_csv(ROOT / "results/evo_scores_evo2-7b.tsv", sep="\t").set_index(KEY).dlogp
tab["Evo 2 40B"] = -pd.read_csv(ROOT / "results/evo_scores_evo2-40b.tsv", sep="\t").set_index(KEY).dlogp
tab = tab.reset_index()
tab["y"] = (tab.classe == "R").astype(int)
MODELS = ["ESM-2 8M", "ESM-2 35M", "ESM-2 150M", "ESM-2 650M", "Evo 2 7B", "Evo 2 40B"]
SCOPES = {"5 genes": ["pncA", "rpoB", "gyrA", "gyrB", "embB"], "sem rpoB": ["pncA", "gyrA", "gyrB", "embB"], "só pncA": ["pncA"]}


def prep(genes, m):
    """Por gene: ranks percentuais de modelo e baseline, rótulos, e índice de cluster (posição)."""
    out = []
    for gname in genes:
        g = tab[tab.gene == gname]
        y = g.y.values
        if y.sum() == 0 or y.sum() == len(y):
            continue
        a = stats.rankdata(g[m].values) / len(g); b = stats.rankdata(g["base"].values) / len(g)
        _, cl = np.unique(g.pos.values, return_inverse=True)
        out.append((y, a, b, cl))
    return out


def auc(y, s):
    r = stats.rankdata(s); n1 = y.sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def stat(parts, swap=None):
    num = den = 0.0
    for i, (y, a, b, cl) in enumerate(parts):
        if swap is not None:
            f = swap[i][cl]; a2 = np.where(f, b, a); b2 = np.where(f, a, b)
        else:
            a2, b2 = a, b
        w = y.sum() * (len(y) - y.sum())
        num += (auc(y, a2) - auc(y, b2)) * w; den += w
    return num / den


rows = []
for scope, genes in SCOPES.items():
    res = []
    for m in MODELS:
        parts = prep(genes, m)
        obs = stat(parts)
        null = np.array([stat(parts, [rng.random(cl.max() + 1) < 0.5 for (_, _, _, cl) in parts]) for _ in range(P)])
        p = (1 + (np.abs(null) >= abs(obs) - 1e-12).sum()) / (P + 1)
        res.append([scope, m, obs, p])
    # Holm sobre os 6 modelos
    order = np.argsort([r[3] for r in res]); k = len(res); run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (k - rank) * res[i][3])); res[i].append(run)
    rows += res
df = pd.DataFrame(rows, columns=["conjunto", "modelo", "dif_AUROC_vs_baseline", "p_permutacao", "p_Holm"])
df.to_csv(ROOT / "results/preprint_permutacao.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 200)
print(df.round(3).to_string(index=False))
