"""Os modelos acrescentam algo a uma baseline de conservação independente (alinhamento de outras micobactérias)?

Usa results/conservacao_scores.tsv (src/conservation_scores.py). Mesmo desenho de preprint_analysis.py:
AUROC estratificado por gene, IC por bootstrap de posições, e teste de permutação por troca de scores por posição.
Saídas: results/conservacao_auroc.tsv, results/conservacao_vs_modelos.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
B, P = 2000, 5000
rng = np.random.default_rng(2028)
KEY = ["gene", "pos", "wt", "mut"]
GENES = ["pncA", "rpoB", "gyrA", "gyrB", "embB"]

bm = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
bm["pos"] = bm.pos_uniprot.astype(int)
tab = bm.drop_duplicates(KEY)[KEY + ["classe"]].set_index(KEY)
esm = pd.concat([pd.read_csv(ROOT / f, sep="\t") for f in ("results/who_scores.tsv", "results/who_scores_650M.tsv")])
esm = esm.drop_duplicates(["modelo", *KEY])
for m, g in esm.groupby("modelo"):
    g = g.set_index(KEY)
    tab["ESM-2 " + m.split()[-1]] = -g.LLR
    if m.endswith("650M"):
        tab["entropia ESM-2 650M"] = -g.entropia
tab["Evo 2 7B"] = -pd.read_csv(ROOT / "results/evo_scores_evo2-7b.tsv", sep="\t").set_index(KEY).dlogp
tab["Evo 2 40B"] = -pd.read_csv(ROOT / "results/evo_scores_evo2-40b.tsv", sep="\t").set_index(KEY).dlogp
cs = pd.read_csv(ROOT / "results/conservacao_scores.tsv", sep="\t").set_index(KEY)
tab["conservação: entropia"] = -cs.cons_entropia      # coluna conservada = mais "resistente"
tab["conservação: LLR alelo"] = -cs.cons_llr
tab = tab.reset_index(); tab["y"] = (tab.classe == "R").astype(int)
assert len(tab) == 403 and tab.notna().all().all()
MEAS = ["ESM-2 150M", "ESM-2 650M", "Evo 2 7B", "Evo 2 40B", "entropia ESM-2 650M", "conservação: entropia", "conservação: LLR alelo"]


def auc(y, s):
    r = stats.rankdata(s); n1 = y.sum(); n0 = len(y) - n1
    return np.nan if n1 == 0 or n0 == 0 else (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def strat(parts, a, b=None, swap=None):
    """AUROC estratificado de a (ou a - b). parts: lista de (DataFrame do gene, índice de cluster)."""
    num = den = 0.0
    for i, (g, cl) in enumerate(parts):
        y = g.y.values
        if y.sum() == 0 or y.sum() == len(y):
            continue
        w = y.sum() * (len(y) - y.sum())
        x1 = g[a].values; x2 = g[b].values if b else None
        if swap is not None and b:
            f = swap[i][cl]; x1, x2 = np.where(f, x2, x1), np.where(f, x1, x2)
        v = auc(y, x1) - (auc(y, x2) if b else 0.0)
        num += v * w; den += w
    return num / den


def make_parts(sub):
    out = []
    for gn in GENES:
        g = sub[sub.gene == gn].reset_index(drop=True)
        if len(g):
            # ranks percentuais por gene: escalas comparáveis para a troca
            for m in MEAS:
                g[m] = stats.rankdata(g[m]) / len(g)
            _, cl = np.unique(g.pos.values, return_inverse=True)
            out.append((g, cl))
    return out


def boot(parts, fn):
    vals = []
    for _ in range(B):
        sel = []
        for g, cl in parts:
            groups = [np.where(cl == c)[0] for c in range(cl.max() + 1)]
            idx = np.concatenate([groups[i] for i in rng.integers(0, len(groups), len(groups))])
            gg = g.iloc[idx].reset_index(drop=True)
            _, c2 = np.unique(gg.pos.values, return_inverse=True)   # só para manter o formato; a troca não é usada aqui
            sel.append((gg, c2))
        vals.append(fn(sel))
    return np.percentile(vals, [2.5, 97.5])


scopes = {"5 genes": tab, "sem rpoB": tab[tab.gene != "rpoB"], "só pncA": tab[tab.gene == "pncA"]}
r1 = []
for sc, sub in scopes.items():
    parts = make_parts(sub)
    for m in MEAS:
        lo, hi = boot(parts, lambda p, m=m: strat(p, m))
        r1.append(dict(conjunto=sc, medida=m, AUROC_estratificado=strat(parts, m), IC_lo=lo, IC_hi=hi))
pd.DataFrame(r1).to_csv(ROOT / "results/conservacao_auroc.tsv", sep="\t", index=False, float_format="%.3f")

r2 = []
for sc, sub in scopes.items():
    parts = make_parts(sub)
    for base in ["conservação: entropia", "conservação: LLR alelo"]:
        pv = {}
        for m in ["ESM-2 150M", "ESM-2 650M", "Evo 2 7B", "Evo 2 40B"]:
            obs = strat(parts, m, base)
            lo, hi = boot(parts, lambda p, m=m, base=base: strat(p, m, base))
            null = np.array([strat(parts, m, base, [rng.random(cl.max() + 1) < 0.5 for _, cl in parts]) for _ in range(P)])
            pv[m] = (obs, lo, hi, (1 + (np.abs(null) >= abs(obs) - 1e-12).sum()) / (P + 1))
        ps = sorted(pv, key=lambda k: pv[k][3]); run = 0.0
        for rank, m in enumerate(ps):
            run = max(run, min(1.0, (len(ps) - rank) * pv[m][3]))
            o, lo, hi, p = pv[m]
            r2.append(dict(conjunto=sc, baseline=base, modelo=m, dif_AUROC=o, IC_lo=lo, IC_hi=hi, p_permutacao=p, p_Holm=run))
d2 = pd.DataFrame(r2); d2.to_csv(ROOT / "results/conservacao_vs_modelos.tsv", sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 220)
print(pd.DataFrame(r1).round(3).to_string(index=False)); print(d2.round(3).to_string(index=False))
