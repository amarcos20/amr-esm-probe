"""Controlos de posição e de estrutura no benchmark da OMS, e teste prospetivo (1.ª edição -> 3.ª edição)."""
import json, urllib.request, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score
from Bio.PDB import PDBParser
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
ACC = {"rpoB": "P9WGY9", "pncA": "I6XD65", "gyrA": "P9WG47", "gyrB": "P9WG45", "embB": "P9WNL7"}
(ROOT / "data/afdb").mkdir(exist_ok=True)
# ---------------------------------------------------------------- estrutura (AlphaFold DB)
feat = {}
for g, acc in ACC.items():
    f = ROOT / f"data/afdb/{acc}.pdb"
    if not f.exists():
        url = json.load(urllib.request.urlopen(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}", timeout=30))[0]["pdbUrl"]
        urllib.request.urlretrieve(url, f)
    st = PDBParser(QUIET=True).get_structure(acc, f)
    res = [r for r in st[0]["A"] if "CA" in r]
    xyz = np.array([(r["CB"] if "CB" in r else r["CA"]).coord for r in res])
    dist = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    for i, r in enumerate(res):
        feat[(g, r.id[1])] = dict(plddt=r["CA"].bfactor, burial=int((dist[i] < 10).sum() - 1))
s = pd.DataFrame(feat).T.rename_axis(["gene", "pos"]).reset_index()
d = pd.read_csv(ROOT / "results/who_scores.tsv", sep="\t")
d = d[d.modelo == "ESM-2 150M"].merge(s, on=["gene", "pos"], how="left")
d = d.drop_duplicates(["gene", "pos", "wt", "mut"]).reset_index(drop=True)  # 403 variantes únicas (o catálogo repete variantes por fármaco)
d["y"] = (d.classe == "R").astype(int); d["grupo"] = d.gene + ":" + d.pos.astype(str)
d["neg_llr"] = -d.LLR

# ---------------------------------------------------------------- A. pares na mesma posição
rows = []
for (g, p), x in d.groupby(["gene", "pos"]):
    if x.y.nunique() == 2:
        rows.append(dict(gene=g, pos=p, nR=int(x.y.sum()), nS=int((1 - x.y).sum()), LLR_R=x[x.y == 1].LLR.mean(), LLR_S=x[x.y == 0].LLR.mean()))
pa = pd.DataFrame(rows); pa["dif"] = pa.LLR_R - pa.LLR_S
pa.to_csv(ROOT / "results/who_pares_mesma_posicao.tsv", sep="\t", index=False, float_format="%.3f")
w = stats.wilcoxon(pa.dif)
print(f"A. {len(pa)} posições com variantes R e S: dif média LLR(R)-LLR(S) = {pa.dif.mean():.2f}; R mais deletéria em {(pa.dif < 0).sum()}/{len(pa)}; Wilcoxon p = {w.pvalue:.3f}")

# ---------------------------------------------------------------- B. regressão logística com validação cruzada por posição
sets = {"só gene": [], "estrutura (pLDDT, burial)": ["plddt", "burial"], "entropia da posição": ["entropia"],
        "entropia + estrutura": ["entropia", "plddt", "burial"], "−LLR": ["neg_llr"], "−BLOSUM62": ["BLOSUM62"],
        "entropia + estrutura + −LLR": ["entropia", "plddt", "burial", "neg_llr"], "tudo + BLOSUM62": ["entropia", "plddt", "burial", "neg_llr", "BLOSUM62"]}
G = pd.get_dummies(d.gene).astype(float)
res = []
for name, cols in sets.items():
    X = pd.concat([G, d[cols]], axis=1).values
    aucs, macro = [], []
    for rep in range(20):
        perm = {g: i for i, g in enumerate(np.random.default_rng(rep).permutation(d.grupo.unique()))}
        gid = d.grupo.map(perm).values
        oof = np.zeros(len(d))
        for tr, te in GroupKFold(5).split(X, d.y, gid):
            m = make_pipeline(StandardScaler(), LogisticRegression(class_weight="balanced", C=1.0, max_iter=500)).fit(X[tr], d.y.values[tr])
            oof[te] = m.predict_proba(X[te])[:, 1]
        aucs.append(roc_auc_score(d.y, oof))
        macro.append(np.mean([roc_auc_score(x.y, oof[x.index]) for g, x in d.groupby("gene") if x.y.nunique() == 2 and g != "rpoB"]))
    res.append(dict(modelo_de_features=name, AUROC_agrupado=np.mean(aucs), sd=np.std(aucs), AUROC_medio_por_gene_sem_rpoB=np.mean(macro)))
r = pd.DataFrame(res); r.to_csv(ROOT / "results/who_controlo_posicao_estrutura.tsv", sep="\t", index=False, float_format="%.4f")
print("B."); print(r.round(3).to_string())

# ---------------------------------------------------------------- C. teste prospetivo
j = pd.read_csv(ROOT / "data/who/prospetivo_join.tsv", sep="\t").rename(columns={"pos": "pos_cat"})
# junta pelo identificador (gene, wt, pos catálogo, mut)
j["id"] = j.gene + "_" + j.wt + j.pos_cat.astype(str) + j.mut
sc = pd.read_csv(ROOT / "results/who_scores.tsv", sep="\t")
sc["id"] = sc.gene + "_" + sc.wt + sc.variant.str.extract(r"(\d+)")[0] + sc.mut
sc = sc.drop_duplicates(["modelo", "id"]).merge(j[["id", "g1"]], on="id", how="left")
sc["conhecida"] = sc.g1.isin([1, 2, 4, 5]); sc["nova"] = sc.g1.isna() | (sc.g1 == 3)
pro = []
for mname, x in sc.groupby("modelo", sort=False):
    for gene in ("pncA", "todos"):
        xx = x if gene == "todos" else x[x.gene == gene]
        t = xx[xx.nova]; k = xx[xx.conhecida]
        if t.classe.nunique() < 2: continue
        auc_t = roc_auc_score((t.classe == "R"), -t.LLR)
        # limiar escolhido só nas variantes já conhecidas em 2021 (Youden) e aplicado às novas
        ks = k.sort_values("LLR"); best, thr = -1, None
        for c in np.unique(k.LLR):
            pred = (k.LLR <= c); tpr = (pred & (k.classe == "R")).sum() / max(1, (k.classe == "R").sum()); fpr = (pred & (k.classe == "S")).sum() / max(1, (k.classe == "S").sum())
            if tpr - fpr > best: best, thr = tpr - fpr, c
        predt = t.LLR <= thr
        pro.append(dict(modelo=mname, genes=gene, n_nova_R=int((t.classe == "R").sum()), n_nova_S=int((t.classe == "S").sum()), AUROC_novas=auc_t, limiar_LLR=thr,
                        sensibilidade=(predt & (t.classe == "R")).sum() / (t.classe == "R").sum(), especificidade=((~predt) & (t.classe == "S")).sum() / (t.classe == "S").sum()))
pr = pd.DataFrame(pro); pr.to_csv(ROOT / "results/who_prospetivo.tsv", sep="\t", index=False, float_format="%.3f")
print("C."); print(pr.round(3).to_string())
