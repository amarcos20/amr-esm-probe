"""Baseline de conservação independente dos modelos: homólogos de outras micobactérias (UniProt), alinhados
par a par com a proteína H37Rv (alinhamento em estrela), e scores por coluna.

Para cada variante (gene, pos UniProt, wt, mut):
  cons_entropia : entropia de Shannon da coluna (menor = mais conservada) -> sinal só de posição
  cons_llr      : log f(mut) - log f(wt) com pseudocontagem -> sinal ao nível do alelo (tipo PSSM)
Filtros: exclui o complexo M. tuberculosis (taxon 77643); só homólogos com 35-98 % de identidade e comprimento
entre 0,8 e 1,25 do de H37Rv; sequências idênticas contam uma vez; pesos de Henikoff por coluna.
Saídas: data/conservation/<gene>.tsv (cache dos homólogos do UniProt; se existir, não há acesso à rede), results/conservacao_scores.tsv, results/conservacao_cobertura.tsv
"""
from pathlib import Path
import json, math, urllib.request, urllib.parse
import numpy as np, pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/conservation"; OUT.mkdir(exist_ok=True)
GENES = ["pncA", "rpoB", "gyrA", "gyrB", "embB"]
AA = "ACDEFGHIKLMNPQRSTVWY"
seqs = json.load(open(ROOT / "data/who/sequences.json"))


def ref_seq(g):
    v = seqs[g]
    return v["seq"] if "seq" in v else v["sequence"]


def fetch(gene):
    f = OUT / f"{gene}.tsv"
    if f.exists():
        return pd.read_csv(f, sep="\t")
    q = f"gene_exact:{gene} AND taxonomy_id:1763 NOT taxonomy_id:77643"
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(
        {"query": q, "format": "tsv", "fields": "accession,organism_name,length,sequence", "size": 500})
    with urllib.request.urlopen(url, timeout=60) as r:
        txt = r.read().decode()
    f.write_text(txt)
    return pd.read_csv(f, sep="\t")


al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"
al.target_end_gap_score = 0; al.query_end_gap_score = 0       # extremidades livres (fragmentos)


def column_map(ref, hom):
    """Para cada posição da referência (0-based) devolve o resíduo alinhado do homólogo ('-' se lacuna) e a identidade."""
    a = al.align(ref, hom)[0]
    col = ["-"] * len(ref); ident = 0; aligned = 0
    for (rs, re_), (hs, he) in zip(*a.aligned):
        for i, j in zip(range(rs, re_), range(hs, he)):
            col[i] = hom[j]; aligned += 1; ident += ref[i] == hom[j]
    return col, ident / max(aligned, 1)


rows, cov = [], []
bm = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
bm["pos"] = bm.pos_uniprot.astype(int)
bm = bm.drop_duplicates(["gene", "pos", "wt", "mut"])
for gene in GENES:
    ref = ref_seq(gene)
    df = fetch(gene)
    kept = {}
    for _, r in df.iterrows():
        s = str(r["Sequence"])
        if not (0.8 <= len(s) / len(ref) <= 1.25) or s in kept:
            continue
        col, idn = column_map(ref, s)
        if 0.35 <= idn <= 0.98:
            kept[s] = col
    cols = np.array(list(kept.values())) if kept else np.empty((0, len(ref)), dtype="<U1")
    n = len(cols)
    cov.append(dict(gene=gene, candidatos=len(df), homologos_usados=n, comprimento=len(ref)))
    # pesos de Henikoff por coluna e frequências com pseudocontagem
    for _, v in bm[bm.gene == gene].iterrows():
        p = v.pos - 1
        assert ref[p] == v.wt, (gene, v.pos, ref[p], v.wt)
        col = np.concatenate([["" + ref[p]], cols[:, p]]) if n else np.array([ref[p]])   # inclui H37Rv
        res = [c for c in col if c in AA]
        k = len(set(res)); w = {}
        for c in res:
            w[c] = w.get(c, 0) + 1.0 / (k * res.count(c))
        tot = sum(w.values()); neff = len(res)
        pc = 1.0 + 0.1 * neff                      # pseudocontagem total
        f = {a: (w.get(a, 0) / tot * neff + pc / 20) / (neff + pc) for a in AA}
        ent = -sum(x * math.log(x) for x in f.values())
        rows.append(dict(gene=gene, pos=v.pos, wt=v.wt, mut=v.mut, n_seq=len(res), cons_entropia=ent,
                         cons_llr=math.log(f[v.mut]) - math.log(f[v.wt])))
pd.DataFrame(rows).to_csv(ROOT / "results/conservacao_scores.tsv", sep="\t", index=False, float_format="%.4f")
cv = pd.DataFrame(cov); cv.to_csv(ROOT / "results/conservacao_cobertura.tsv", sep="\t", index=False)
print(cv.to_string(index=False)); print(pd.DataFrame(rows).groupby("gene").n_seq.describe().round(1))
