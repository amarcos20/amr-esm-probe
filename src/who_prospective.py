"""Teste prospetivo: variantes 'incerto' (grau 3) na 1.ª edição do catálogo (2021) que a 3.ª edição (2025) já classificou."""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[1]
AA3 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L", Lys="K", Met="M",
           Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V")
DRUG1 = {"rpoB": ["RIF"], "pncA": ["PZA"], "gyrA": ["LEV", "MXF"], "gyrB": ["LEV", "MXF"], "embB": ["EMB"]}
g1 = pd.read_excel(ROOT / "data/who/who1_supp.xlsx", sheet_name="Genome_indices")
g1 = g1[g1.gene_name.isin(DRUG1) & g1.ref_aa.notna() & g1.alt_aa.notna() & g1.codon_number.notna()].copy()
print(g1[["gene_name", "codon_number", "ref_aa", "alt_aa"]].head(3).to_string())
def conv(x):
    x = str(x); return AA3.get(x[:3].capitalize(), x if len(x) == 1 else None)
g1["wt"] = g1.ref_aa.map(conv); g1["mut"] = g1.alt_aa.map(conv); g1["pos"] = pd.to_numeric(g1.codon_number, errors="coerce")
g1 = g1.dropna(subset=["wt", "mut", "pos"]); g1["pos"] = g1.pos.astype(int)
def grade1(r):
    gs = [str(r[f"{d}_Conf_Grade"]) for d in DRUG1[r.gene_name]]
    nums = [int(x[0]) for x in gs if x[:1].isdigit()]
    return min(nums) if nums else None
g1["g1"] = g1.apply(grade1, axis=1)
g1 = g1.dropna(subset=["g1"]).groupby(["gene_name", "wt", "pos", "mut"], as_index=False).g1.min().rename(columns={"gene_name": "gene"})
b = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
b = b.groupby(["gene", "wt", "pos", "mut"], as_index=False).agg(classe=("classe", lambda s: "R" if (s == "R").any() else "S"), g3=("g", "min"))
j = b.merge(g1, on=["gene", "wt", "pos", "mut"], how="left")
print(j.groupby(["gene", "g1"], dropna=False).size().unstack(fill_value=0))
j.to_csv(ROOT / "data/who/prospetivo_join.tsv", sep="\t", index=False)
