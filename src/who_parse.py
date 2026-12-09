"""Extrai do Anexo C do catálogo da OMS (3.ª edição) as variantes missense com grau de confiança."""
import re
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AA3 = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L", Lys="K", Met="M",
           Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V")
d = pd.read_excel(ROOT / "data/who/who3_annexC.xlsx", sheet_name="Simplified_Graded_Mutation_List")
d = d.rename(columns={"FINAL CONFIDENCE GRADING": "grau"})
m = d.variant.str.extract(r"^([^_]+)_p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
d = d.assign(gene=m[0], wt=m[1].map(AA3), pos=pd.to_numeric(m[2]), mut=m[3].map(AA3)).dropna(subset=["gene", "wt", "pos", "mut"])
d["pos"] = d.pos.astype(int)
d["g"] = d.grau.str[0].astype(int)
d["classe"] = d.g.map({1: "R", 2: "R", 4: "S", 5: "S"})          # 3 = incerto, fica de fora
d["forte"] = d.g.isin([1, 5])
d.to_csv(ROOT / "data/who/missense_all.tsv", sep="\t", index=False)
c = d.dropna(subset=["classe"]).groupby(["gene", "classe"]).size().unstack(fill_value=0)
c = c[(c.get("R", 0) >= 5) & (c.get("S", 0) >= 5)]
print(len(d), "missense;", len(d.dropna(subset=["classe"])), "com grau 1/2/4/5")
print(c.sort_values("R", ascending=False).to_string())
