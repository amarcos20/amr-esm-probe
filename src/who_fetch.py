"""Sequências UniProt de H37Rv para os genes do benchmark e verificação do resíduo selvagem (com deslocamento por gene)."""
import json, urllib.request, urllib.parse
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
d = pd.read_csv(ROOT / "data/who/missense_all.tsv", sep="\t").dropna(subset=["classe"])
n = d.groupby(["gene", "classe"]).size().unstack(fill_value=0)
genes = list(n[(n.get("R", 0) >= 5) & (n.get("S", 0) >= 5)].index)
fixed = {"rpoB": "P9WGY9", "gyrA": "P9WG47", "embB": "P9WNL7"}       # já conferidos no painel inicial
seqs = {}
for g in genes:
    if g in fixed:
        u = f"https://rest.uniprot.org/uniprotkb/{fixed[g]}.fasta"
    else:
        q = urllib.parse.quote(f"gene_exact:{g} AND organism_id:83332 AND reviewed:true")
        u = f"https://rest.uniprot.org/uniprotkb/stream?query={q}&format=fasta"
    txt = urllib.request.urlopen(u, timeout=30).read().decode()
    recs = [r for r in txt.split(">") if r.strip()]
    head, *body = recs[0].splitlines()
    seqs[g] = {"header": ">" + head, "seq": "".join(body)}
    print(g, head[:70], len(seqs[g]["seq"]), "| registos:", len(recs))
rows = []
for g, s in seqs.items():
    sub = d[d.gene == g]
    best = max(range(-12, 13), key=lambda off: sum(1 for p, w in zip(sub.pos, sub.wt) if 0 < p + off <= len(s["seq"]) and s["seq"][p + off - 1] == w))
    ok = sum(1 for p, w in zip(sub.pos, sub.wt) if 0 < p + best <= len(s["seq"]) and s["seq"][p + best - 1] == w)
    ok0 = sum(1 for p, w in zip(sub.pos, sub.wt) if p <= len(s["seq"]) and s["seq"][p - 1] == w)
    rows.append(dict(gene=g, n=len(sub), compativeis_sem_deslocamento=ok0, deslocamento=best, compativeis_com_deslocamento=ok))
chk = pd.DataFrame(rows); print(chk.to_string())
chk.to_csv(ROOT / "data/who/verificacao_numeracao.tsv", sep="\t", index=False)
json.dump(seqs, open(ROOT / "data/who/sequences.json", "w"), indent=1)
off = dict(zip(chk.gene, chk.deslocamento))
d["pos_uniprot"] = d.apply(lambda r: r.pos + off[r.gene] if r.gene in off else None, axis=1)
d = d[d.gene.isin(off)]
d = d[[s["seq"][int(p) - 1] == w if 0 < p <= len(s["seq"]) else False for p, w, s in zip(d.pos_uniprot, d.wt, (seqs[g] for g in d.gene))]]
d.to_csv(ROOT / "data/who/benchmark.tsv", sep="\t", index=False)
print(len(d), "variantes verificadas"); print(d.groupby(["gene", "classe"]).size().unstack(fill_value=0))
