"""Sequência genómica H37Rv (NC_000962.3) de cada gene, com flancos, verificada contra a proteína UniProt por tradução."""
import json, urllib.request
from pathlib import Path
from Bio.Seq import Seq
ROOT = Path(__file__).resolve().parents[1]
# coordenadas (1-based, genoma H37Rv) e cadeia; confirmadas abaixo por tradução
GENES = {"pncA": (2288681, 2289241, "-"), "rpoB": (759789, 763325, "+"), "gyrA": (7302, 9818, "+"),
         "gyrB": (5240, 7267, "+"), "embB": (4246514, 4249810, "+")}
FLANK = 2000
prot = {g: v["seq"] for g, v in json.load(open(ROOT / "data/who/sequences.json")).items()}
out = {}
for g, (a, b, st) in GENES.items():
    s, e = a - FLANK, b + FLANK
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000962.3&rettype=fasta&seq_start={s}&seq_stop={e}&strand={1 if st=='+' else 2}"
    fa = urllib.request.urlopen(url, timeout=60).read().decode().split("\n", 1)[1].replace("\n", "")
    # em orientação codificante: se '-', o fragmento começa no flanco 3' (coord. e)
    up = FLANK
    cds = fa[up:up + (b - a + 1)]
    tr = str(Seq(cds).translate())
    ok = ("M" + tr[1:]).rstrip("*") == prot[g]  # GTG/TTG iniciais traduzem-se como M
    print(g, len(cds), "tradução igual à UniProt:", ok, "" if ok else (tr[:30], prot[g][:30]))
    out[g] = dict(seq=fa, cds_start=up, cds_len=len(cds), strand=st, traducao_ok=ok)
json.dump(out, open(ROOT / "data/genomic/genes.json", "w"))
