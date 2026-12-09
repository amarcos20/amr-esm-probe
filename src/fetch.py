"""Descarrega as sequências UniProt do painel e confirma o resíduo selvagem de cada mutação."""
import csv, json, sys, urllib.request
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(ROOT / "data/panel.tsv"), delimiter="\t"))
seqs = {}
for acc in sorted({r["uniprot"] for r in rows}):
    with urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=30) as f:
        txt = f.read().decode()
    head, *body = txt.strip().splitlines()
    seqs[acc] = {"header": head, "seq": "".join(body)}
json.dump(seqs, open(ROOT / "data/sequences.json", "w"), indent=1)
ok, bad = [], []
for r in rows:
    s = seqs[r["uniprot"]]["seq"]; p = int(r["pos"])
    (ok if p <= len(s) and s[p - 1] == r["wt"] else bad).append(r)
with open(ROOT / "data/panel_checked.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]) + ["wt_found"], delimiter="\t"); w.writeheader()
    for r in ok: w.writerow({**r, "wt_found": r["wt"]})
for r in bad:
    s = seqs[r["uniprot"]]["seq"]; p = int(r["pos"])
    print("DESCARTADA (resíduo selvagem não confere):", r["gene"], r["wt"] + str(p) + r["mut"], "encontrado:", s[p - 1] if p <= len(s) else "fora", file=sys.stderr)
print(f"{len(ok)} mutações confirmadas, {len(bad)} descartadas; {len(seqs)} proteínas")
for a, d in seqs.items(): print(a, d["header"][:80], len(d["seq"]))
