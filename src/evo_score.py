"""Evo 2 (API NVIDIA, forward/unembed): ΔlogP de cada variante missense do benchmark da OMS.

Para cada variante escolhe-se o codão do aminoácido mutante com menos alterações de nucleótido
relativamente ao codão selvagem (média se houver empate). Janela de WIN nt em orientação codificante,
centrada no codão; score = soma de log P(base | contexto) da sequência mutada menos a da referência.
Retoma de results/evo_cache.json; chave em .env (NVIDIA_API_KEY).
"""
import base64, io, itertools, json, os, sys, time, urllib.error, urllib.request
from pathlib import Path
import numpy as np, pandas as pd
from Bio.Data.CodonTable import unambiguous_dna_by_id

ROOT = Path(__file__).resolve().parents[1]
MODEL = sys.argv[1] if len(sys.argv) > 1 else "evo2-7b"
WIN = int(sys.argv[2]) if len(sys.argv) > 2 else 4096
CACHE = ROOT / f"results/evo_cache_{MODEL}_{WIN}.json"
if (ROOT / ".env").exists():
    for l in open(ROOT / ".env"):
        if l.startswith("NVIDIA_API_KEY="): os.environ["NVIDIA_API_KEY"] = l.strip().split("=", 1)[1]
codon_to_aa = unambiguous_dna_by_id[11].forward_table
genes = json.load(open(ROOT / "data/genomic/genes.json"))
cache = json.load(open(CACHE)) if CACHE.exists() else {}

def loglik(seq):
    if seq in cache: return cache[seq]
    if not os.environ.get("NVIDIA_API_KEY"):
        raise SystemExit("sequência fora da cache e sem NVIDIA_API_KEY: não é possível repetir o cálculo (modo replay)")
    body = json.dumps({"sequence": seq, "output_layers": ["unembed"]}).encode()
    for tent in range(8):
        try:
            req = urllib.request.Request(f"https://health.api.nvidia.com/v1/biology/arc/{MODEL}/forward", body,
                                         {"Authorization": "Bearer " + os.environ["NVIDIA_API_KEY"], "Content-Type": "application/json"})
            j = json.load(urllib.request.urlopen(req, timeout=300)); break
        except urllib.error.HTTPError as e:
            if e.code in (429, 502, 503, 504): time.sleep(5 * (tent + 1)); continue
            raise
        except Exception: time.sleep(5 * (tent + 1))
    else: raise RuntimeError("falhou")
    L = np.load(io.BytesIO(base64.b64decode(j["data"])))["unembed.output"][0]
    lg = L - np.logaddexp.reduce(L, axis=-1, keepdims=True)
    tok = np.frombuffer(seq.encode(), dtype=np.uint8)
    cache[seq] = float(lg[np.arange(len(tok) - 1), tok[1:]].sum())
    return cache[seq]

d = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
u = d.drop_duplicates(["gene", "pos_uniprot", "wt", "mut"])[["gene", "pos_uniprot", "wt", "mut"]].reset_index(drop=True)
rows = []; t0 = time.time()
for n, r in enumerate(u.itertuples()):
    G = genes[r.gene]; seq = G["seq"]; c0 = G["cds_start"] + (int(r.pos_uniprot) - 1) * 3
    wcod = seq[c0:c0 + 3]
    if codon_to_aa.get(wcod, "M" if int(r.pos_uniprot) == 1 else "?") != r.wt: print("wt não confere", r); continue
    cands = [c for c, a in codon_to_aa.items() if a == r.mut]
    dist = {c: sum(x != y for x, y in zip(c, wcod)) for c in cands}; m = min(dist.values())
    best = [c for c in cands if dist[c] == m]
    a = max(0, min(c0 + 1 - WIN // 2, len(seq) - WIN)); b = a + WIN
    ref = seq[a:b]; ll_ref = loglik(ref); deltas = []
    for c in best:
        mut = seq[:c0] + c + seq[c0 + 3:]
        deltas.append(loglik(mut[a:b]) - ll_ref)
    rows.append(dict(gene=r.gene, pos=int(r.pos_uniprot), wt=r.wt, mut=r.mut, dnt=m, n_codoes=len(best), dlogp=float(np.mean(deltas))))
    if n % 20 == 0:
        json.dump(cache, open(CACHE, "w")); print(n, len(u), f"{time.time()-t0:.0f}s", file=sys.stderr)
json.dump(cache, open(CACHE, "w"))
pd.DataFrame(rows).to_csv(ROOT / f"results/evo_scores_{MODEL}.tsv", sep="\t", index=False, float_format="%.4f")
