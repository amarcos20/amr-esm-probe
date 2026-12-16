"""ESM-2 masked marginals para as variantes do benchmark da OMS (uma passagem por posição distinta)."""
import json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from pins import REVISIONS
from Bio.Align import substitution_matrices

ROOT = Path(__file__).resolve().parents[1]
torch.set_num_threads(8)
MODELS = {"ESM-2 8M": "facebook/esm2_t6_8M_UR50D", "ESM-2 35M": "facebook/esm2_t12_35M_UR50D", "ESM-2 150M": "facebook/esm2_t30_150M_UR50D"}
import os
if os.environ.get("ESM_EXTRA"):  # ex.: ESM_EXTRA=650M -> só este modelo, ficheiro separado
    MODELS = {"ESM-2 650M": "facebook/esm2_t33_650M_UR50D"}
OUTFILE = "results/who_scores_650M.tsv" if os.environ.get("ESM_EXTRA") else "results/who_scores.tsv"
AA = list("ACDEFGHIKLMNPQRSTVWY"); WIN = 1000
d = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
seqs = {g: v["seq"] for g, v in json.load(open(ROOT / "data/who/sequences.json")).items()}
B62 = substitution_matrices.load("BLOSUM62")
out = []
for mname, mid in MODELS.items():
    t0 = time.time(); tok = AutoTokenizer.from_pretrained(mid, revision=REVISIONS.get(mid)); model = EsmForMaskedLM.from_pretrained(mid, revision=REVISIONS.get(mid)).eval()
    cache = {}
    for r in d.itertuples():
        key = (r.gene, int(r.pos_uniprot))
        if key not in cache:
            s = seqs[r.gene]; p0 = key[1] - 1; L = len(s)
            a, b = (0, L) if L <= 1022 else (min(max(0, p0 - WIN // 2), L - WIN), min(max(0, p0 - WIN // 2), L - WIN) + WIN)
            ids = tok(s[a:b], return_tensors="pt")["input_ids"].clone(); i = p0 - a + 1; ids[0, i] = tok.mask_token_id
            with torch.no_grad():
                lp = torch.log_softmax(model(input_ids=ids).logits[0, i], -1)
            lp = np.array([lp[tok.convert_tokens_to_ids(x)].item() for x in AA]); p = np.exp(lp); p /= p.sum()
            cache[key] = (lp, float(-(p * np.log(p)).sum()))
        lp, ent = cache[key]
        llr = lp[AA.index(r.mut)] - lp[AA.index(r.wt)]
        alts = [lp[AA.index(a_)] - lp[AA.index(r.wt)] for a_ in AA if a_ != r.wt]
        out.append(dict(modelo=mname, gene=r.gene, variant=r.variant, drug=r.drug, classe=r.classe, g=r.g, pos=int(r.pos_uniprot), wt=r.wt, mut=r.mut,
                        LLR=llr, pct_posicao=float((np.array(alts) < llr).mean()), entropia=ent, BLOSUM62=B62[r.wt][r.mut]))
    print(mname, f"{time.time()-t0:.0f}s", len(cache), "posições", file=sys.stderr)
pd.DataFrame(out).to_csv(ROOT / OUTFILE, sep="\t", index=False, float_format="%.4f")
