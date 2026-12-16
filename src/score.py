"""Pontuação zero-shot com ESM-2 (8M, 35M, 150M) das mutações de resistência a antibióticos.

Tudo por 'masked marginal' (a posição é mascarada e o modelo prevê o aminoácido a partir do contexto):
  - LLR = log p(mutante) - log p(selvagem);
  - percentil do alelo resistente entre os 19 alelos alternativos NA MESMA posição (1 = o mais provável);
  - restrição da posição: entropia da distribuição prevista, comparada com N_REF posições aleatórias do mesmo gene;
  - percentil no gene: fração das substituições nessas posições aleatórias com LLR inferior ao do alelo resistente.
Proteínas com mais de 1022 resíduos (limite do ESM-2) usam janelas de 1000 resíduos centradas na posição.
"""
import json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from pins import REVISIONS
from Bio.Align import substitution_matrices

ROOT = Path(__file__).resolve().parents[1]
torch.set_num_threads(4)
MODELS = {"ESM-2 8M": "facebook/esm2_t6_8M_UR50D", "ESM-2 35M": "facebook/esm2_t12_35M_UR50D", "ESM-2 150M": "facebook/esm2_t30_150M_UR50D"}
AA = list("ACDEFGHIKLMNPQRSTVWY")
WIN, N_REF, SEED = 1000, 40, 2026
REGIONS = {"P9WGY9": (430, 470), "P9WG47": (70, 110)}        # RRDR de rpoB e QRDR de gyrA (M. tuberculosis), para a figura 2
panel = pd.read_csv(ROOT / "data/panel_checked.tsv", sep="\t")
seqs = {k: v["seq"] for k, v in json.load(open(ROOT / "data/sequences.json")).items()}
B62 = substitution_matrices.load("BLOSUM62")


def window(L, pos0):
    if L <= 1022:
        return 0, L
    a = min(max(0, pos0 - WIN // 2), L - WIN)
    return a, a + WIN


@torch.no_grad()
def masked_logp(model, tok, seq, pos0):
    """log p(aa) para os 20 aminoácidos na posição mascarada (vetor de 20)."""
    a, b = window(len(seq), pos0)
    ids = tok(seq[a:b], return_tensors="pt")["input_ids"].clone()
    i = pos0 - a + 1
    ids[0, i] = tok.mask_token_id
    lp = torch.log_softmax(model(input_ids=ids).logits[0, i], -1)
    return np.array([lp[tok.convert_tokens_to_ids(x)].item() for x in AA])


def llr_and_entropy(lp, wt):
    p = np.exp(lp); p /= p.sum()
    return lp - lp[AA.index(wt)], float(-(p * np.log(p)).sum())


rows, region_out = [], {}
for mname, mid in MODELS.items():
    t0 = time.time()
    tok = AutoTokenizer.from_pretrained(mid, revision=REVISIONS.get(mid)); model = EsmForMaskedLM.from_pretrained(mid, revision=REVISIONS.get(mid)).eval()
    rng = np.random.default_rng(SEED)
    ref = {}
    for acc, s in seqs.items():
        panel_pos = set(panel[panel.uniprot == acc].pos.astype(int) - 1)
        cand = [i for i in range(len(s)) if i not in panel_pos]
        pos = sorted(rng.choice(cand, size=min(N_REF, len(cand)), replace=False))
        llrs, ents = [], []
        for p0 in pos:
            l, e = llr_and_entropy(masked_logp(model, tok, s, p0), s[p0])
            llrs.append(np.delete(l, AA.index(s[p0]))); ents.append(e)
        ref[acc] = (np.concatenate(llrs), np.array(ents))
    for _, r in panel.iterrows():
        s = seqs[r.uniprot]; p0 = int(r.pos) - 1
        l, ent = llr_and_entropy(masked_logp(model, tok, s, p0), r.wt)
        alts = {aa: l[AA.index(aa)] for aa in AA if aa != r.wt}
        order = sorted(alts, key=alts.get)
        b62 = {aa: B62[r.wt][aa] for aa in AA if aa != r.wt}
        vals = np.array(list(b62.values()))
        rows.append(dict(modelo=mname, organismo=r.organism, gene=r.gene, mutacao=f"{r.wt}{r.pos}{r.mut}", farmaco=r.drug,
                         LLR_masked=alts[r.mut], pct_dentro_posicao=order.index(r.mut) / (len(order) - 1),
                         pct_no_gene=float((ref[r.uniprot][0] < alts[r.mut]).mean()),
                         pct_posicao_restrita=float((ref[r.uniprot][1] > ent).mean()),   # fração das posições aleatórias menos restritas
                         BLOSUM62=b62[r.mut],
                         pct_dentro_posicao_BLOSUM=((vals < b62[r.mut]).sum() + 0.5 * ((vals == b62[r.mut]).sum() - 1)) / (len(vals) - 1)))
    if mname == "ESM-2 150M":
        for acc, (lo, hi) in REGIONS.items():
            region_out[acc] = np.array([llr_and_entropy(masked_logp(model, tok, seqs[acc], p - 1), seqs[acc][p - 1])[0] for p in range(lo, hi + 1)])
    print(mname, f"{time.time()-t0:.0f}s", file=sys.stderr)
df = pd.DataFrame(rows); df.to_csv(ROOT / "results/scores.tsv", sep="\t", index=False, float_format="%.4f")
np.savez_compressed(ROOT / "results/regioes_150M.npz", **region_out)
print(df.groupby("modelo")[["LLR_masked", "pct_dentro_posicao", "pct_no_gene", "pct_posicao_restrita", "pct_dentro_posicao_BLOSUM"]].mean().round(3))
