"""Resume results/scores.tsv e desenha as figuras."""
from pathlib import Path
import json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
df = pd.read_csv(ROOT / "results/scores.tsv", sep="\t")
seqs = {k: v["seq"] for k, v in json.load(open(ROOT / "data/sequences.json")).items()}
panel = pd.read_csv(ROOT / "data/panel_checked.tsv", sep="\t")
AA = list("ACDEFGHIKLMNPQRSTVWY")

rows = []
for m, g in df.groupby("modelo", sort=False):
    w = stats.wilcoxon(g.pct_dentro_posicao - 0.5, alternative="greater")
    wb = stats.wilcoxon(g.pct_dentro_posicao_BLOSUM - 0.5, alternative="greater")
    rows.append(dict(modelo=m, n=len(g), pct_dentro_posicao_media=g.pct_dentro_posicao.mean(),
                     p_wilcoxon_gt_0_5=w.pvalue, top5_alelos=int((g.pct_dentro_posicao >= 14 / 18).sum()),
                     pct_posicao_restrita_media=g.pct_posicao_restrita.mean(), pct_no_gene_mediano=g.pct_no_gene.median(),
                     BLOSUM_pct_dentro_posicao_media=g.pct_dentro_posicao_BLOSUM.mean(), p_BLOSUM=wb.pvalue,
                     LLR_mediano=g.LLR_masked.median()))
s = pd.DataFrame(rows); s.to_csv(ROOT / "results/resumo.tsv", sep="\t", index=False, float_format="%.4f")
print(s.round(3).to_string())

# organismo
print(df.groupby(["modelo", "organismo"])["pct_dentro_posicao"].mean().unstack().round(3))

# Figura 1: percentil dentro da posição, por mutação e modelo
big = df[df.modelo == "ESM-2 150M"].sort_values("pct_dentro_posicao")
fig, ax = plt.subplots(1, 2, figsize=(10, 5.2), gridspec_kw={"width_ratios": [1.6, 1]})
y = np.arange(len(big)); lab = [f"{r.gene} {r.mutacao}" + (" (Mtb)" if r.organismo.startswith("M.") else " (Ec)") for r in big.itertuples()]
for m, col, mk in (("ESM-2 8M", "#9ecae1", "o"), ("ESM-2 35M", "#4292c6", "s"), ("ESM-2 150M", "#08519c", "D")):
    g = df[df.modelo == m].set_index(["gene", "mutacao", "organismo"]).loc[[(r.gene, r.mutacao, r.organismo) for r in big.itertuples()]]
    ax[0].scatter(g.pct_dentro_posicao, y, c=col, marker=mk, s=28, label=m, zorder=3)
b = df[df.modelo == "ESM-2 150M"].set_index(["gene", "mutacao", "organismo"]).loc[[(r.gene, r.mutacao, r.organismo) for r in big.itertuples()]]
ax[0].scatter(b.pct_dentro_posicao_BLOSUM, y, c="#d94801", marker="x", s=30, label="BLOSUM62", zorder=3)
ax[0].axvline(.5, color="k", ls=":", lw=.8); ax[0].set_yticks(y); ax[0].set_yticklabels(lab, fontsize=7); ax[0].set_ylim(-.7, len(y) - .3)
ax[0].set_xlabel("Posição do alelo de resistência entre os 19 alelos alternativos\n(0 = o menos provável, 1 = o mais provável para o modelo)"); ax[0].legend(fontsize=7, frameon=False, loc="lower right")
ax[0].grid(axis="x", alpha=.25)
ax[1].scatter(b.pct_posicao_restrita, b.pct_dentro_posicao, c=["#08519c" if o.startswith("M.") else "#d94801" for o in b.index.get_level_values(2)], s=34)
for (gene, mut, org), r in b.iterrows(): ax[1].annotate(f"{gene} {mut}", (r.pct_posicao_restrita, r.pct_dentro_posicao), fontsize=5.5, xytext=(2, 2), textcoords="offset points")
ax[1].set_xlabel("Restrição da posição\n(1 = mais restrita do que as 40 posições aleatórias do gene)", fontsize=8); ax[1].set_ylabel("Percentil do alelo de resistência na posição"); ax[1].set_title("ESM-2 150M (azul: M. tuberculosis; laranja: E. coli)", fontsize=8)
plt.tight_layout(); plt.savefig(ROOT / "figures/fig1_posicao.png", dpi=200); plt.close()

# Figura 2: mapa de saturação na região RRDR de rpoB (M. tuberculosis) e QRDR de gyrA (M. tuberculosis)
sat = np.load(ROOT / "results/regioes_150M.npz")
fig, axes = plt.subplots(2, 1, figsize=(9, 6))
for ax, (acc, lo, hi, name) in zip(axes, (("P9WGY9", 430, 470, "rpoB (M. tuberculosis), região RRDR"), ("P9WG47", 70, 110, "gyrA (M. tuberculosis), região QRDR"))):
    llr = sat[acc].T
    im = ax.imshow(llr, aspect="auto", cmap="RdBu", vmin=-8, vmax=8, extent=[lo - .5, hi + .5, 19.5, -.5])
    ax.set_yticks(range(20)); ax.set_yticklabels(AA, fontsize=6); ax.set_xticks(range(lo, hi + 1, 2)); ax.tick_params(axis="x", labelsize=6)
    for p in range(lo, hi + 1):
        ax.text(p, -1.2, seqs[acc][p - 1], ha="center", fontsize=6, color="k")
    for r in panel[(panel.uniprot == acc) & (panel.pos.between(lo, hi))].itertuples():
        ax.scatter(r.pos, AA.index(r.mut), marker="*", s=90, c="gold", edgecolor="k", zorder=4)
    ax.set_title(name, fontsize=8, pad=14)
    plt.colorbar(im, ax=ax, label="LLR masked (ESM-2 150M)", pad=.01)
plt.tight_layout(); plt.savefig(ROOT / "figures/fig2_saturacao.png", dpi=200); plt.close()
