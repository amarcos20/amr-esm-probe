"""Figuras do manuscrito além da Figura 2 (preprint_figures.py): desenho do estudo, distribuições, comparação com as
linhas de base, mesma posição e variantes prospetivas. Só lê results/*.tsv e data/who/benchmark.tsv; não recalcula
estatística (os números vêm das tabelas; onde se recalcula uma contagem, confere-se com a tabela).

Saídas: figures/m1_design.png, m3_distributions.png, m4_baselines.png, m5_same_position.png, m6_prospective.png
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
KEY = ["gene", "pos", "wt", "mut"]
GENES = ["pncA", "rpoB", "gyrA", "gyrB", "embB"]
COL = {"ESM-2 8M": "#e6e6e6", "ESM-2 35M": "#cfcfcf", "ESM-2 150M": "#b0b0b0", "ESM-2 650M": "#222222",
       "Evo 2 7B": "#777777", "Evo 2 40B": "#444444", "Position only": "#2b2b2b"}
RED, BLUE = "#000000", "#bdbdbd"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 9})

# ---- tabela por variante (igual a preprint_analysis.py)
bm = pd.read_csv(ROOT / "data/who/benchmark.tsv", sep="\t")
bm["pos"] = bm.pos_uniprot.astype(int)
bm = bm.drop_duplicates(KEY)[KEY + ["classe"]].set_index(KEY)
assert len(bm) == 403
esm = pd.concat([pd.read_csv(ROOT / f, sep="\t") for f in ("results/who_scores.tsv", "results/who_scores_650M.tsv")])
esm = esm.drop_duplicates(["modelo", *KEY])
tab = bm.copy()
for m, g in esm.groupby("modelo"):
    g = g.set_index(KEY)
    tab["ESM-2 " + m.split()[-1]] = -g.LLR
    if m.endswith("650M"):
        tab["entropy"] = g.entropia
for name, f in (("Evo 2 7B", "evo2-7b"), ("Evo 2 40B", "evo2-40b")):
    tab[name] = -pd.read_csv(ROOT / f"results/evo_scores_{f}.tsv", sep="\t").set_index(KEY).dlogp
tab = tab.reset_index()
tab["y"] = (tab.classe == "R").astype(int)
assert tab.y.sum() == 358 and (1 - tab.y).sum() == 45


def panel_label(ax, s):
    ax.set_title(s, loc="left", fontweight="bold", fontsize=9)


# ---------------------------------------------------------------- M1: desenho do estudo
fig, ax = plt.subplots(figsize=(10, 2.3))
ax.set_xlim(0, 100); ax.set_ylim(2, 28); ax.axis("off")
boxes = [
    ("WHO catalogue\n3rd edition (2025)", "Mutations of the M. tuberculosis\ncomplex graded by evidence", "#f2f2f2"),
    ("Labels", "Resistant: grade 1 or 2\nSusceptible: grade 4 or 5\nGrade 3 (uncertain): excluded", "#f2f2f2"),
    ("Benchmark", "403 unique missense variants\n358 resistant, 45 susceptible\npncA, rpoB, gyrA, gyrB, embB", "#f2f2f2"),
    ("Zero-shot scores", "ESM-2: 8M, 35M, 150M, 650M\nEvo 2: 7B, 40B\nno resistance labels used", "#f2f2f2"),
    ("Tests", "Baselines: position only,\nconservation (41-106 homologues)\nBootstrap and permutation tests,\nsame-position test,\n107 prospective variants", "#f2f2f2"),
]
w, gap = 16.8, 3.2
for i, (t, body, c) in enumerate(boxes):
    x = i * (w + gap) + 0.5
    ax.add_patch(FancyBboxPatch((x, 5), w, 20, boxstyle="round,pad=0.2,rounding_size=1.2", fc=c, ec="#666666", lw=0.8))
    ax.text(x + w / 2, 22, t, ha="center", va="center", fontweight="bold", fontsize=9)
    ax.text(x + w / 2, 13, body, ha="center", va="center", fontsize=6.8, linespacing=1.45)
    if i < len(boxes) - 1:
        ax.annotate("", xy=(x + w + gap - 0.2, 15), xytext=(x + w + 0.2, 15), arrowprops=dict(arrowstyle="-|>", color="#222222", lw=1.2))
fig.tight_layout(pad=0.3)
fig.savefig(FIG / "m1_design.png", dpi=220); plt.close(fig)

# ---------------------------------------------------------------- M3: distribuições por classe
fig, axs = plt.subplots(2, 5, figsize=(10, 4.4))
rng = np.random.default_rng(1)
rows = [("ESM-2 650M", "ESM-2 650M damage score\n(-LLR; higher = more damaging)"), ("entropy", "Position only: ESM-2 650M\nentropy at the position")]
for r, (col, ylab) in enumerate(rows):
    lo, hi = tab[col].min(), tab[col].max()
    pad = 0.05 * (hi - lo)
    for c, g in enumerate(GENES):
        ax = axs[r, c]; d = tab[tab.gene == g]
        for k, (cls, colr) in enumerate((("S", BLUE), ("R", RED))):
            v = d[d.classe == cls][col].values
            ax.scatter(k + rng.uniform(-0.18, 0.18, len(v)), v, s=9, color=colr, alpha=0.55, lw=0)
            ax.hlines(np.median(v), k - 0.3, k + 0.3, color="k", lw=1.6)
        ax.set_xlim(-0.6, 1.6); ax.set_ylim(lo - pad, hi + pad)
        ax.set_xticks([0, 1]); ax.set_xticklabels([f"S\n(n={int((d.y == 0).sum())})", f"R\n(n={int((d.y == 1).sum())})"], fontsize=7)
        if r == 0: ax.set_title(g, fontstyle="italic", fontsize=9)
        if c == 0: ax.set_ylabel(ylab, fontsize=7.5)
        else: ax.set_yticklabels([])
axs[0, 0].text(-0.28, 1.2, "a", transform=axs[0, 0].transAxes, fontweight="bold", fontsize=10)
axs[1, 0].text(-0.28, 1.12, "b", transform=axs[1, 0].transAxes, fontweight="bold", fontsize=10)
fig.tight_layout(); fig.savefig(FIG / "m3_distributions.png", dpi=220); plt.close(fig)

# ---------------------------------------------------------------- M4: diferença para as linhas de base
ve = pd.read_csv(ROOT / "results/preprint_vs_entropia.tsv", sep="\t")
ve = ve[ve.conjunto == "estratificado (5 genes)"].set_index("modelo")
pp = pd.read_csv(ROOT / "results/preprint_permutacao.tsv", sep="\t")
pp = pp[pp.conjunto == "5 genes"].set_index("modelo")
cv = pd.read_csv(ROOT / "results/conservacao_vs_modelos.tsv", sep="\t")
cv = cv[(cv.conjunto == "5 genes") & (cv.baseline == "conservação: entropia")].set_index("modelo")
order = ["ESM-2 8M", "ESM-2 35M", "ESM-2 150M", "ESM-2 650M", "Evo 2 7B", "Evo 2 40B"]
fig, axs = plt.subplots(1, 2, figsize=(10, 3.1), sharey=True)
for ax, df, title, hp in ((axs[0], ve, "a  Against the position-only baseline\n(ESM-2 650M entropy)", pp.p_Holm),
                          (axs[1], cv, "b  Against the conservation baseline\n(alignment entropy, 41-106 homologues)", cv.p_Holm)):
    yy = np.arange(len(order))[::-1]
    for y, m in zip(yy, order):
        if m not in df.index:
            ax.text(0.0, y, "not tested", ha="center", va="center", fontsize=7, color="#666666"); continue
        d = df.loc[m]
        sig = d.IC_lo > 0 or d.IC_hi < 0
        ax.errorbar(d.dif_AUROC, y, xerr=[[d.dif_AUROC - d.IC_lo], [d.IC_hi - d.dif_AUROC]], fmt="o", color=("#000000" if sig else "#000000"), ecolor=("#000000" if sig else "#666666"), capsize=2, ms=5)
        ax.text(0.40, y, f"Holm p = {hp[m]:.3f}", va="center", fontsize=7, color="#222222")
    ax.axvline(0, color="grey", lw=0.8, ls="--"); ax.set_xlim(-0.45, 0.62)
    ax.set_xlabel("Difference in gene-stratified AUROC\n(model minus baseline; 95% CI, bootstrap over positions)", fontsize=7.5)
    ax.set_title(title, loc="left", fontsize=8.5)
axs[0].set_yticks(np.arange(len(order))[::-1]); axs[0].set_yticklabels(order)
fig.tight_layout(); fig.savefig(FIG / "m4_baselines.png", dpi=220); plt.close(fig)

# ---------------------------------------------------------------- M5: mesma posição
r4 = pd.read_csv(ROOT / "results/preprint_mesma_posicao.tsv", sep="\t").set_index("modelo")
both = [(g, p) for (g, p), x in tab.groupby(["gene", "pos"]) if x.y.nunique() == 2]
assert len(both) == 13
fig, axs = plt.subplots(1, 3, figsize=(10, 3.6), sharey=True)
for ax, m in zip(axs, ["ESM-2 650M", "Evo 2 7B", "Evo 2 40B"]):
    k = 0
    for i, (g, p) in enumerate(both):
        x = tab[(tab.gene == g) & (tab.pos == p)]
        sc, rc = x[x.y == 0][m].mean(), x[x.y == 1][m].mean()
        k += rc > sc
        ax.plot([sc, rc], [i, i], color=(RED if rc > sc else "#bbbbbb"), lw=1.4, zorder=1)
        ax.scatter([sc], [i], color=BLUE, s=22, zorder=2, label="susceptible" if i == 0 else None)
        ax.scatter([rc], [i], color=RED, s=22, zorder=2, label="resistant" if i == 0 else None)
    assert k == r4.loc[m, "R_mais_deletério"], (m, k)
    ax.set_title(f"{m}: resistant more damaging in {k}/13\n(exact sign test p = {r4.loc[m, 'p_sinal']:.3f})", fontsize=8.5, loc="left")
    ax.set_xlabel("Damage score (higher = more damaging)")
    ax.invert_yaxis()
axs[0].set_yticks(range(13)); axs[0].set_yticklabels([f"{g} {p}" for g, p in both], fontsize=7.5, fontstyle="italic")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=2)
fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(FIG / "m5_same_position.png", dpi=220); plt.close(fig)

# ---------------------------------------------------------------- M6: variantes prospetivas
pr = pd.read_csv(ROOT / "results/who_prospetivo.tsv", sep="\t")
mods = ["ESM-2 8M", "ESM-2 35M", "ESM-2 150M"]
fig, axs = plt.subplots(1, 2, figsize=(10, 2.9), gridspec_kw=dict(width_ratios=[1, 1.2]))
a, b = axs
wd = 0.36
for j, (gs, lab, col) in enumerate((("pncA", "pncA (69 R, 10 S)", "#222222"), ("todos", "All genes (94 R, 13 S)", "#bbbbbb"))):
    v = pr[pr.genes == gs].set_index("modelo").loc[mods]
    a.bar(np.arange(3) + (j - 0.5) * wd, v.AUROC_novas, wd, color=col, label=lab)
    for i, val in enumerate(v.AUROC_novas): a.text(i + (j - 0.5) * wd, val + 0.01, f"{val:.2f}", ha="center", fontsize=7)
a.axhline(0.5, color="grey", lw=0.8, ls="--"); a.set_xticks(range(3)); a.set_xticklabels(mods); a.set_ylim(0, 1)
a.set_ylabel("AUROC on variants graded after 2021"); a.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0, 1.02), ncol=1)
panel_label(a, "a")
v = pr[pr.genes == "pncA"].set_index("modelo").loc[mods]
b.bar(np.arange(3) - 0.18, v.sensibilidade, 0.36, color="#444444", label="Sensitivity (resistant detected)")
b.bar(np.arange(3) + 0.18, v.especificidade, 0.36, color="#999999", label="Specificity (susceptible kept)")
for i, (s, e) in enumerate(zip(v.sensibilidade, v.especificidade)):
    b.text(i - 0.18, s + 0.015, f"{s:.2f}", ha="center", fontsize=7); b.text(i + 0.18, e + 0.015, f"{e:.2f}", ha="center", fontsize=7)
b.set_xticks(range(3)); b.set_xticklabels(mods); b.set_ylim(0, 1.3)
b.set_ylabel("In pncA, threshold set on 2021 variants"); b.legend(frameon=False, fontsize=7, loc="upper left", ncol=2)
panel_label(b, "b")
fig.tight_layout(); fig.savefig(FIG / "m6_prospective.png", dpi=220); plt.close(fig)

# tabela 1 (contagens) para o manuscrito
print(tab.groupby("gene").agg(R=("y", "sum"), n=("y", "size"), positions=("pos", "nunique")).assign(S=lambda d: d.n - d.R).loc[GENES])
print("ok")
