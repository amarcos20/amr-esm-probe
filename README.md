# amr-esm-probe

A small, CPU-only probe of what protein language models know about antibiotic resistance.
It scores 25 well-known resistance substitutions (*E. coli* K-12 and *M. tuberculosis* H37Rv) with ESM-2 (8M, 35M and 150M parameters), zero-shot, and asks one question:

> At a resistance hotspot, does the model rank the resistance allele high among the 19 possible substitutions, or does it treat it as one more deleterious change?

Everything runs on a laptop CPU in about 20 minutes. No GPU, no fine-tuning, no labels used for training.

## Result

![Resistance alleles ranked within their own position](figures/fig1_posicao.png)

| model | mean within-position percentile | p (Wilcoxon, > 0.5) | resistance allele in the top 5 of 19 | BLOSUM62 baseline |
| --- | --- | --- | --- | --- |
| ESM-2 8M | 0.67 | 0.002 | 12 / 25 | 0.60 (p = 0.053) |
| ESM-2 35M | 0.67 | 0.004 | 10 / 25 | 0.60 |
| ESM-2 150M | 0.69 | 0.002 | 13 / 25 | 0.60 |

- Resistance alleles sit well above the middle of the 19 alternatives at their own position (percentile 1 = the most likely allele). So the models do not read them as generic damage: they are mostly among the substitutions the protein tolerates.
- 9 of 25 resistance alleles (150M) are *more* probable than the wild-type residue at the masked position (LLR > 0).
- The ranking is not explained by amino-acid chemistry: its rank correlation with BLOSUM62 within the same position is about 0 (rho between -0.04 and 0.06), and BLOSUM62 alone gives a weaker signal (0.60).
- Across the whole gene, the resistance alleles sit at the 70th-75th percentile of the LLR distribution (median), that is, they are ordinary-looking substitutions.
- It varies by gene: `inhA S94A`, `embB M306V/I`, `katG S315N` and `folA P21L` are ranked first or close to it, while `parC S80I`, `rpoB H526Y` and `gyrA S83W/S83L` are ranked low. The model is not a resistance caller.
- A hotspot is not more constrained than a random position in the model's masked distribution (constraint percentile about 0.3-0.45, null = 0.5). That is worth checking with a bigger random sample, as the 40 reference positions per gene are few.

![Masked LLR around RRDR and QRDR](figures/fig2_saturacao.png)

In the *M. tuberculosis* `rpoB` RRDR the 150M model gives an almost flat map (|LLR| mostly below 2), whereas the `gyrA` QRDR is predicted as strongly constrained. The protein is 1,178 residues, so the model sees a 1,000-residue window around each position. I have not looked into why the RRDR is flat.

## WHO catalogue benchmark (third edition)

The hand-written panel above is replaced by the WHO catalogue of *M. tuberculosis* mutations (3rd edition, Web Annex C, simplified graded mutation list, [IRIS 10665/387993](https://iris.who.int/handle/10665/387993)). Labels: **resistant** = final grade 1 (associated with resistance) or 2 (interim); **susceptible** = grade 4 or 5 (not associated, interim or not). Grade 3 (uncertain significance, 30,000 missense variants) is left out, because most of those are simply unobserved, not benign. Only the genes with at least 5 variants in each class are kept: *pncA*, *rpoB*, *gyrA*, *gyrB* and *embB* (434 missense variants: 376 resistant, 58 susceptible). The wild-type residue of every variant was checked against UniProt; *rpoB* needs a +6 offset (the catalogue uses the legacy numbering), which the script finds on its own.

![AUROC per gene and model](figures/fig3_oms_auroc.png)

AUROC of -LLR (a high score = more deleterious), resistant against susceptible, with 95 % bootstrap intervals (ESM-2 150M):

| gene | resistant / susceptible | 8M | 35M | 150M | -BLOSUM62 (reference) |
| --- | --- | --- | --- | --- | --- |
| *pncA* (loss of function) | 217 / 18 | 0.65 | 0.76 | **0.78** (0.71-0.84) | 0.65 |
| *gyrA* | 20 / 18 | 0.68 | 0.72 | **0.88** (0.74-0.98) | 0.78 |
| *gyrB* | 16 / 9 | 0.51 | 0.64 | **0.94** (0.83-1.00) | 0.56 |
| *embB* | 13 / 7 | 0.51 | 0.47 | 0.70 (0.43-0.92) | 0.59 |
| *rpoB* | 110 / 6 | 0.45 | 0.45 | 0.48 (0.33-0.64) | 0.67 |

- **Scale matters.** The 8M model is near chance on *gyrB*, *embB* and *rpoB*, and the 35M model on *embB* and *rpoB*; the 150M model separates *gyrA*, *gyrB* and *pncA* clearly.
- **Two mechanisms, two behaviours.** In *pncA* (the prodrug activator, where resistance is loss of function) resistant variants are more deleterious, as expected. In *rpoB* the resistant variants are as tolerated as the susceptible ones (LLR around 0), which agrees with the first probe: the RRDR resistance alleles are accepted by the model. Pooling the target-site genes gives AUROC 0.56 (0.46-0.66).
- **Position explains much of it.** For the 150M model the entropy of the masked prediction (a position-only feature) already gives AUROC below 0.5 for *pncA*, *gyrA*, *gyrB* and *embB*, that is, resistant variants sit at more constrained positions than the susceptible ones (*embB* 0.02, *gyrB* 0.19, *pncA* 0.28). The substitution itself adds less than the table suggests.
- **Caveats.** The susceptible class is small (6-18 variants per gene) and not random: grade 4/5 is assigned only with strong evidence, so those variants tend to lie in tolerant regions. For *rpoB*, 6 susceptible variants are too few to say anything. Intervals are wide for *embB* and *gyrB*. The model sees the sequence only, no structure and no drug.

Run: `python src/who_download.py`, `src/who_parse.py`, `src/who_fetch.py`, `src/who_score.py` (about 3 minutes on 8 CPU threads) and `src/who_analyze.py`. Outputs: `results/who_scores.tsv`, `results/who_auroc.tsv`.
The WHO data is distributed under CC BY-NC-SA 3.0 IGO; the original spreadsheet is not stored in the repository.

## Controls: position, structure and a prospective test

The benchmark above mixes two things: whether the model knows *which positions* matter, and whether it separates alleles *at* a position. Three controls (`src/who_controls.py`, `src/who_prospective.py`):

- **Same position (13 positions with both R and S variants):** mean LLR(R) - LLR(S) = -1.89, the resistant allele is more deleterious in 10/13 positions (Wilcoxon p = 0.013). There is a real within-position signal, but on few positions.
- **Position-only features (GroupKFold by position, 20 repeats, pooled AUROC):** gene only 0.70, AlphaFold structure (pLDDT, burial) 0.77, masked entropy 0.79, -LLR 0.81, -BLOSUM62 0.76, entropy + structure + -LLR 0.80. Structure adds nothing beyond entropy, and -LLR is only slightly above it. Per gene (rpoB excluded, macro mean): -LLR 0.71, entropy 0.72, structure 0.49, BLOSUM62 0.50.
- **Prospective test:** 107 variants uncertain or ungraded in the 2021 catalogue and graded in the 2025 one (94 R, 13 S, mostly pncA). ESM-2 150M on pncA: AUROC 0.73 (35M 0.75, 8M 0.70); all genes 0.64. With the threshold fixed on the already-known variants, specificity is 1.00 but sensitivity only 0.42.

Reading: most of the signal is positional constraint, which an entropy baseline captures almost as well. The model adds a modest allele-level effect. It is not a replacement for the catalogue, and the prospective set is small and dominated by one gene.

## Caveats

- **Tiny panel.** 25 substitutions in 8 genes, several at the same position, so the observations are not independent. The p-values are descriptive. This is a probe, not a benchmark.
- The panel is a short list of textbook mutations written by hand (`data/panel.tsv`), not a curated catalogue. The WHO mutation catalogue and CRyPTIC would be the proper source for a benchmark.
- The wild-type residue of every mutation is checked against the UniProt sequence (`src/fetch.py`). This caught one numbering problem: UniProt numbering of *M. tuberculosis* `rpoB` is +6 over the legacy S450L numbering (so S456L), and the panel uses UniProt numbering.
- Resistance is a phenotype; ESM-2 scores sequence plausibility. A tolerated substitution is necessary for resistance, not sufficient.

## Reproduce

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/fetch.py     # UniProt sequences + wild-type check
.venv/bin/python src/score.py     # ESM-2 masked marginals (needs the three facebook/esm2_* models, 20 min on 4 CPU threads)
.venv/bin/python src/analyze.py   # tables and figures
```

Scoring uses masked marginals: the position is masked and the model predicts it from context. LLR = log p(mutant) - log p(wild type). Proteins longer than 1,022 residues use a 1,000-residue window centred on the position. The reference distribution for the gene-level percentile and for the constraint is 40 random positions per gene (seed 2026).
Outputs: `results/scores.tsv` (per mutation and model), `results/resumo.tsv` (summary).

## Next steps

- Prospective test on more genes (few non-pncA variants were newly graded).
- Compare with a nucleotide model (Evo 2) on the same variants.
- Larger ESM-2 models (650M, 3B) and ESM-C when a GPU is available.
