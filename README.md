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

- Replace the hand-written panel with the WHO catalogue of *M. tuberculosis* mutations (graded by confidence) and add susceptible controls, then report AUROC with proper confidence intervals.
- Compare with a nucleotide model (Evo 2) on the same variants.
- Larger ESM-2 models (650M, 3B) and ESM-C when a GPU is available.
