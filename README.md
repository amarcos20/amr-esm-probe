# amr-esm-probe

A small, CPU-only probe of what protein language models know about antibiotic resistance.
It scores 25 well-known resistance substitutions (*E. coli* K-12 and *M. tuberculosis* H37Rv) with ESM-2 (8M, 35M and 150M parameters), zero-shot, and asks one question:

> At a resistance hotspot, does the model rank the resistance allele high among the 19 possible substitutions, or does it treat it as one more deleterious change?

Everything runs on a laptop CPU in about 20 minutes. No GPU, no fine-tuning, no labels used for training.

Architecture of the analysis flow, with the reason for each step, in [`ARCHITECTURE.pdf`](ARCHITECTURE.pdf).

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

The hand-written panel above is replaced by the WHO catalogue of *M. tuberculosis* mutations (3rd edition, Web Annex C, simplified graded mutation list, [IRIS 10665/387993](https://iris.who.int/handle/10665/387993)). Labels: **resistant** = final grade 1 (associated with resistance) or 2 (interim); **susceptible** = grade 4 or 5 (not associated, interim or not). Grade 3 (uncertain significance, 30,000 missense variants) is left out, because most of those are simply unobserved, not benign. Only the genes with at least 5 variants in each class are kept: *pncA*, *rpoB*, *gyrA*, *gyrB* and *embB* (403 unique missense variants: 358 resistant, 45 susceptible; the catalogue lists a variant once per drug, so 434 rows are merged into 403 variants). The wild-type residue of every variant was checked against UniProt; *rpoB* needs a +6 offset (the catalogue uses the legacy numbering), which the script finds on its own.

![AUROC per gene and model](figures/fig3_oms_auroc.png)

AUROC of -LLR (a high score = more deleterious), resistant against susceptible, on unique variants, with 95 % intervals from a bootstrap over positions (ESM-2 150M; `src/preprint_analysis.py`). An earlier version of this table counted one row per drug (434 rows), which inflated the gyrA and gyrB counts; it is corrected here:

| gene | resistant / susceptible | 8M | 35M | 150M | -BLOSUM62 (reference) |
| --- | --- | --- | --- | --- | --- |
| *pncA* (loss of function) | 217 / 18 | 0.65 | 0.76 | **0.78** (0.68-0.86) | 0.65 |
| *gyrA* | 10 / 9 | 0.68 | 0.72 | **0.88** (0.67-1.00) | 0.78 |
| *gyrB* | 8 / 5 | 0.53 | 0.65 | **0.95** (0.77-1.00) | 0.55 |
| *embB* | 13 / 7 | 0.51 | 0.47 | 0.70 (0.40-0.96) | 0.59 |
| *rpoB* | 110 / 6 | 0.45 | 0.45 | 0.48 (0.30-0.69) | 0.67 |

- **Scale matters.** The 8M model is near chance on *gyrB*, *embB* and *rpoB*, and the 35M model on *embB* and *rpoB*; the 150M model separates *gyrA*, *gyrB* and *pncA* clearly.
- **Two mechanisms, two behaviours.** In *pncA* (the prodrug activator, where resistance is loss of function) resistant variants are more deleterious, as expected. In *rpoB* the resistant variants are as tolerated as the susceptible ones (LLR around 0), which agrees with the first probe: the RRDR resistance alleles are accepted by the model. Pooling the target-site genes gives AUROC 0.56 (0.46-0.66).
- **Position explains much of it.** For the 150M model the entropy of the masked prediction (a position-only feature) already gives AUROC below 0.5 for *pncA*, *gyrA*, *gyrB* and *embB*, that is, resistant variants sit at more constrained positions than the susceptible ones (*embB* 0.02, *gyrB* 0.19, *pncA* 0.28). The substitution itself adds less than the table suggests.
- **Caveats.** The susceptible class is small (6-18 variants per gene) and not random: grade 4/5 is assigned only with strong evidence, so those variants tend to lie in tolerant regions. For *rpoB*, 6 susceptible variants are too few to say anything. Intervals are wide for *embB* and *gyrB*. The model sees the sequence only, no structure and no drug.

Run: `python src/who_download.py`, `src/who_parse.py`, `src/who_fetch.py`, `src/who_score.py` (about 3 minutes on 8 CPU threads) and `src/who_analyze.py`. Outputs: `results/who_scores.tsv`, `results/who_auroc.tsv`.
The WHO data is distributed under CC BY-NC-SA 3.0 IGO; the original spreadsheet is not stored in the repository.

## Larger ESM-2 and Evo 2 on the WHO benchmark

![AUROC by gene: ESM-2 8M to 650M, Evo 2 7B and 40B](figures/fig4_evo2_vs_esm.png)

AUROC (resistant vs susceptible, 95% bootstrap interval) on the same 403 variants (`src/evo_analyze.py`, `results/evo_auroc.tsv`):

| gene (R / S) | ESM-2 150M | ESM-2 650M | Evo 2 7B | Evo 2 40B |
| --- | --- | --- | --- | --- |
| pncA (217 / 18) | 0.78 [0.71-0.84] | 0.88 [0.79-0.95] | 0.76 [0.64-0.88] | 0.76 [0.66-0.86] |
| rpoB (110 / 6) | 0.48 [0.33-0.64] | 0.91 [0.84-0.96] | 0.83 [0.54-0.99] | 0.85 [0.61-1.00] |
| gyrA (10 / 9) | 0.88 [0.69-1.00] | 0.79 [0.53-0.98] | 0.94 [0.80-1.00] | 0.79 [0.52-0.98] |
| gyrB (8 / 5) | 0.95 [0.80-1.00] | 1.00 [1.00-1.00] | 0.75 [0.40-1.00] | 0.90 [0.65-1.00] |
| embB (13 / 7) | 0.70 [0.44-0.93] | 0.74 [0.45-0.96] | 0.70 [0.41-0.94] | 0.86 [0.57-1.00] |

- Scale helps the protein model: 650M is above 150M in pncA and rpoB, and the 8M and 35M models are close to chance in several genes. The rpoB jump (0.48 to 0.91) is striking, but there are only 6 susceptible variants, so I would not read it as more than "the larger model no longer gets this gene backwards".
- Evo 2 7B, a nucleotide model that has never seen these alleles labelled, is in the same range as ESM-2 (best in gyrA, worse in gyrB). The 40B model, five times larger, is no better overall: gene-stratified AUROC 0.78 (0.69-0.86) against 0.78 (0.67-0.87) for the 7B; it is better in gyrB and embB and worse in gyrA, with overlapping intervals everywhere. The rank correlation between its score and ESM-2 150M is only 0.27 (n = 403), so the two models capture partly different information.
- The pooled row ("todos" in `results/evo_auroc.tsv`) mixes genes with very different class balance (pncA is 217 R against 18 S), so it largely reflects which genes are mostly resistant. It is not comparable with the per-gene numbers and I do not report it as a headline.
- Intervals are wide in every gene except pncA. These are comparisons on small samples, with no correction for testing several models.
- Evo 2 caveats: one codon per amino-acid change (fewest nucleotide changes), the score sums the whole 4,096 nt window, and only the 7B model was run.

## Controls: position, structure and a prospective test

The benchmark above mixes two things: whether the model knows *which positions* matter, and whether it separates alleles *at* a position. Three controls (`src/who_controls.py`, `src/who_prospective.py`):

- **Same position (13 positions with both R and S variants):** mean LLR(R) - LLR(S) = -1.89, the resistant allele is more deleterious in 10/13 positions (Wilcoxon p = 0.013). There is a real within-position signal, but on few positions.
- **Position-only features (GroupKFold by position, 20 repeats, pooled AUROC):** gene only 0.67, AlphaFold structure (pLDDT, burial) 0.78, masked entropy 0.77, -LLR 0.79, -BLOSUM62 0.75, entropy + structure + -LLR 0.80. Structure gives no consistent gain over entropy (pooled 0.77 to 0.79, but the per-gene mean falls from 0.72 to 0.61), and -LLR is only slightly above it. Per gene (rpoB excluded, macro mean): -LLR 0.74, entropy 0.72, structure 0.51, BLOSUM62 0.50. (These controls were rerun on unique variants after the duplicate-row fix; the earlier values were within 0.03.)
- **Prospective test:** 107 variants uncertain or ungraded in the 2021 catalogue and graded in the 3rd edition (2026) (94 R, 13 S, mostly pncA). ESM-2 150M on pncA: AUROC 0.73 (35M 0.75, 8M 0.70); all genes 0.64. With the threshold fixed on the already-known variants, specificity is 1.00 but sensitivity only 0.42.

Reading: most of the signal is positional constraint, which an entropy baseline captures almost as well. The model adds a modest allele-level effect. It is not a replacement for the catalogue, and the prospective set is small and dominated by one gene.

## Final analysis for the manuscript (unique variants, bootstrap over positions)

`python src/preprint_analysis.py` and `python src/preprint_figures.py` redo the comparison on the 403 unique variants. Variants at the same position are not independent (pncA: 235 variants at 102 positions), so confidence intervals come from resampling positions within each gene (2,000 resamples). The pooled AUROC across genes is replaced by a **gene-stratified AUROC**, which only counts resistant/susceptible pairs from the same gene, so it does not depend on each gene's class balance.

![Main figure](figures/fig5_main.png)

| measure | gene-stratified AUROC (95% CI) |
| --- | --- |
| ESM-2 8M | 0.62 (0.52-0.72) |
| ESM-2 35M | 0.71 (0.62-0.79) |
| ESM-2 150M | 0.74 (0.65-0.82) |
| ESM-2 650M | 0.88 (0.81-0.94) |
| Evo 2 7B | 0.78 (0.67-0.87) |
| Evo 2 40B | 0.78 (0.69-0.86) |
| **Position only** (entropy of the masked ESM-2 650M prediction) | **0.83** (0.74-0.90) |

- **No model is credibly better than the position-only baseline.** The paired difference to the entropy baseline is +0.05 (-0.03 to +0.14) for ESM-2 650M, -0.05 (-0.18 to +0.07) for Evo 2 7B and -0.05 (-0.16 to +0.07) for Evo 2 40B (position-swap permutation test, Holm over six models: p >= 0.31 for all but ESM-2 8M); ESM-2 8M is worse (-0.21, -0.35 to -0.05). Full table: `results/preprint_vs_entropia.tsv`.
- **Within the same position** (13 positions with both resistant and susceptible variants) the resistant allele is more deleterious in 11/13 (ESM-2 650M, exact sign test p = 0.022) and 12/13 (Evo 2 7B, p = 0.003), but only 9/13 for Evo 2 40B (p = 0.27). The larger DNA model does not reproduce the within-position signal, so it is not a robust result; it rests on 13 positions, 12 of them in *pncA*.
- The entropy baseline is itself an output of ESM-2 650M, so "position only" means "the model's own estimate of how constrained the position is", not an independent annotation.

## Caveats

- **Tiny panel.** 25 substitutions in 8 genes, several at the same position, so the observations are not independent. The p-values are descriptive. This is a probe, not a benchmark.
- The panel is a short list of textbook mutations written by hand (`data/panel.tsv`), not a curated catalogue. The WHO mutation catalogue and CRyPTIC would be the proper source for a benchmark.
- The wild-type residue of every mutation is checked against the UniProt sequence (`src/fetch.py`). This caught one numbering problem: UniProt numbering of *M. tuberculosis* `rpoB` is +6 over the legacy S450L numbering (so S456L), and the panel uses UniProt numbering.
- Resistance is a phenotype; ESM-2 scores sequence plausibility. A tolerated substitution is necessary for resistance, not sufficient.

## Methods in detail

**Models (zero-shot, no training or fine-tuning, no resistance labels used)**

| model | type | size | how it was run |
| --- | --- | --- | --- |
| ESM-2 (`facebook/esm2_t6_8M`, `t12_35M`, `t30_150M`, `t33_650M`) | protein language model, masked-token objective | 8M to 650M parameters | locally, CPU only |
| Evo 2 7B (`evo2-7b`) and 40B (`evo2-40b`) | DNA language model, autoregressive | 7B and 40B parameters | NVIDIA hosted API (`forward`, `unembed` layer, free development tier) |

Not run: ESM-2 3B and larger (needs a GPU).

**ESM-2 scoring (masked marginals).** For a substitution at position *i*, the residue is masked and the model gives a distribution over the 20 amino acids from the rest of the protein. LLR = log p(mutant) - log p(wild type); more negative means a less plausible substitution. Related quantities: the *within-position percentile* (rank of the LLR among the 19 possible substitutions at that position), the *masked entropy* of the position (a proxy for constraint), and the BLOSUM62 score as an unlearned baseline. Proteins longer than 1,022 residues (rpoB, embB) use a 1,000-residue window centred on the position. A wild-type-marginal variant (no masking) was tried first and dropped because its percentile was inconsistent with the masked one.

**Evo 2 scoring (`src/evo_score.py`).** The H37Rv genome (NC_000962.3) region of each gene plus 2,000 nt of flank is fetched from NCBI in coding orientation (`src/evo_fetch_dna.py`); each CDS is checked by translation against the UniProt protein (GTG/TTG starts count as M). For each variant the codon of the mutant amino acid with the fewest nucleotide changes from the wild-type codon is used (mean over ties). A 4,096 nt window centred on the codon is scored: the score is the sum over the window of log p(base | previous bases) for the mutant sequence minus the same for the reference (delta log P; more negative means less plausible). Token mapping was checked: the mean per-base log-probability is about -0.46, against -1.39 for chance. Limitations: one codon choice per amino-acid change, and the sum covers the whole window, not just the neighbourhood of the change.

**Data.**
- `data/panel.tsv`: 25 handwritten resistance substitutions (*E. coli* K-12 and *M. tuberculosis* H37Rv); the wild type of each is checked against UniProt.
- WHO catalogue of *M. tuberculosis* mutations, 3rd edition, Annex C: missense variants in pncA, gyrA, gyrB, embB and rpoB; resistant = grade 1 or 2, susceptible = grade 4 or 5; 403 unique variants after merging drugs. Per-gene numbering offsets (rpoB UniProt = legacy + 6) are found automatically from the wild-type residues.
- Prospective set: variants uncertain or ungraded in the 1st edition (2021) and graded in the 3rd.
- AlphaFold DB models (pLDDT, C-beta neighbour burial) for the structure control.

**Evaluation.** AUROC of resistant vs susceptible per gene and model, with a 95% bootstrap interval (2,000 resamples). Controls: pairs of resistant and susceptible alleles at the same position; GroupKFold by position (20 repeats) so variants of one position never sit in train and test; position-only features (entropy, structure) as baselines.

## Reproduce in a container (recommended)

The whole analysis runs inside one Apptainer image, so you do not need to match Python or package versions.

```bash
git clone https://github.com/amarcos20/amr-esm-probe.git && cd amr-esm-probe
make build        # builds container/amr-esm-probe.sif (about 10 min, needs network, about 0.5 GB)
make offline      # redoes every table and figure from the stored scores: minutes, no network, no key
```

Open `out_offline/report.html`: one self-contained page with the main figures, the tables behind every number in the manuscript, the package versions, and a check that the regenerated tables match the reference ones (`0 differences` means the result was reproduced).

| Command | What it redoes | Needs |
|---|---|---|
| `make offline` | All statistics, figures and tables. Evo 2 results are replayed from the stored API outputs | Apptainer 1.3+, nothing else |
| `make rescore` | The above, plus the ESM-2 8M/35M/150M/650M scores on CPU (about 15 min) | About 3 GB for the model weights from Hugging Face, public, no account |
| `make full` | The above, plus the WHO catalogue download, UniProt, AlphaFold structures and the homologue alignments | Network |

**API keys.** Only one service needs a key, and only to recompute Evo 2 live instead of replaying it: the NVIDIA hosted API (`NVIDIA_API_KEY`, a free development key from NVIDIA's API catalogue). Without it, `make full` replays the stored Evo 2 outputs. Hugging Face needs no key.

```bash
export NVIDIA_API_KEY=...     # never commit it; .env is in .gitignore
make full
```

For the scripts run by hand, copy `.env.example` to `.env` and fill in the key.

The Makefile passes the key to the container as an `APPTAINERENV_` variable, not on the command line; without `make`, run `export APPTAINERENV_NVIDIA_API_KEY=$NVIDIA_API_KEY` and the `apptainer run` commands in `docs/REPRODUCE.md`. The Evo 2 model runs on NVIDIA's servers, so a live rerun can differ if they update the model; the stored outputs are what the manuscript reports. Limits of reproducibility (the Evo 2 API, UniProt snapshots, CPU rounding) and tolerances are in [`docs/REPRODUCE.md`](docs/REPRODUCE.md).

## Run the scripts by hand (without the container)

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python src/fetch.py     # UniProt sequences + wild-type check
.venv/bin/python src/score.py     # ESM-2 masked marginals (needs the three facebook/esm2_* models, 20 min on 4 CPU threads)
.venv/bin/python src/analyze.py   # tables and figures
```

Scoring uses masked marginals: the position is masked and the model predicts it from context. LLR = log p(mutant) - log p(wild type). Proteins longer than 1,022 residues use a 1,000-residue window centred on the position. The reference distribution for the gene-level percentile and for the constraint is 40 random positions per gene (seed 2026).
Larger ESM-2 and Evo 2 (needs `NVIDIA_API_KEY` in `.env`, never committed):
```bash
ESM_EXTRA=650M python src/who_score.py        # ESM-2 650M -> results/who_scores_650M.tsv
python src/evo_fetch_dna.py                    # gene DNA from NCBI, verified by translation
python src/evo_score.py evo2-7b 4096           # resumes from results/evo_cache_*.json
python src/evo_analyze.py                      # AUROC table and figure 4
```
Outputs: `results/scores.tsv` (per mutation and model), `results/resumo.tsv` (summary).

## What I learned

- **A positive result needs its control.** The first probe looked good (resistance alleles at the 67th to 69th within-position percentile). The controls then showed that most of the benchmark signal is positional constraint, which a masked-entropy baseline nearly matches. The honest finding is a modest allele-level effect on top of position.
- **Validate identifiers before scoring.** A wild-type check against UniProt caught the *rpoB* legacy numbering (+6). Without it the model would have scored the wrong residues and returned plausible-looking numbers.
- **Labels decide what you can claim.** Treating grade 3 (uncertain) as susceptible would have been wrong, because most are unobserved, not benign. With only 6 to 18 susceptible variants per gene, intervals are wide and I report per-gene AUROC with bootstrap intervals, not a pooled number that mostly reflects class balance.
- **Scale and modality both matter, and neither is a free win.** ESM-2 650M beats 150M on *pncA* and *rpoB*, while 8M and 35M are near chance on several genes. Evo 2 7B is in the same range as ESM-2 with a weak rank correlation (0.27), so the two see different things, and Evo 2 40B is no better than the 7B.
- **Cheap hardware goes a long way.** Everything above ran on a laptop CPU plus a hosted API.
- **A prospective set is the closest thing to a held-out test.** Variants graded in 2026 and uncertain in 2021 gave AUROC 0.73 on *pncA*, but with sensitivity of only 0.42 at the threshold set on known variants, which is the number a user would feel.

## Scope and what was left out

The project is closed at this scope: 403 WHO-graded variants in five genes, ESM-2 up to 650M, Evo 2 7B and 40B, and the controls above. Things I did not do, and what they would change:

- **ESM-2 3B and ESM-C** need a GPU. The trend from 150M to 650M suggests a modest gain on *pncA* and *rpoB*, not a different conclusion about the position-only baseline.
- **Codon-aware scoring for Evo 2** (all synonymous codons per change) would show how much the codon choice matters; it costs several times more API calls.
- **More genes in the prospective set.** Few non-*pncA* variants were newly graded, so the within-position effect is only shown in *pncA*.
- **Calibration.** A ranking metric hides whether the score bins track the fraction resistant; I did not measure it.
