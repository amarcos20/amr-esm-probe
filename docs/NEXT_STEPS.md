# Next steps (for when a GPU is available)

State on 2026-12-16 (updated; first written 2026-12-09): ESM-2 8M, 35M, 150M, 650M (CPU) and Evo 2 7B (NVIDIA hosted API) are scored on the 403 WHO-graded missense variants. Results in the README, tables in `results/`.

## 1. Evo 2 40B (hosted API, no local GPU needed)

```bash
python src/evo_score.py evo2-40b 4096     # writes results/evo_scores_evo2-40b.tsv, resumes from results/evo_cache_evo2-40b_4096.json
python src/evo_analyze.py                  # picks the new file up automatically (figure 4 and results/evo_auroc.tsv)
```

- The `forward` endpoint of the 40B model answered with HTTP 200 on a test sequence (2026-12-09). The 7B run took about 15 minutes for the 403 variants; the 40B will be slower, so run a handful of variants first to measure it.
- The free development tier is rate limited; the script retries on 429/5xx and resumes from the cache, so an interrupted run can be restarted as is.
- Check before running: `NVIDIA_API_KEY` in `.env` (gitignored, never commit it).

## 2. ESM-2 3B (about 6 GB in fp16; a 16 GB T4 on Kaggle or Colab is enough)

`src/who_score.py` needs a small change before this works: `ESM_EXTRA` currently only maps to the 650M model, there is no GPU/fp16 path, and the output file name is fixed. Needed edit: map `ESM_EXTRA=3B` to `facebook/esm2_t36_3B_UR50D`, move the model to CUDA in half precision when available, and write `results/who_scores_3B.tsv`. `src/evo_analyze.py` must read the new file too (it currently lists `who_scores.tsv` and `who_scores_650M.tsv`). Then:

```bash
ESM_EXTRA=3B python src/who_score.py
python src/evo_analyze.py
```

Upload `data/who/benchmark.tsv`, `data/who/sequences.json` and `src/who_score.py` to the notebook; internet must be on to download the weights.

## 3. Scientific follow-ups (CPU is enough)

- **All codons per amino-acid change for Evo 2.** Today one codon per change (fewest nucleotide changes). Scoring every codon option and averaging, or taking the minimum, shows how much the codon choice matters. About 3 to 5 times more API calls.
- **Local window for Evo 2.** The score sums the log-probability over the whole 4,096 nt window. A score restricted to the codon and a few neighbours is a useful control.
- **More non-pncA variants in the prospective test.** Only a handful of newly graded variants are outside pncA; rpoB (6 susceptible) is the weakest point of the benchmark.
- **Combine ESM-2 and Evo 2.** Their scores correlate only 0.27; a logistic model with GroupKFold by position can say whether the two add up (keep it to two or three features).
- **Multiple comparisons.** Intervals are bootstrap per gene and uncorrected; a permutation test by position for the model comparison would be more honest.

## Checklist

- [x] Evo 2 40B on all 403 variants (2026-12-16, about 30 min on the hosted API): no better than the 7B, no better than either baseline
- [ ] ESM-2 3B (after the `who_score.py` edit)
- [ ] Evo 2 codon sensitivity and local window
- [x] Update the README results table and figure 4

## 4. Before submitting the preprint (bioRxiv, Bioinformatics)

State on 2026-12-16. The draft is `manuscript/manuscript.md`; the readiness notes are in `docs/PREPRINT_READINESS.md`.

**Needs the author (cannot be done for me)**

- [ ] **Affiliation.** The manuscript still says "University of Porto (FCUP) [CONFIRM]". Decide the real one (or "Independent researcher") and update the manuscript and `CITATION.cff`. Add an ORCID.
- [ ] **Read Tai 2026 ([arXiv:2603.11141](https://arxiv.org/abs/2603.11141)) and Pearce et al. 2026 (EVEE, [bioRxiv](https://sciety.org/articles/activity/10.64898/2026.04.10.717844)) in full.** Main question for Pearce: how are train and test separated (same position or gene on both sides?), and is there a position or conservation control. Then update *Related work*, which currently uses only the abstracts.
- [ ] **Search Google Scholar and arXiv** ("ESM tuberculosis resistance zero-shot", "Evo 2 antimicrobial resistance", "WHO catalogue language model"). PubMed alone does not settle novelty.
- [ ] **WHO data licence** (CC BY-NC-SA 3.0 IGO): decide whether `data/who/benchmark.tsv` stays public or only the download script does.
- [ ] **Statements:** competing interests, funding, and the AI-assistance disclosure required by the server.
- [ ] **External check of the labels** (grade 1/2 vs 4/5) and of the *rpoB* numbering, by someone who works with the catalogue.
- [ ] **References:** complete Meier 2021 (add the bioRxiv DOI) and the author lists of TB-AMRpred and Spectra.

**Can be done for me**

- [ ] Tighten the abstract (it grew with the permutation, conservation and 40B results) and read the whole text once for the pt-PT/EN consistency of terms.
- [ ] Convert the manuscript from Markdown to Word or PDF for the bioRxiv upload, with the figures and a legend for each.
- [ ] Update *Related work* after the full reading of Tai and Pearce.
- [ ] Run `make full` (or the `full` tier) end to end once; only `offline` and `rescore` have been verified.
- [ ] Test the `Makefile` on a machine that has `make` (untested so far).

**After the text is final**

- [ ] Rebuild the image, run `offline`, and archive on Zenodo: the `.sif`, its checksum and `report.html`. Cite the DOI in *Data and code availability*.
- [ ] Tag a GitHub release for the same commit.

**Optional science (not needed for a short preprint)**

- [ ] A deeper alignment for the conservation baseline (MMseqs2 or HHblits plus MAFFT instead of 41 to 106 pairwise-aligned homologues). It is the main weakness of the one result where ESM-2 650M beats a baseline.
- [ ] More genes or more susceptible variants (*katG*, *inhA* if the catalogue has enough); the 45 susceptible variants are the main limit.
- [ ] ESM-2 3B (needs a GPU; see section 2).
