# Preprint readiness: what was missing, what was done, what is still open

State on 2026-12-16. The draft is in `manuscript/manuscript.md`; every number in it comes from `results/*.tsv`.

## The scientific claim the data support

Zero-shot ESM-2 and Evo 2 scores separate resistant from susceptible WHO-catalogue variants, but **a position-only baseline (entropy of the masked ESM-2 650M prediction) does about as well** (gene-stratified AUROC 0.83 vs 0.88 for ESM-2 650M and 0.78 for Evo 2 7B; differences within the confidence intervals). The only sign of an allele-level signal is the within-position comparison, on 13 positions (12 in *pncA*).

This is a calibrated, partly negative result. It is publishable as a short preprint ("what do these models actually know about resistance?"), but not as "language models predict resistance".

## Gaps found, and what was done

| # | Gap | Why it matters for a preprint | Status |
|---|---|---|---|
| 1 | **No manuscript.** | A preprint needs abstract, methods, results, limitations, availability. | Done: `manuscript/manuscript.md` (draft). |
| 2 | **Counts counted one row per drug (434), not per variant (403).** The README table showed gyrA 20/18 and gyrB 16/9; the real numbers are 10/9 and 8/5. The position/structure controls had the same duplicate rows. | Wrong sample sizes are the first thing a reviewer finds. | Fixed: README table corrected, `who_controls.py` deduplicates and was rerun. Values moved by up to 0.03. |
| 3 | **Confidence intervals resampled variants, but variants at a position are correlated** (pncA: 235 variants, 102 positions). | Intervals were too narrow. | Done: bootstrap over positions (`src/preprint_analysis.py`). |
| 4 | **The headline mixed genes with very different class balance** (pncA 217 R / 18 S). | A pooled AUROC measures which gene is mostly resistant. | Done: gene-stratified AUROC. |
| 5 | **No test of whether the model adds anything beyond position.** This is the question a reader asks. | It changes the conclusion (see above). | Done: paired difference to the entropy baseline, with CIs. |
| 6 | `scikit-learn` was used by `who_controls.py` but missing from `requirements.txt`. | The repo did not reproduce from a clean environment. | Fixed. |
| 7 | No LICENSE, no CITATION.cff. | Needed to reuse and cite the code; the WHO data keep their own CC BY-NC-SA licence. | Done (MIT for code; **your choice, change it if you prefer another**). |
| 8 | Whether the work is new. | A preprint must state its novelty honestly. | **Partly done (2026-12-16).** Five more PubMed queries found only supervised methods (PncA structure ML, GCN, ensembles) and none scoring catalogue variants zero-shot; Related work written, 4 references verified. arXiv and Google Scholar still to search by hand. Earlier note: Two PubMed searches found no study scoring catalogue variants zero-shot with protein language models, but PubMed indexes machine-learning work poorly. This is weak evidence, not a novelty check. See "Needs you" below. |

## Needs you (cannot be done for you)

1. **Authors and affiliations.** Who is an author (anyone who supervised or contributed), and which affiliation to use. A preprint with a student's name only is allowed, but a supervisor should know and agree before it is public. Preprints are hard to remove.
2. **Literature search.** Search bioRxiv, arXiv and Google Scholar for: "protein language model" + tuberculosis resistance; "ESM" + antimicrobial resistance variant effect; Evo 2 + resistance. Fill the *Related work* placeholder. All entries in the reference list were written from memory and are **unverified**.
3. **Licence of the WHO data.** CC BY-NC-SA 3.0 IGO. Check that publishing per-variant labels in `data/who/benchmark.tsv` is compatible, or remove them and keep the download script.
4. **Statements.** Competing interests, funding, and the disclosure of AI assistance in coding and writing, according to the server's policy.
5. **Zenodo DOI** for a tagged release (needs a GitHub release; not done, nothing was pushed).
6. **Choice of server and submission.** bioRxiv, subject area Bioinformatics. The submission account and the author declarations are yours.

## Worth doing before submitting (not done)

- ~~Evo 2 40B~~ **Done 2026-12-16**: same stratified AUROC as the 7B (0.78), no better than either baseline, and the 7B within-position signal (12/13) does not replicate (9/13, p = 0.27). **ESM-2 3B** still open (needs a GPU; left out of scope).
- ~~A baseline that is not a model output.~~ **Done 2026-12-16** (`src/conservation_scores.py`, `src/conservation_analysis.py`): ESM-2 650M beats it (+0.12, Holm p 0.042 over four models), 150M and Evo 2 7B do not. Weak point: only 41-106 homologues per gene, pairwise star alignment; a deeper MSA (e.g. HHblits/MMseqs2 + MAFFT) would be a stronger test.
- **More genes and a larger prospective set.** Only 5 genes pass the 5-per-class filter and the prospective set is almost all *pncA*. This is the main limit on the claims.
- ~~Multiple comparisons.~~ **Done** (`src/permutation_test.py`): position-swap permutation test, Holm over the 5 models. Not corrected across subsets or baselines (stated in the manuscript).
- **A second reader.** Someone who works with the catalogue should check the label definitions (grade 1/2 vs 4/5) and the *rpoB* numbering.

## What I would not claim

- That language models "predict" resistance.
- Anything about clinical use.
- A ranking of Evo 2 against ESM-2 (the intervals overlap and one codon per change was used).
- Anything about genes other than the five tested.
