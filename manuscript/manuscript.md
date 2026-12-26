---
title: "Protein and DNA language models rank antibiotic-resistance variants in Mycobacterium tuberculosis mostly by positional constraint"
author: "Afonso Marcos"
affiliation: "Undergraduate student in Bioinformatics, University of Porto, Portugal"
email: "up202404088@up.pt"
keywords: "Mycobacterium tuberculosis; antibiotic resistance; protein language models; ESM-2; Evo 2; WHO mutation catalogue; zero-shot variant effect prediction"
target: "bioRxiv, subject area Bioinformatics, article type New Results"
---

::: {.fullwidth}

## Abstract

Background

Protein and DNA language models estimate how damaging an amino-acid change is without being trained on resistance labels. It is not obvious that these estimates separate antibiotic-resistance variants from benign ones in *Mycobacterium tuberculosis*, because resistance alleles are often tolerated changes at constrained positions.

Methods

We scored 403 missense variants from the WHO catalogue of *M. tuberculosis* mutations (3rd edition; 358 resistant, 45 susceptible; *pncA*, *rpoB*, *gyrA*, *gyrB*, *embB*) zero-shot with ESM-2 (8M to 650M parameters) and Evo 2 (7B and 40B). We compared the scores with a position-only baseline, the entropy of the masked ESM-2 650M prediction, and with an independent conservation baseline from alignments of 41 to 106 mycobacterial homologues. Evaluation used a gene-stratified AUROC with a bootstrap over positions, a permutation test, a within-position comparison and a prospective set.

Results

ESM-2 650M reached AUROC 0.88 (95% CI 0.81-0.94), Evo 2 7B and 40B both 0.78, and the position-only baseline 0.83 (0.74-0.90). No model was credibly better than the position-only baseline: the difference was +0.05 (-0.03 to +0.14) for ESM-2 650M and -0.05 for both Evo 2 models, with Holm-corrected p >= 0.31 for all but ESM-2 8M, which was worse. ESM-2 650M beat the conservation baseline (+0.12, 0.04 to 0.21), but only borderline after correction (Holm p = 0.042); ESM-2 150M and both Evo 2 models did not. At the 13 positions that carry both resistant and susceptible variants, the resistant allele scored as more damaging at 11 positions (ESM-2 650M), 12 (Evo 2 7B) and 9 (Evo 2 40B, p = 0.27). Scale helped within ESM-2 but not within Evo 2. On 107 variants graded only after 2021, ESM-2 150M reached AUROC 0.73 in *pncA*, but it detected 42% of the resistant variants at the threshold set on known variants.

Interpretation

Language-model scores, ESM-2 650M above all, work as a prior on positional constraint. On this benchmark they add no demonstrable allele-level signal, and they do not replace the catalogue. All code, scores and tables are released.

Key points

- A position-only estimate separates resistant from susceptible variants almost as well as the best language model (AUROC 0.83 against 0.88).
- Evo 2 40B, five times larger than the 7B model, gave the same result (0.78).
- Only ESM-2 650M beat an independent conservation baseline, and only borderline after correction.
- The within-position signal is not consistent across models and rests on 13 positions.

:::

::: {.twocol}

## Introduction

Resistance to rifampicin, isoniazid, fluoroquinolones and other drugs is read from sequencing data through catalogues of mutations graded by evidence. The WHO catalogue [1] now grades tens of thousands of variants, but most observed variants are still of uncertain significance. A prior from a model would help most there.

Protein language models predict variant effects zero-shot from sequence alone [2,3]. A DNA model, Evo 2, does the same at the nucleotide level [4]. Resistance is a special case. A resistance allele is either a change that the protein tolerates while losing drug binding (target genes such as *rpoB* and *gyrA*) or a loss of function (*pncA*). A score that flags damaging substitutions should therefore work in some genes and fail in others.

We ask three questions. First, do zero-shot language-model scores separate resistant from susceptible catalogue variants, gene by gene? Second, is that separation more than the model's own estimate of positional constraint already gives? Third, do the scores hold on variants graded after the 2021 catalogue?

## Related work

Most resistance prediction in *M. tuberculosis* uses supervised models trained on resistance labels. Examples are boosted and ensemble classifiers on structural and sequence features of PncA missense variants [5], a graph convolutional network on AlphaFold2 structures of PncA variants [6], gene-specific ensembles on physicochemical and structural features [7], and genome-wide classifiers with SHAP attribution [8]. These methods learn from resistance phenotypes. We ask instead what models trained without any resistance label already encode, and whether that exceeds a position-only baseline.

Genomic models have also been used for resistance with supervised labels. Linear and attention probes trained on frozen Evo 2 7B activations separate resistance-gene coding sequences from matched negatives in metagenomes, with region-level AUROC of 0.89 and 0.98, including on simulated short reads [9] (arXiv, not peer reviewed). Embeddings of Evo models were used to predict ampicillin resistance across species from whole genomes [10] (a master's thesis posted on arXiv) and the pathogenicity of human ClinVar variants [11] (bioRxiv, not peer reviewed). We read only the abstracts of the last two. All of these tasks use labels for training. Ours asks whether a point variant inside a gene is resistant, with no training. How well such models generalise to unseen sequences has been examined with similarity-controlled splits that include tuberculosis resistance data [12].

We searched PubMed in December 2026 with five queries that combined language model, zero-shot, ESM, Evo 2, tuberculosis, resistance and WHO catalogue. We found no study that scores WHO-catalogue variants zero-shot with protein or DNA language models. The search was limited to PubMed. bioRxiv offers no keyword search, and we did not search arXiv or Google Scholar, so we do not claim priority.

## Methods

![Figure 1. Study design. The WHO catalogue provides the labels, the language models provide zero-shot scores, and each score is tested against position-only and conservation baselines.](../figures/m1_design.png){.wide}

### Benchmark and labels

We used missense variants of the WHO catalogue of *M. tuberculosis* mutations, 3rd edition [1] (Web Annex C; [IRIS 10665/387993](https://iris.who.int/handle/10665/387993)). Variants with final grade 1 or 2 are resistant, and those with grade 4 or 5 are susceptible. We excluded grade 3 (uncertain), because most of those variants are unobserved rather than benign. We kept genes with at least 5 variants per class: *pncA*, *rpoB*, *gyrA*, *gyrB* and *embB*.

The catalogue lists a variant once per drug. Merging gives 403 unique variants, and no variant had conflicting classes across drugs (Table 1). We checked the wild-type residue of every variant against UniProt. This identified the legacy numbering of *rpoB* (UniProt position = legacy position + 6).

The prospective set holds variants that were uncertain or ungraded in the 1st-edition (2021) catalogue and graded in the 3rd edition: 94 resistant and 13 susceptible, mostly in *pncA*.

Table: Table 1. Composition of the benchmark. Homologues are the mycobacterial sequences used for the conservation baseline.

| Gene | Variants | Resistant | Susceptible | Positions | Homologues |
|---|---:|---:|---:|---:|---:|
| *pncA* | 235 | 217 | 18 | 102 | 41 |
| *rpoB* | 116 | 110 | 6 | 32 | 106 |
| *gyrA* | 19 | 10 | 9 | 13 | 69 |
| *gyrB* | 13 | 8 | 5 | 10 | 104 |
| *embB* | 20 | 13 | 7 | 13 | 42 |
| Total | 403 | 358 | 45 | 170 | n/a |

### Models and scoring

ESM-2 (8M, 35M, 150M and 650M) was scored by masked marginals: LLR = log p(mutant) - log p(wild type) at the masked position. Sequences longer than 1,022 residues used a 1,000-residue window around the position. The damage score is the negative LLR, so a higher value means more damaging.

Evo 2 (7B and 40B, NVIDIA hosted API) was scored at the nucleotide level. For each variant we took the codon with the fewest nucleotide changes from the wild-type codon and a 4,096 nt window in coding orientation from H37Rv (NC_000962.3). The score is the sum of log p(base) of the mutant minus the reference. We used all models as released, with no training and no resistance labels.

### Baselines

The position-only baseline is the entropy of the masked ESM-2 650M distribution. A low entropy marks a constrained position, and the baseline ignores which amino acid replaces the wild type.

The independent conservation baseline uses homologues from other *Mycobacterium* species (UniProt, genus taxon 1763, excluding the *M. tuberculosis* complex). Each homologue was aligned pairwise to the H37Rv protein (BLOSUM62, star alignment). We kept sequences with 35-98% identity and 0.8-1.25 times the reference length, and one copy of identical sequences. Per column, Henikoff-weighted frequencies with a pseudocount give the Shannon entropy (position only) and log f(mutant) - log f(wild type) (allele level).

### Statistics

The main measure is the AUROC of the score for resistant against susceptible variants. Variants at one position are correlated, so 95% confidence intervals come from resampling positions with replacement within each gene (2,000 resamples). A pooled AUROC across genes mostly reflects each gene's class balance. The summary is therefore a gene-stratified AUROC that counts only pairs from the same gene. Differences to a baseline are paired, with the same resampling.

A permutation test complements the bootstrap. Within each position, the model score and the baseline score are swapped with probability 1/2 (scores converted to within-gene percentile ranks), and the stratified AUROC difference is recomputed 10,000 times. P-values are Holm-corrected over the six models (four for the alignment baseline).

A within-position analysis compares resistant and susceptible variants at positions that have both, with an exact sign test on the mean score per class. Seeds are fixed. The code is in `src/preprint_analysis.py`, `src/permutation_test.py`, `src/conservation_scores.py` and `src/conservation_analysis.py`.

## Results

### Scores separate resistant from susceptible variants, unevenly by gene

ESM-2 650M gave AUROC 0.88 in *pncA* (0.78-0.95), 0.91 in *rpoB* (0.79-0.97), 0.79 in *gyrA*, 1.00 in *gyrB* and 0.74 in *embB* (Fig. 2a). The intervals are wide outside *pncA*. *gyrA*, *gyrB* and *embB* have 8 to 13 resistant and 5 to 9 susceptible variants each, and *rpoB* has only 6 susceptible variants.

Size mattered within ESM-2. The 8M and 35M models were close to chance in *gyrB*, *embB* and *rpoB*. ESM-2 150M was at chance in *rpoB* (0.48, 0.30-0.69), where the 650M model was not.

![Figure 2. Zero-shot scores against a position-only baseline for 403 WHO-graded missense variants (358 resistant, 45 susceptible). (a) AUROC per gene for ESM-2 150M and 650M, Evo 2 7B and 40B, and the position-only baseline (entropy of the masked ESM-2 650M prediction). Bars are AUROC; whiskers are 95% confidence intervals from a bootstrap over positions (2,000 resamples). Resistant (R) and susceptible (S) counts are below each gene, and the dashed line marks chance (0.5). (b) Gene-stratified AUROC, counting only pairs of variants from the same gene, for all seven scores.](../figures/fig5_main.png){.wide}

### A position-only baseline does almost as well

The gene-stratified AUROC was 0.62 (8M), 0.71 (35M), 0.74 (150M), 0.88 (650M), 0.78 (Evo 2 7B), 0.78 (Evo 2 40B) and 0.83 for the position-only baseline (Fig. 2b, Table 2). In *rpoB* and *embB* the baseline alone reached 0.96 and 0.99.

Figure 3 shows why. In every gene the ESM-2 650M damage score is higher for resistant than for susceptible variants (Fig. 3a). The entropy of the position separates the classes too, and in four of the five genes the median entropy is lower for resistant variants (Fig. 3b). Resistant variants sit at positions that the model already treats as constrained. *gyrA* is the exception.

Adding AlphaFold structure features [13,14] (pLDDT and burial) to the entropy raised the pooled, grouped cross-validation AUROC slightly (0.77 to 0.79). It lowered the mean per-gene AUROC (0.72 to 0.61, *rpoB* excluded), so structure gives no consistent gain.

![Figure 3. Scores and position by class. (a) ESM-2 650M damage score (negative LLR) for susceptible (S, blue) and resistant (R, red) variants in each gene. (b) Entropy of the ESM-2 650M prediction at the variant position, the position-only baseline (lower = more constrained). Bars mark medians.](../figures/m3_distributions.png){.wide}

Table: Table 2. Gene-stratified AUROC of each score, its paired difference to the position-only baseline (95% CI, bootstrap over positions) and the Holm-corrected permutation p-value.

| Score | AUROC (95% CI) | Difference to position only | Holm p |
|---|---|---|---:|
| ESM-2 8M | 0.62 (0.52 to 0.71) | -0.20 (-0.35 to -0.05) | 0.048 |
| ESM-2 35M | 0.71 (0.61 to 0.80) | -0.12 (-0.24 to +0.01) | 0.311 |
| ESM-2 150M | 0.74 (0.65 to 0.82) | -0.09 (-0.20 to +0.04) | 0.551 |
| ESM-2 650M | 0.88 (0.81 to 0.94) | +0.05 (-0.03 to +0.14) | 0.658 |
| Evo 2 7B | 0.78 (0.67 to 0.87) | -0.05 (-0.17 to +0.07) | 0.811 |
| Evo 2 40B | 0.78 (0.69 to 0.86) | -0.05 (-0.16 to +0.07) | 0.811 |
| Position only (ESM-2 650M entropy) | 0.83 (0.73 to 0.90) | reference | n/a |

### No model credibly beats the position baseline

The paired difference to the position-only baseline was +0.05 (-0.03 to +0.14) for ESM-2 650M, -0.09 (-0.20 to +0.04) for 150M, -0.05 (-0.18 to +0.07) for Evo 2 7B, -0.05 (-0.16 to +0.07) for Evo 2 40B and -0.21 (-0.35 to -0.05) for 8M (Fig. 4a). The Evo 2 40B model, five times larger than the 7B, gave the same stratified AUROC (0.780 against 0.775).

The position-swap permutation test agreed with the bootstrap. Relative to the ESM-2 650M entropy, ESM-2 650M gave +0.053 (p = 0.22; Holm 0.66), Evo 2 7B -0.052 (p = 0.41; Holm 0.81), Evo 2 40B -0.047 (p = 0.42; Holm 0.81) and ESM-2 150M -0.088 (p = 0.14; Holm 0.55). Only ESM-2 8M was credibly worse (-0.205, p = 0.008; Holm 0.048).

### Against an independent conservation baseline, ESM-2 650M is better, but weakly

Alignment entropy from other mycobacteria gave a gene-stratified AUROC of 0.76 (0.65-0.85), and the allele-level alignment score gave 0.77 (0.66-0.86). Both are below the ESM-2 650M entropy (0.83).

ESM-2 650M exceeded both by bootstrap (+0.12, 0.04 to 0.21, permutation p = 0.011, Holm over four models 0.042; and +0.12, 0.04 to 0.21, p = 0.014, Holm 0.057). ESM-2 150M (-0.02, -0.13 to +0.10), Evo 2 7B (+0.02, -0.11 to +0.14) and Evo 2 40B (+0.02, -0.08 to +0.13) did not (Fig. 4b).

The 650M advantage is suggestive, not firm. Without *rpoB*, and in *pncA* alone, it kept its size but the Holm p-values were 0.10 to 0.14. The alignment-based allele score was no better than alignment entropy, so the allele term added nothing here either.

![Figure 4. Difference to the baselines. Difference in gene-stratified AUROC between each model and (a) the position-only baseline or (b) the conservation baseline, with 95% confidence intervals from a bootstrap over positions. Red marks intervals that exclude zero. Holm-corrected permutation p-values are on the right. ESM-2 8M and 35M were not tested against the conservation baseline.](../figures/m4_baselines.png){.wide}

### At the same position, the resistant allele is often more damaging, but not for every model

Thirteen positions carry both resistant and susceptible variants: 12 in *pncA* and 1 in *gyrA*. At each of them we asked which class the model scores as more damaging, using the mean score of each class (Fig. 5).

The resistant allele scored higher at 11 of 13 positions for ESM-2 650M (exact sign test p = 0.022), 10 for ESM-2 150M (p = 0.092), 12 for Evo 2 7B (p = 0.003) and 9 for Evo 2 40B (p = 0.27). The larger Evo 2 model did not reproduce the within-position signal of the smaller one. The Evo 2 7B and ESM-2 150M scores correlate only weakly (Spearman 0.27, n = 403), so the two models see different things.

![Figure 5. Resistant and susceptible variants at the same position. For each of the 13 positions with both classes, the mean damage score of susceptible (blue) and resistant (red) variants. Lines are red when the resistant class scores higher and grey otherwise. Panels give the number of positions where the resistant class scores higher and the exact sign test p-value.](../figures/m5_same_position.png){.wide}

### Prospective variants: good ranking, modest sensitivity

On the 107 variants graded after 2021, ESM-2 150M gave AUROC 0.73 in *pncA* (35M 0.75, 8M 0.70) and 0.64 over all genes (Fig. 6a). With the threshold fixed on variants known in 2021, specificity was 1.00 and sensitivity 0.42 in *pncA* (Fig. 6b). A user would feel that sensitivity: more than half of the new resistant variants would be missed.

![Figure 6. Prospective test. Variants uncertain or ungraded in the 2021 catalogue and graded in the 3rd edition (2026). (a) AUROC for *pncA* and for all genes. (b) Sensitivity and specificity in *pncA* at the threshold chosen on the variants known in 2021.](../figures/m6_prospective.png){.wide}

## Discussion

### What the scores encode

Zero-shot language models separate resistant from susceptible catalogue variants, but a position-only estimate does almost as well. The gains of the best models over it are within the uncertainty. These models encode where the protein is constrained. ESM-2 650M may encode it better than a shallow alignment of 40 to 106 mycobacterial homologues (a suggestive advantage, borderline after correction), but it does not exceed its own entropy.

Scale alone did not help in the DNA model: Evo 2 40B matched the 7B and stayed at the level of both baselines. In *rpoB*, resistance alleles sit at constrained positions yet are tolerated, so a score of damage is the wrong quantity. This fits the weak result of ESM-2 150M there.

### A fragile allele-level signal

The within-position comparison is the only possible sign of an allele-level signal, and it is fragile. It rests on 13 positions, 12 of them in *pncA*. It held for ESM-2 650M (11/13) and Evo 2 7B (12/13) but not for Evo 2 40B (9/13, p = 0.27). We therefore do not claim an allele-level signal.

### Limitations

- The susceptible class is small (45 variants) and not random. Grade 4 or 5 requires strong evidence, so those variants may sit in tolerant regions, which favours position-based scores.
- The labels come from a catalogue that itself used evidence correlated with structure and conservation.
- We studied five genes and one species. Evo 2 scoring used one codon per change and a whole-window sum, and ESM-2 3B was not run.
- The entropy baseline is an output of ESM-2 650M. The independent alignment baseline rests on few homologues (41 for *pncA*), a pairwise star alignment and no phylogenetic weighting. It is a weak conservation estimate, and a deeper alignment could close part of the gap to ESM-2 650M.
- Holm correction covers the six models (four against the alignment baseline) within one comparison, not the three subsets or the two baselines.
- The prospective set is small and dominated by *pncA*.

## Data and code availability

Code, scores, tables and figures: https://github.com/amarcos20/amr-esm-probe (MIT licence), version `preprint-v2`. A container definition and a one-command reproduction regenerate every table from the stored scores in minutes without network access (`docs/REPRODUCE.md`), and an automated check repeats this on every change. The WHO catalogue (3rd edition) is available from the WHO under CC BY-NC-SA 3.0 IGO; the per-variant labels and derived tables in `data/who/` are derived from it and keep that licence. Evo 2 was accessed through the NVIDIA hosted API; its cached outputs are included, so the Evo 2 tables can be reproduced without an API key. UniProt homologues were downloaded on 2026-12-16 and are included. Protein sequences come from UniProt, genomic sequences from NCBI (NC_000962.3) and structures from the AlphaFold Protein Structure Database [14].

## Declarations

Author contributions. A.M. designed the study, wrote and ran the analysis, and wrote the manuscript (all CRediT roles; sole author).

Competing interests. The author declares no competing interests.

Funding. This work received no specific funding.

Use of AI tools. AI assistants (Claude, Anthropic, used through Claude Code) helped write and review the analysis code, the tests, the linting and continuous-integration set-up, and helped draft and edit this manuscript. The author designed the study, ran the analyses, checked every number in the text against the result tables in the repository, reviewed all code and text, and is responsible for the content. No AI tool is listed as an author.

Ethics. Not applicable. The study uses only public catalogue data and public sequences; no human subjects or patient data.

Acknowledgements. None.

## References

1. World Health Organization. Catalogue of mutations in *Mycobacterium tuberculosis* complex and their association with drug resistance. 3rd ed. Geneva: World Health Organization; 2026. Available from: https://www.who.int/publications/i/item/9789240124653
2. Meier J, Rao R, Verkuil R, Liu J, Sercu T, Rives A. Language models enable zero-shot prediction of the effects of mutations on protein function. In: Advances in Neural Information Processing Systems 34 (NeurIPS 2021); 2021. p. 29287-303. Available from: https://proceedings.neurips.cc/paper/2021/hash/f51338d736f95dd42427296047067694-Abstract.html
3. Lin Z, Akin H, Rao R, Hie B, Zhu Z, Lu W, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 2023;379(6637):1123-30. doi:10.1126/science.ade2574
4. Brixi G, Durrant MG, Ku J, Naghipourfar M, Poli M, Sun G, et al. Genome modelling and design across all domains of life with Evo 2. Nature. 2026;652(8112):1349-61. doi:10.1038/s41586-026-10176-5
5. Carter JJ, Walker TM, Walker AS, Whitfield MG, Morlock GP, Lynch CI, et al. Prediction of pyrazinamide resistance in *Mycobacterium tuberculosis* using structure-based machine-learning approaches. JAC Antimicrob Resist. 2024;6(2):dlae037. doi:10.1093/jacamr/dlae037
6. Dissanayake D, Brunner V, Adlard D, Morrone JA, Fowler PW. Predicting pyrazinamide resistance in *Mycobacterium tuberculosis* using a graph convolutional network. BMC Microbiol. 2026;26(1):319. doi:10.1186/s12866-026-04876-1
7. Subalakshmi AT, Mahesh A. Machine learning approaches to predict drug resistance in tuberculosis. Comput Biol Chem. 2026;120(Pt 2):108705. doi:10.1016/j.compbiolchem.2025.108705
8. Pal A, Mohanty D. Machine learning-based approach for identification of new resistance associated mutations from whole genome sequences of *Mycobacterium tuberculosis*. Bioinform Adv. 2025;5(1):vbaf050. doi:10.1093/bioadv/vbaf050
9. Guntoro J, Dack A, Danno D, Jančovičová M, Jurinović K, Smilansky V. Screening of biosecurity features in metagenomic data with Evo 2 probes [Preprint]. arXiv. 2026. arXiv:2607.14070. Available from: https://arxiv.org/abs/2607.14070
10. Tai H. Cross-species antimicrobial resistance prediction from genomic foundation models [Preprint]. arXiv. 2026. arXiv:2603.11141. Available from: https://arxiv.org/abs/2603.11141
11. Pearce MT, Dooms T, Yamamoto R, Meehl J, Molnar C, Bissell M, et al. EVEE: interpretable variant effect prediction from genomic foundation model embeddings [Preprint]. bioRxiv. 2026. doi:10.64898/2026.04.10.717844
12. Ektefaie Y, Shen A, Bykova D, Marin MG, Zitnik M, Farhat M. Evaluating generalizability of artificial intelligence models for molecular datasets. Nat Mach Intell. 2024;6(12):1512-24. doi:10.1038/s42256-024-00931-6
13. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature. 2021;596(7873):583-9. doi:10.1038/s41586-021-03819-2
14. Varadi M, Anyango S, Deshpande M, Nair S, Natassia C, Yordanova G, et al. AlphaFold Protein Structure Database: massively expanding the structural coverage of protein-sequence space with high-accuracy models. Nucleic Acids Res. 2022;50(D1):D439-44. doi:10.1093/nar/gkab1061

:::
