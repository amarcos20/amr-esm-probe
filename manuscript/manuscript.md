---
title: "Protein and DNA language models rank antibiotic-resistance variants in Mycobacterium tuberculosis mostly by positional constraint"
author: "Afonso Marcos"
affiliation: "Bioinformatics, University of Porto (FCUP) [CONFIRM; add supervisor/co-authors if any]"
status: "DRAFT: every number is traceable to results/*.tsv; items in [brackets] need a decision or a check before submission"
target: "bioRxiv, subject area Bioinformatics"
---

## Abstract

Protein language models score how plausible an amino-acid substitution is without being trained on resistance labels. Whether that plausibility separates antibiotic-resistance variants from benign ones in *Mycobacterium tuberculosis* is not obvious, because resistance alleles are often tolerated changes at constrained positions. We scored 403 missense variants from the WHO catalogue of *M. tuberculosis* mutations (3rd edition; 358 resistant, 45 susceptible; *pncA*, *rpoB*, *gyrA*, *gyrB*, *embB*) zero-shot with ESM-2 (8M to 650M parameters) and Evo 2 7B, and compared them with a position-only baseline, the entropy of the masked ESM-2 650M prediction. With a gene-stratified AUROC and confidence intervals from a bootstrap over positions, ESM-2 650M reached 0.88 (95% CI 0.80-0.94), Evo 2 7B 0.78 (0.67-0.87) and the position-only baseline 0.83 (0.74-0.90). The difference to the baseline was +0.05 (-0.03 to +0.14) for ESM-2 650M and -0.05 (-0.18 to +0.07) for Evo 2 7B, so neither model is credibly better than knowing how constrained the position is. Within positions that carry both resistant and susceptible variants (n = 13), the resistant allele was the more deleterious one in 11/13 (ESM-2 650M) and 12/13 (Evo 2 7B) positions, a signal beyond position that rests on few positions. Model size mattered: ESM-2 8M and 35M were near chance in several genes. On 107 variants graded only after the 2021 catalogue, ESM-2 150M reached AUROC 0.73 in *pncA* but detected 42% of the resistant variants at the threshold set on known variants. Language-model scores are a useful prior on positional constraint, but on this benchmark they do not add a demonstrable allele-level signal, and they are not a substitute for the catalogue. All code, scores and tables are released.

## Introduction

Resistance to rifampicin, isoniazid, fluoroquinolones and other drugs is read from sequencing data through catalogues of mutations graded by evidence. The WHO catalogue now grades tens of thousands of variants, but most observed variants are still of uncertain significance, which is where a prior from a model would be useful. Protein language models predict variant effects zero-shot from sequence alone [REF: Meier et al. 2021; Lin et al. 2023], and a DNA model, Evo 2, does the same at the nucleotide level [REF: Brixi et al. 2025]. Resistance is a particular case: a resistance allele is a change the protein tolerates while losing drug binding (target genes such as *rpoB*, *gyrA*), or a loss of function (*pncA*). A score that flags "damaging" substitutions should therefore work in some genes and fail in others.

We ask three questions. (1) Do zero-shot language-model scores separate resistant from susceptible catalogue variants, per gene? (2) Is that separation more than what the model's own estimate of positional constraint already gives? (3) Do the scores hold on variants graded after the 2021 catalogue?

[RELATED WORK: to be written after a systematic search of PubMed, bioRxiv, arXiv and Google Scholar. A first PubMed search did not find a study that scores catalogue variants with protein language models zero-shot, but PubMed indexes machine-learning work poorly, so novelty is NOT established; see docs/PREPRINT_READINESS.md.]

## Methods

**Data.** Missense variants of the WHO catalogue of *M. tuberculosis* mutations, 3rd edition (Web Annex C; [IRIS 10665/387993](https://iris.who.int/handle/10665/387993)). Resistant: final grade 1 or 2; susceptible: grade 4 or 5; grade 3 (uncertain) excluded, because most of those variants are unobserved rather than benign. Genes with at least 5 variants per class were kept (*pncA*, *rpoB*, *gyrA*, *gyrB*, *embB*). The catalogue lists a variant once per drug; merging gives 403 unique variants and no variant had conflicting classes across drugs. The wild-type residue of every variant was checked against UniProt; this identified the *rpoB* legacy numbering (UniProt = legacy + 6). The prospective set contains variants that were uncertain or ungraded in the 1st-edition (2021) catalogue and graded in the 3rd edition (94 resistant, 13 susceptible, mostly *pncA*).

**Scores.** ESM-2 (8M, 35M, 150M, 650M) by masked marginals: LLR = log p(mutant) - log p(wild type) at the masked position; sequences longer than 1,022 residues use a 1,000-residue window around the position. The entropy of the masked distribution is the position-only baseline. Evo 2 7B (hosted NVIDIA API): for each variant the codon with the fewest nucleotide changes from the wild-type codon, a 4,096 nt window in coding orientation from H37Rv (NC_000962.3), score = sum of log p(base) of the mutant minus the reference. Models were used as released, with no training and no resistance labels.

**Evaluation.** AUROC of the score (higher = more deleterious) for resistant vs susceptible, per gene. Variants at one position are correlated, so 95% confidence intervals come from resampling positions with replacement within each gene (2,000 resamples). A pooled AUROC across genes mostly reflects each gene's class balance, so the summary is a gene-stratified AUROC that only counts pairs from the same gene. Differences to the baseline are paired, with the same resampling. A within-position analysis compares resistant and susceptible variants at positions that have both (exact sign test). Code: `src/preprint_analysis.py`; seeds are fixed.

## Results

**Per gene (Fig. 1a).** ESM-2 650M gave AUROC 0.88 in *pncA* (0.78-0.95), 0.91 in *rpoB* (0.79-0.97), 0.79 in *gyrA*, 1.00 in *gyrB* and 0.74 in *embB*. The intervals are wide outside *pncA* (8 to 13 resistant and 5 to 9 susceptible variants per gene); in *rpoB* there are only 6 susceptible variants. ESM-2 8M and 35M were close to chance in *gyrB*, *embB* and *rpoB*. ESM-2 150M was at chance in *rpoB* (0.48, 0.30-0.69) where 650M was not.

**Position explains most of it (Fig. 1b).** The gene-stratified AUROC was 0.62 (8M), 0.71 (35M), 0.74 (150M), 0.88 (650M), 0.78 (Evo 2 7B) and 0.83 for the position-only baseline. The paired difference to the baseline was +0.05 (-0.03 to +0.14) for 650M, -0.09 (-0.21 to +0.03) for 150M, -0.05 (-0.18 to +0.07) for Evo 2 7B and -0.21 (-0.35 to -0.05) for 8M. In *rpoB* and *embB* the baseline alone reached 0.96 and 0.99. Adding AlphaFold structure features (pLDDT, burial) to entropy raised the pooled grouped cross-validation AUROC slightly (0.77 to 0.79) but lowered the mean per-gene AUROC (0.72 to 0.61, *rpoB* excluded), so structure gives no consistent gain.

**Within the same position.** In 13 positions with both resistant and susceptible variants (12 in *pncA*, 1 in *gyrA*), the resistant allele had the more deleterious score in 11 (ESM-2 650M, p = 0.022), 10 (150M, p = 0.092) and 12 (Evo 2 7B, p = 0.003) positions. The Evo 2 7B and ESM-2 150M scores correlate weakly (Spearman 0.27, n = 403).

**Prospective variants.** On the 107 variants graded after 2021, ESM-2 150M gave AUROC 0.73 in *pncA* (35M 0.75, 8M 0.70) and 0.64 over all genes. With the threshold fixed on variants known in 2021, specificity was 1.00 and sensitivity 0.42 in *pncA*.

## Discussion

Zero-shot language models separate resistant from susceptible catalogue variants, but a position-only estimate does almost as well, and the gains of the best models over it are within the uncertainty. The practical reading is that these models encode where the protein is constrained. In *rpoB*, where resistance alleles sit at constrained positions but are tolerated, a score of damage is the wrong quantity, which fits the weak 150M result. The within-position result is the only sign of an allele-level signal, and it rests on 13 positions, 12 of them in *pncA*.

Limitations. The susceptible class is small (45 variants) and not random: grade 4/5 requires strong evidence, so those variants may sit in tolerant regions, which favours position-based scores. The labels come from a catalogue that itself used evidence correlated with structure and conservation. Only five genes and *M. tuberculosis* were studied; Evo 2 scoring used one codon per change and a whole-window sum, and only the 7B model was run; ESM-2 3B and Evo 2 40B were not. The entropy baseline is an output of ESM-2 650M, not an independent annotation. No correction was applied for comparing several models. The prospective set is small and dominated by *pncA*.

## Data and code availability

Code, scores and tables: https://github.com/amarcos20/amr-esm-probe [archive a release on Zenodo and cite the DOI here]. The WHO catalogue is distributed under CC BY-NC-SA 3.0 IGO and is cited, not redistributed in full; derived per-variant labels are included for reproducibility [CONFIRM licence compatibility]. Evo 2 was accessed through the NVIDIA hosted API; cached outputs are included.

## Competing interests / funding / acknowledgements

[TO COMPLETE BY THE AUTHOR: none known; funding; use of AI assistance in coding and drafting must be stated according to the server's policy.]

## References

[All entries to be verified against the sources before submission; none have been checked yet.]

- Lin Z, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science 2023.
- Meier J, et al. Language models enable zero-shot prediction of the effects of mutations on protein function. NeurIPS 2021.
- Brixi G, et al. Genome modelling and design across all domains of life with Evo 2. 2025.
- World Health Organization. Catalogue of mutations in *Mycobacterium tuberculosis* complex and their association with drug resistance, 3rd edition. 2025. IRIS 10665/387993.
- Jumper J, et al. Highly accurate protein structure prediction with AlphaFold. Nature 2021; Varadi M, et al. AlphaFold Protein Structure Database. NAR 2022.
