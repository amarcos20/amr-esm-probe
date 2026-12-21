# Preprint skeleton and the rules behind it

Written 2026-12-21 for the bioRxiv submission of `manuscript/manuscript.md`. Every rule is labelled by where it comes from:

- **[bioRxiv]**: stated on biorxiv.org (submit-a-manuscript, about, FAQ), read on 2026-12-21.
- **[convention]**: not required by bioRxiv; this is how papers in the field are written (IMRaD), and what reviewers and the target journal expect.
- **[check]**: from memory or secondary sources; verify before relying on it.

## Rules you need to know before writing

1. **bioRxiv prescribes no section order, title length or abstract length** [bioRxiv: not stated]. The structure below is convention, shaped for a later submission to *Bioinformatics*.
2. **Scope risk [bioRxiv].** The FAQ says simple automated analyses of public data, sequence alignments and database searches are "generally not sufficient", and that computational papers must be full research papers with methods and results. This paper scores a curated catalogue with public models, so the screeners can ask what is new. The abstract and introduction must state the question, the controls (position-only baseline, permutation test, conservation baseline, prospective set) and the negative result as the contribution, not "we scored variants".
3. **One article category and one subject area [bioRxiv].** Category: *New Results*. Subject area: *Bioinformatics* (only one allowed).
4. **AI use must be detailed in the manuscript [bioRxiv]**, and AI tools cannot be authors. No wording is prescribed, so write one plain paragraph under Declarations: which tool, for what (code, drafting), and that you checked the output and are responsible for it.
5. **Co-author approval [bioRxiv].** At submission you confirm that all co-authors approved. If a supervisor is named, they must agree before the preprint is public. Preprints cannot be removed, only withdrawn.
6. **Funding is entered as submission metadata [bioRxiv]** (funder, grant number), but also state it in the paper [convention].
7. **Licence [bioRxiv]:** you keep copyright and choose CC BY, CC BY-NC, CC BY-ND, CC BY-NC-ND, CC0 or no reuse. The WHO data is CC BY-NC-SA 3.0 IGO, so check that your choice is compatible before publishing `data/who/benchmark.tsv` [check; not legal advice].
8. **Format [bioRxiv]:** a single PDF is the simplest route. LaTeX must be converted to PDF by you. Figures can be TIFF, EPS, JPEG or GIF. Supplements are posted as is. Convert the Markdown with pandoc, or write it in Word.
9. **Language [bioRxiv]:** English. ORCID is not stated as required, but is conventional [convention].
10. **No declarations are mandatory on the site [bioRxiv: not stated]** for competing interests, ethics, data availability or author contributions. Include them anyway: journals ask for them and reviewers read them [convention].
11. **Not allowed [bioRxiv]:** posting a paper already accepted by a journal; posting the same preprint on bioRxiv and medRxiv; dual-use content that could endanger health. Resistance-variant scoring is defensive, and the paper should say it does not describe how to engineer resistance.

## Skeleton

Mapped to the existing draft. Status: **done** (draft text exists), **partial**, **yours** (only you can supply it).

| # | Section | What goes in it | Convention | Status |
|---|---|---|---|---|
| 0 | **Title** | The finding, not the topic. Current title already states it | one sentence, no abbreviations | done |
| 0 | **Authors, affiliations, ORCID, corresponding author** | Who, where, contact | all authors approved [bioRxiv] | **yours** |
| 1 | **Abstract** | Question, data, method, result with 2 or 3 numbers and CIs, limit, availability | structured for *Bioinformatics* (Motivation, Results, Availability) [check]; otherwise a single paragraph of about 200 to 250 words | done (unstructured) |
| 2 | **Keywords** | 4 to 6 terms | | **yours** |
| 3 | **Introduction** | Problem (WHO catalogue has unclassified variants), what language models claim, the gap, your question, what you did, in one paragraph each | end with the question, not the results | done |
| 3b | **Related work** | Supervised TB resistance predictors; zero-shot variant-effect models; Evo and ESM uses in AMR (Tai 2026, Pearce 2026) | state novelty honestly | partial: read both leads in full |
| 4 | **Methods** | 4.1 Benchmark and labels (WHO grades 1/2 vs 4/5; 403 variants, 5 genes). 4.2 Models (ESM-2 sizes, Evo 2 7B and 40B) and scoring (masked marginals, codon choice). 4.3 Baselines (position entropy, conservation). 4.4 Statistics (stratified AUROC, bootstrap over positions, permutation test, Holm). 4.5 Prospective set | enough to reproduce without the code | done |
| 5 | **Results** | One subsection per claim, each with a figure or table: models separate R from S; position explains most of it; permutation test; within-position effect; conservation baseline; prospective set | numbers must match `results/*.tsv` | done |
| 6 | **Discussion** | What it means, why position dominates, limits (5 genes, few S variants, one codon per change, labels), what you do not claim | limits in their own paragraph | done |
| 7 | **Conclusion** | 2 or 3 sentences | optional | partial |
| 8 | **Data and code availability** | Repository URL, tagged release, Zenodo DOI, container and `make offline`, data sources and their licences, what is not redistributed | | partial: needs release and DOI |
| 9 | **Declarations** | Competing interests; funding; author contributions (CRediT roles); use of AI tools; ethics (not applicable: public data, no human subjects); acknowledgements | AI paragraph required by bioRxiv | **yours** |
| 10 | **References** | Verified author lists and DOIs | | partial: Meier, TB-AMRpred and Spectra authors unverified |
| 11 | **Figures and tables** | Numbered, with self-contained legends | | done (5 figures) |
| 12 | **Supplement** | Per-gene tables, extra controls, model list with revisions | posted as is [bioRxiv] | partial |

## Order of work from here

1. Decide authors and supervisor, then get their approval (rule 5).
2. Read Tai 2026 and Pearce 2026 in full and finish the related work.
3. Verify the three unverified references and complete author lists.
4. Write the AI-use paragraph and the other declarations (rules 4 and 6).
5. Check the data licence against the licence you choose (rule 7).
6. Tag a release and get the Zenodo DOI, then fill section 8.
7. Reread the abstract and introduction against rule 2.
8. Build the PDF, check every number against `results/*.tsv`, then submit.
