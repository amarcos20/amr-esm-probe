# Reproducing the analysis (Apptainer)

Everything in the manuscript can be regenerated inside one Apptainer image (`container/amr-esm-probe.sif`, about 490 MB, CPU only). The image holds the environment (Python 3.14.8, pinned packages, PyTorch 2.15.0 CPU, transformers 5.26.0) and a snapshot of the code, data and committed results.

## Build

```bash
container/build.sh          # needs apptainer >= 1.3 and network; writes container/amr-esm-probe.sif and its sha256
```

Unprivileged build worked with Apptainer 1.4.5. `container/build.sh` stages the tree without `.venv`, `.git`, `.env` and the WHO Excel files (they keep their own licence; the scripts download them).

## Run

`make offline`, `make rescore` and `make full` wrap these commands (the Makefile is untested on a machine without `make`; the plain commands below are the reference).

```bash
apptainer run --cleanenv container/amr-esm-probe.sif offline  out_offline   # minutes, no network, no key
apptainer run --cleanenv container/amr-esm-probe.sif rescore  out_rescore   # + ESM-2 8M/35M/150M/650M scored again on CPU (needs the weights)
apptainer run --cleanenv container/amr-esm-probe.sif full     out_full      # + WHO download, UniProt, AlphaFold, homologues; Evo 2 live if NVIDIA_API_KEY is set
```

Each run also writes `report.html` (figures and tables in one page, with the comparison result). Each run copies the image's snapshot to the output directory, runs the pipeline there, and compares every `results/*.tsv` with the one shipped in the image (`container/compare_results.py`, tolerance 1e-3 for `offline`, 5e-3 for the others). The exit code is non-zero if anything differs.

| Tier | Needs | What is recomputed | What is taken from the repository |
|---|---|---|---|
| `offline` | nothing | all tables and figures: AUROC per gene, bootstrap over positions, permutation tests, conservation analysis, position and structure controls, prospective test; the Evo 2 tables by replaying the cached API outputs | ESM-2 scores, Evo 2 API outputs (cache), UniProt homologues (cache), WHO-derived `benchmark.tsv` |
| `rescore` | model weights (network, or `--bind <dir>:/tmp/hf_home`) | the above plus the ESM-2 scores | Evo 2 cache, homologue cache |
| `full` | network; optional `NVIDIA_API_KEY` | the above plus the WHO tables, sequences, genomic DNA, homologues, AlphaFold structures; Evo 2 only if the key is given (`export APPTAINERENV_NVIDIA_API_KEY=...` before running; this keeps the key off the command line) | the 1st-edition WHO file, if absent (see below) |

ESM-2 weights are pinned to the Hub revisions in `src/pins.py`.

## Verified on 2026-12-16

- `offline`: 21 result tables regenerated from the stored scores, 0 differences (tolerance 1e-3); the HTML report is produced.
- `rescore`: the ESM-2 8M/35M/150M/650M scores recomputed inside the container are bit-for-bit identical to the committed ones (maximum difference 0.0 in every column), and all 20 downstream tables match (tolerance 5e-3). So the container environment reproduces the original scoring.
- `full` (downloads from scratch, live Evo 2) has not been run end to end.
- `container/installed_freeze.txt` is the exact package list inside the image (`requirements.lock.txt` pins the analysis packages; the torch and transformers dependencies were resolved at build time and are recorded here).

## What cannot be bit-for-bit reproduced

- **Evo 2** runs on the NVIDIA hosted API, not in the container. The outputs are stored in `results/evo_cache_*.json` and replayed; recomputing them needs a key and may differ slightly if the hosted model changes.
- **UniProt homologues** change over time. The snapshot of 2026-12-16 is in `data/conservation/`; `full` downloads again and the conservation tables may shift.
- **ESM-2 on CPU** can differ at the 1e-4 level between CPUs and thread counts.
- **`data/who/who1_supp.xlsx`** (WHO 1st edition supplement) has no download script. The derived `data/who/prospetivo_join.tsv` is committed and used instead.

## Provenance gaps found while building the container

- `requirements.txt` pinned numpy 2.4.6 and scipy 1.17.1, but the environment that produced the tables used numpy 2.5.5 and scipy 1.18.1. The container follows the environment (`container/requirements.lock.txt`); `requirements.txt` should be treated as a loose list.
- The environment that produced the committed ESM-2 scores was not recorded. The `rescore` tier tests whether the container reproduces them.
