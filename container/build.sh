#!/usr/bin/env bash
# Constrói container/amr-esm-probe.sif a partir da árvore actual (sem .venv, .git, .env, ficheiros da OMS com licença própria).
set -euo pipefail
cd "$(dirname "$0")/.."
rm -rf container/stage && mkdir -p container/stage
rsync -a --exclude='.venv/' --exclude='.git/' --exclude='.env' --exclude='__pycache__/' \
      --exclude='container/stage/' --exclude='container/*.sif' \
      --exclude='data/who/*.xlsx' --exclude='data/who/missense_all.tsv' \
      ./ container/stage/
export APPTAINER_TMPDIR=${APPTAINER_TMPDIR:-$(mktemp -d)}
apptainer build --force container/amr-esm-probe.sif container/amr-esm-probe.def
sha256sum container/amr-esm-probe.sif | tee container/amr-esm-probe.sif.sha256
rm -rf container/stage
