#!/usr/bin/env bash
# Corre dentro do container. Uso: run_pipeline.sh [offline|rescore|full] [dir_de_saída]
#   offline : refaz TODAS as tabelas e figuras a partir dos scores guardados (sem rede, minutos).
#             O Evo 2 é repetido em modo "replay" a partir das caches (sem chave).
#   rescore : offline + refaz os scores ESM-2 (8M, 35M, 150M, 650M) no CPU (precisa dos pesos: rede ou HF_HOME ligado).
#   full    : rescore + descarga do catálogo da OMS, UniProt, AlphaFold, homólogos; Evo 2 ao vivo se NVIDIA_API_KEY existir.
# No fim compara os resultados com os que vêm na imagem (container/compare_results.py).
set -euo pipefail
TIER=${1:-offline}; OUT=${2:-$PWD/amr_repro_$TIER}
SRC=/opt/amr-esm-probe
case "$TIER" in offline|rescore|full) ;; *) echo "nível desconhecido: $TIER"; exit 2;; esac
rm -rf "$OUT"; mkdir -p "$OUT"; cp -a "$SRC"/. "$OUT"/; cd "$OUT"
mkdir -p figures results
run() { echo; echo "### $*"; "$@"; }

if [ "$TIER" = full ]; then
  rm -rf data/conservation && mkdir -p data/conservation                 # refaz os homólogos a partir do UniProt
  run python src/who_download.py
  run python src/who_parse.py
  run python src/who_fetch.py
  if [ -f data/who/who1_supp.xlsx ]; then run python src/who_prospective.py
  else echo "AVISO: data/who/who1_supp.xlsx (1.ª edição) não tem script de descarga; usa-se data/who/prospetivo_join.tsv da imagem."; fi
  run python src/evo_fetch_dna.py
  run python src/fetch.py
  run python src/score.py
fi
if [ "$TIER" != offline ]; then
  run python src/who_score.py
  echo; echo "### ESM_EXTRA=650M python src/who_score.py"; ESM_EXTRA=650M python src/who_score.py
fi

run python src/analyze.py
run python src/who_analyze.py
run python src/who_controls.py
for f in results/evo_scores_*.tsv; do                                       # replay (ou ao vivo no nível full com chave)
  m=${f#results/evo_scores_}; m=${m%.tsv}
  if [ "$TIER" = full ] && [ -n "${NVIDIA_API_KEY:-}" ]; then rm -f "results/evo_cache_${m}_4096.json"; fi
  run python src/evo_score.py "$m" 4096
done
run python src/evo_analyze.py
run python src/preprint_analysis.py
run python src/permutation_test.py
run python src/conservation_scores.py
run python src/conservation_analysis.py
run python src/preprint_figures.py

echo; echo "### comparação com os resultados incluídos na imagem"
TOL=1e-3; [ "$TIER" = offline ] || TOL=${TOL_RESCORE:-5e-3}
set +e
python container/compare_results.py "$SRC/results" "$OUT/results" --tol "$TOL" | tee "$OUT/compare.txt"
status=${PIPESTATUS[0]}
set -e
python container/make_report.py "$OUT" "$TIER" "$OUT/compare.txt" "$status"
echo "Saída em: $OUT   (abre $OUT/report.html)"
exit "$status"
