# Reprodução da análise num container Apptainer. Uso: make build && make offline
SIF      := container/amr-esm-probe.sif
HF_CACHE ?= $(HOME)/.cache/huggingface
APPTAINER_RUN = apptainer run --cleanenv

.PHONY: build offline rescore full clean help
help:
	@echo "make build     # constrói $(SIF) (precisa de rede, ~10 min)"
	@echo "make offline   # refaz tabelas e figuras a partir dos scores guardados (minutos, sem rede nem chave)"
	@echo "make rescore   # + refaz os scores ESM-2 no CPU (descarrega ~3 GB de pesos na primeira vez)"
	@echo "make full      # + descarrega tudo de raiz; Evo 2 ao vivo se NVIDIA_API_KEY estiver definida"
	@echo "Resultados e relatório: out_<nível>/report.html"

build:
	container/build.sh

$(SIF):
	$(MAKE) build

offline: $(SIF)
	$(APPTAINER_RUN) $(SIF) offline out_offline

rescore: $(SIF)
	mkdir -p $(HF_CACHE)
	$(APPTAINER_RUN) --bind $(HF_CACHE):/tmp/hf_home $(SIF) rescore out_rescore

# A chave passa por variável de ambiente (APPTAINERENV_*), não na linha de comandos.
full: $(SIF)
	mkdir -p $(HF_CACHE)
	$(if $(NVIDIA_API_KEY),APPTAINERENV_NVIDIA_API_KEY=$(NVIDIA_API_KEY)) \
	  $(APPTAINER_RUN) --bind $(HF_CACHE):/tmp/hf_home $(SIF) full out_full

clean:
	rm -rf out_offline out_rescore out_full
