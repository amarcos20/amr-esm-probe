"""Relatório HTML autónomo (figuras embebidas) com os resultados de uma execução do pipeline.
Uso: make_report.py <dir_de_saída> <nível> <ficheiro_da_comparação> <estado_da_comparação 0|1>"""
import base64, datetime, html, platform, subprocess, sys
from pathlib import Path
import pandas as pd

out, tier, cmpf, status = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), sys.argv[4]
R = out / "results"
pd.options.display.float_format = "{:.3f}".format


def table(name, title, note=""):
    f = R / name
    if not f.exists():
        return ""
    return f"<h3>{html.escape(title)}</h3><p class=n>{html.escape(note)} <code>results/{name}</code></p>" + \
           pd.read_csv(f, sep="\t").to_html(index=False, border=0, classes="t")


def fig(name, caption):
    f = out / "figures" / name
    if not f.exists():
        return ""
    b = base64.b64encode(f.read_bytes()).decode()
    return f'<figure><img src="data:image/png;base64,{b}"><figcaption>{html.escape(caption)}</figcaption></figure>'


def freeze(pkgs=("numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "biopython", "torch", "transformers")):
    try:
        t = subprocess.run([sys.executable, "-m", "pip", "freeze"], capture_output=True, text=True).stdout.splitlines()
        return [l for l in t if l.split("==")[0].lower() in pkgs]
    except Exception:
        return []


ok = status == "0"
cmp_txt = cmpf.read_text() if cmpf.exists() else "(sem comparação)"
body = f"""<h1>amr-esm-probe: relatório de reprodução</h1>
<p>Nível <b>{tier}</b> &middot; {datetime.datetime.now():%Y-%m-%d %H:%M} &middot; Python {platform.python_version()}</p>
<div class="box {'ok' if ok else 'bad'}"><b>{'Reprodução confirmada' if ok else 'Há diferenças em relação aos resultados de referência'}</b>
<pre>{html.escape(cmp_txt)}</pre></div>
<h2>1. Os modelos acrescentam algo à posição?</h2>
{fig('fig5_main.png', 'AUROC por gene (IC por bootstrap de posições) e AUROC estratificado por gene.')}
{table('preprint_estratificado.tsv', 'AUROC estratificado por gene', 'Só conta pares resistente/suscetível do mesmo gene.')}
{table('preprint_vs_entropia.tsv', 'Modelo menos baseline de posição (entropia ESM-2 650M)', 'Diferença pareada, bootstrap por posição.')}
{table('preprint_permutacao.tsv', 'Teste de permutação por posição', 'Troca de scores por posição; p corrigido por Holm sobre os modelos.')}
<h2>2. Baseline de conservação independente</h2>
{table('conservacao_cobertura.tsv', 'Homólogos usados por gene')}
{table('conservacao_auroc.tsv', 'AUROC estratificado das medidas')}
{table('conservacao_vs_modelos.tsv', 'Modelos contra a conservação do alinhamento')}
<h2>3. Dentro da mesma posição, por gene e prospetivo</h2>
{table('preprint_mesma_posicao.tsv', 'Alelo resistente mais deletério que o suscetível na mesma posição')}
{table('preprint_auroc_cluster.tsv', 'AUROC por gene e medida')}
{table('who_prospetivo.tsv', 'Teste prospetivo (variantes graduadas depois de 2021)')}
{table('who_controlo_posicao_estrutura.tsv', 'Controlo de posição e de estrutura (AlphaFold)')}
{fig('fig4_evo2_vs_esm.png', 'Evo 2 contra ESM-2 por gene.')}
{fig('fig3_oms_auroc.png', 'AUROC por gene e modelo (ESM-2).')}
{fig('fig1_posicao.png', 'Painel piloto: alelos de resistência ordenados dentro da sua posição.')}
<h2>Ambiente</h2><pre>{html.escape(chr(10).join(freeze()))}</pre>
<p class=n>Código, dados e licenças: ver README. Os dados do catálogo da OMS mantêm a licença CC BY-NC-SA 3.0 IGO.</p>"""
css = """body{font:15px/1.5 system-ui,sans-serif;max-width:980px;margin:2rem auto;padding:0 1rem;color:#222}
h1{font-size:1.6rem}h2{margin-top:2.2rem;border-bottom:1px solid #ddd}h3{margin:1.4rem 0 .2rem;font-size:1rem}
.t{border-collapse:collapse;font-size:.8rem}.t th,.t td{padding:2px 8px;border-bottom:1px solid #eee;text-align:right}
.t th{background:#f6f6f6}.n{color:#666;font-size:.85rem;margin:.1rem 0 .4rem}
.box{padding:.6rem 1rem;border-radius:6px}.ok{background:#e9f7ec;border:1px solid #9fd3aa}.bad{background:#fdecec;border:1px solid #e3a3a3}
pre{white-space:pre-wrap;font-size:.8rem}figure{margin:1rem 0}img{max-width:100%}figcaption{color:#666;font-size:.85rem}"""
(out / "report.html").write_text(f"<!doctype html><meta charset=utf-8><title>amr-esm-probe report</title><style>{css}</style>{body}")
print("relatório:", out / "report.html")
