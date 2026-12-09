"""Descarrega o Anexo C (lista simplificada de mutações graduadas) da 3.ª edição do catálogo da OMS (IRIS, 10665/387993)."""
import urllib.request
from pathlib import Path
out = Path(__file__).resolve().parents[1] / "data/who/who3_annexC.xlsx"
out.parent.mkdir(parents=True, exist_ok=True)
urllib.request.urlretrieve("https://iris.who.int/server/api/core/bitstreams/2a68c6ec-3d79-4698-ae19-3b9165d2ef80/content", out)
print(out, out.stat().st_size, "bytes")
