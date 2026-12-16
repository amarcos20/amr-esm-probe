"""Compara duas pastas results/: mesmos ficheiros .tsv, mesmas colunas, valores numéricos dentro da tolerância."""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("ref"); ap.add_argument("new"); ap.add_argument("--tol", type=float, default=1e-3)
a = ap.parse_args(); ref, new = Path(a.ref), Path(a.new)
bad, ok, skipped = [], 0, []
for f in sorted(ref.glob("*.tsv")):
    g = new / f.name
    if not g.exists():
        bad.append(f"{f.name}: não foi gerado"); continue
    x, y = pd.read_csv(f, sep="\t"), pd.read_csv(g, sep="\t")
    if list(x.columns) != list(y.columns) or len(x) != len(y):
        bad.append(f"{f.name}: forma/colunas diferentes ({x.shape} vs {y.shape})"); continue
    worst = 0.0; why = None
    for c in x.columns:
        if pd.api.types.is_numeric_dtype(x[c]) and pd.api.types.is_numeric_dtype(y[c]):
            d = np.nanmax(np.abs(x[c].to_numpy(float) - y[c].to_numpy(float))) if len(x) else 0.0
            if np.isnan(x[c]).sum() != np.isnan(y[c]).sum(): d = np.inf
            if d > worst: worst, why = d, c
        elif not x[c].astype(str).equals(y[c].astype(str)):
            worst, why = np.inf, c
    (ok := ok + 1) if worst <= a.tol else bad.append(f"{f.name}: diferença máx. {worst:.3g} na coluna '{why}'")
print(f"{ok} tabelas iguais (tol {a.tol}); {len(bad)} com diferenças")
for b in bad: print("  ", b)
sys.exit(1 if bad else 0)
