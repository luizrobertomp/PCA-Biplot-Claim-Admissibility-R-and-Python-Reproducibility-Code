#!/usr/bin/env python3
"""Compare Python CSV outputs with archived canonical R outputs."""
from pathlib import Path
import numpy as np, pandas as pd
BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'Outputs'
REF=BASE/'Reference_R_Outputs'
TOL=1e-8
files=['all_biplot_coordinates.csv','all_pairwise_angles.csv','explained_inertia_by_plane.csv','scenario_eigenvalues.csv','scenario_eigenvectors.csv','scenario_C_F_biplot_coordinates.csv','scenario_C_F_pairwise_angles.csv','scenario_C_F_eigenvalues.csv','scenario_C_F_eigenvectors.csv','scenario_C_alternative_basis_coordinates.csv','scenario_C_alternative_basis_angles.csv','SM4_eigenvalues.csv','SM4_PC1_PC2_coordinates.csv','SM4_projected_diagnostics.csv']
failed=[]
for fn in files:
    a=pd.read_csv(OUT/fn); b=pd.read_csv(REF/fn)
    if list(a.columns)!=list(b.columns) or len(a)!=len(b): failed.append((fn,'shape/columns')); continue
    ok=True
    for c in a.columns:
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
            if not np.allclose(a[c].to_numpy(float),b[c].to_numpy(float),atol=TOL,rtol=TOL,equal_nan=True): ok=False
        elif not a[c].fillna('').astype(str).equals(b[c].fillna('').astype(str)): ok=False
    print(f'{fn}: {"PASS" if ok else "FAIL"}')
    if not ok: failed.append((fn,'values'))
if failed: raise SystemExit(f'Verification failed: {failed}')
print('All selected Python outputs agree with the archived R outputs within tolerance.')
