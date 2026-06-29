#!/usr/bin/env python3
"""
generate_all_biplot_figures_annotated_.py

Python counterpart of the public R reproducibility workflow for the PCA-biplot
manuscript. The program reproduces the population eigensystems, biplot
coordinates, pairwise projected angles, explained inertia, the additional
Scenario C/G controls, and the appropriate correlation-PCA case used in SM4.

The script is deliberately verbose and commented so that readers can both
reproduce the published results and adapt the workflow to their own covariance
or correlation matrix.

Required packages
-----------------
numpy, pandas, matplotlib, openpyxl
"""
from __future__ import annotations
import math
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ZERO_TOL = 1e-10
PLANES = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
PAIRS = list(combinations(range(4),2))

# Fixed population eigensystems. Fixed bases are essential when eigenvalues are
# repeated, because the eigenspace is unique but its individual basis vectors
# are not.
B_Q=np.array([
[-0.48298417, 0.87001419, 0.08950150, 0.04232129],
[-0.14493514,-0.13169650, 0.03464186, 0.98002540],
[ 0.19435098, 0.20185278,-0.95574360, 0.08965108],
[ 0.84139634, 0.43010092, 0.27810715, 0.17240016]])
SCENARIOS={
'A':dict(prefix='X',target='Sigma_A',lam=np.array([80.,50.,20.,5.]),Q=np.array([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]],float)),
'B':dict(prefix='Z',target='R_B',lam=np.ones(4),Q=B_Q),
'C':dict(prefix='X',target='Sigma_C',lam=np.repeat(63.245553203368,4),Q=np.eye(4)),
'E':dict(prefix='X',target='Sigma_E',lam=np.array([100.,30.,20.,5.]),Q=np.array([[0,0,0,1],[0,0,1,0],[0.53452248,-0.84515425,0,0],[0.84515425,0.53452248,0,0]],float)),
'F':dict(prefix='Z',target='R_F',lam=np.array([1.5,1.,1.,.5]),Q=np.array([[0,1,0,0],[0,0,1,0],[1/math.sqrt(2),0,0,-1/math.sqrt(2)],[1/math.sqrt(2),0,0,1/math.sqrt(2)]],float)),
'G':dict(prefix='X',target='Sigma_G',lam=63.245553203368*np.array([1.5,1.,1.,.5]),Q=np.array([[0,1,0,0],[0,0,1,0],[1/math.sqrt(2),0,0,-1/math.sqrt(2)],[1/math.sqrt(2),0,0,1/math.sqrt(2)]],float)),
}

def validate_matrix(M:np.ndarray, name='M', tol=1e-8)->None:
    """Validate the elementary conditions required of a PCA target matrix."""
    M=np.asarray(M,float)
    if M.ndim!=2 or M.shape[0]!=M.shape[1]: raise ValueError(f'{name} must be square')
    if not np.allclose(M,M.T,atol=tol): raise ValueError(f'{name} must be symmetric')
    if np.linalg.eigvalsh(M).min() < -tol: raise ValueError(f'{name} must be positive semi-definite')

def orient_columns(Q:np.ndarray)->np.ndarray:
    """Apply a deterministic sign convention; eigenvector signs are arbitrary."""
    Q=Q.copy()
    for k in range(Q.shape[1]):
        if Q[:,k].sum()<0: Q[:,k]*=-1
    return Q

def eigensystem(M:np.ndarray):
    """Return eigenvalues/eigenvectors in descending eigenvalue order."""
    validate_matrix(M)
    lam,Q=np.linalg.eigh(M); idx=np.argsort(lam)[::-1]
    return lam[idx],orient_columns(Q[:,idx])

def coordinates(lam,Q,plane):
    """Variable principal coordinates sqrt(lambda_k) q_jk in a 2-D PC plane."""
    return Q[:,plane]*np.sqrt(lam[list(plane)])

def angle(u,v):
    """Projected angle and cosine. Return NaN if either projected vector is zero."""
    nu=np.linalg.norm(u); nv=np.linalg.norm(v)
    if nu<ZERO_TOL or nv<ZERO_TOL: return np.nan,np.nan
    c=float(np.clip(np.dot(u,v)/(nu*nv),-1,1))
    return math.degrees(math.acos(c)),c

def plane_label(pl): return f'PC{pl[0]+1}-PC{pl[1]+1}'
def variable_name(sc,j): return f"{SCENARIOS[sc]['prefix']}_{j+1}"

def export_tables(out:Path)->None:
    """Generate the stable numerical output interface used by the supplements."""
    out.mkdir(parents=True,exist_ok=True)
    cr=[]; ar=[]; ir=[]; ev=[]; evec=[]
    for sc,S in SCENARIOS.items():
        for k,x in enumerate(S['lam']): ev.append([sc,S['target'],f'PC{k+1}',x])
        for j in range(4):
            for k in range(4): evec.append([sc,S['target'],variable_name(sc,j),f'PC{k+1}',S['Q'][j,k]])
        for pl in PLANES:
            C=coordinates(S['lam'],S['Q'],pl); lab=plane_label(pl)
            for j in range(4): cr.append([sc,S['target'],lab,variable_name(sc,j),C[j,0],C[j,1]])
            for i,j in PAIRS:
                a,c=angle(C[i],C[j]); ar.append([sc,S['target'],lab,variable_name(sc,i),variable_name(sc,j),a,c,'ud' if np.isnan(a) else f'{a:.1f}'])
            ir.append([sc,S['target'],lab,S['lam'][list(pl)].sum(),100*S['lam'][list(pl)].sum()/S['lam'].sum()])
    coord=pd.DataFrame(cr,columns=['scenario','target_matrix','plane','variable','x_coordinate','y_coordinate'])
    angles=pd.DataFrame(ar,columns=['scenario','target_matrix','plane','var1','var2','angle_deg','cos','angle_label'])
    inertia=pd.DataFrame(ir,columns=['scenario','target_matrix','plane','raw_amount','percentage'])
    eigval=pd.DataFrame(ev,columns=['scenario','target_matrix','PC','eigenvalue'])
    eigvec=pd.DataFrame(evec,columns=['scenario','target_matrix','variable','PC','loading_q_jk'])
    coord.to_csv(out/'all_biplot_coordinates.csv',index=False)
    angles.to_csv(out/'all_pairwise_angles.csv',index=False)
    inertia.to_csv(out/'explained_inertia_by_plane.csv',index=False)
    eigval.to_csv(out/'scenario_eigenvalues.csv',index=False)
    eigvec.to_csv(out/'scenario_eigenvectors.csv',index=False)
    # Main-text planes are PC1-PC2 for A/B and E/F.
    main_sc=['A','B','E','F']; main_coord=coord[(coord.scenario.isin(main_sc))&(coord.plane=='PC1-PC2')]
    main_angle=angles[(angles.scenario.isin(main_sc))&(angles.plane=='PC1-PC2')]
    main_coord.to_csv(out/'main_text_biplot_coordinates.csv',index=False)
    main_angle.to_csv(out/'main_text_pairwise_angles.csv',index=False)
    cg_coord=coord[coord.scenario.isin(['C','G'])]; cg_angle=angles[angles.scenario.isin(['C','G'])]
    cg_coord.to_csv(out/'scenario_C_F_biplot_coordinates.csv',index=False)
    cg_angle.to_csv(out/'scenario_C_F_pairwise_angles.csv',index=False)
    eigval[eigval.scenario.isin(['C','G'])].to_csv(out/'scenario_C_F_eigenvalues.csv',index=False)
    eigvec[eigvec.scenario.isin(['C','G'])].to_csv(out/'scenario_C_F_eigenvectors.csv',index=False)
    # Scenario C under two admissible bases of the isotropic target.
    acr=[]; aar=[]
    for bname,Q in [('coordinate_aligned',np.eye(4)),('rotated_admissible',B_Q)]:
        C=coordinates(SCENARIOS['C']['lam'],Q,(0,1))
        for j in range(4): acr.append(['C',bname,'Sigma_C','PC1-PC2',f'X_{j+1}',C[j,0],C[j,1]])
        for i,j in PAIRS:
            a,c=angle(C[i],C[j]); aar.append(['C',bname,'Sigma_C','PC1-PC2',f'X_{i+1}',f'X_{j+1}',a,c,'ud' if np.isnan(a) else f'{a:.1f}'])
    pd.DataFrame(acr,columns=['scenario','basis','target_matrix','plane','variable','x_coordinate','y_coordinate']).to_csv(out/'scenario_C_alternative_basis_coordinates.csv',index=False)
    pd.DataFrame(aar,columns=['scenario','basis','target_matrix','plane','var1','var2','angle_deg','cos','angle_label']).to_csv(out/'scenario_C_alternative_basis_angles.csv',index=False)
    # One workbook mirrors the principal CSV tables.
    with pd.ExcelWriter(out/'PCA_biplot_numeric_tables_.xlsx',engine='openpyxl') as xw:
        for name,df in [('coordinates',coord),('angles',angles),('inertia',inertia),('eigenvalues',eigval),('eigenvectors',eigvec),('main_coordinates',main_coord),('main_angles',main_angle)]:
            df.to_excel(xw,sheet_name=name[:31],index=False)

def export_sm4(out:Path)->None:
    """Reproduce the appropriately specified correlation-PCA case in SM4."""
    R=np.array([[1,.778,.082,.465],[.778,1,.598,.834],[.082,.598,1,.825],[.465,.834,.825,1.]])
    lam,Q=eigensystem(R); G=Q*np.sqrt(lam); names=['Height','Leaf area','Chlorophyll','Biomass']
    C=G[:,:2]
    eig=pd.DataFrame({'PC':[f'PC{i}' for i in range(1,5)],'eigenvalue':lam,'inertia_percent':100*lam/lam.sum(),'cumulative_percent':100*np.cumsum(lam)/lam.sum(),'gap_to_next':list(lam[:-1]-lam[1:])+[np.nan]})
    coord=pd.DataFrame({'variable':names,'PC1':C[:,0],'PC2':C[:,1]}); coord['projected_length']=np.linalg.norm(C,axis=1); coord['squared_length']=coord.projected_length**2
    rows=[]
    for i,j in PAIRS:
        ip=float(C[i]@C[j]); a,c=angle(C[i],C[j]); rows.append([names[i],names[j],R[i,j],ip,a,abs(ip-R[i,j])])
    diag=pd.DataFrame(rows,columns=['variable_1','variable_2','target_r','projected_inner_product','angle_deg','absolute_error'])
    eig.to_csv(out/'SM4_eigenvalues.csv',index=False); coord.to_csv(out/'SM4_PC1_PC2_coordinates.csv',index=False); diag.to_csv(out/'SM4_projected_diagnostics.csv',index=False)
    with pd.ExcelWriter(out/'SM4_numeric_tables_appropriate_correlation_PCA_.xlsx',engine='openpyxl') as xw:
        eig.to_excel(xw,sheet_name='eigenvalues',index=False); coord.to_excel(xw,sheet_name='coordinates',index=False); diag.to_excel(xw,sheet_name='diagnostics',index=False)

def plot_atlas(out:Path)->None:
    """Write publication-neutral PNG/PDF biplot panels for all scenarios/planes."""
    figdir=out/'figures'; figdir.mkdir(exist_ok=True)
    for sc,S in SCENARIOS.items():
        for pl in PLANES:
            C=coordinates(S['lam'],S['Q'],pl)
            fig,ax=plt.subplots(figsize=(5.2,5.2)); ax.axhline(0,lw=.7); ax.axvline(0,lw=.7)
            for j,(x,y) in enumerate(C):
                ax.arrow(0,0,x,y,length_includes_head=True,head_width=max(np.max(np.abs(C))*.025,.015),linewidth=1)
                ax.text(x*1.07,y*1.07,variable_name(sc,j),ha='center',va='center')
            ax.set_xlabel(f'PC{pl[0]+1}'); ax.set_ylabel(f'PC{pl[1]+1}'); ax.set_title(f'Scenario {sc}: {plane_label(pl)}'); ax.set_aspect('equal',adjustable='datalim'); ax.grid(alpha=.2)
            fig.tight_layout(); stem=f'Scenario_{sc}_{plane_label(pl).replace("-","_")}'
            fig.savefig(figdir/f'{stem}.png',dpi=200); fig.savefig(figdir/f'{stem}.pdf'); plt.close(fig)

def generate_user_biplot_atlas(M, matrix_type='cov', variable_names=None, planes=None, output_dir='generated_user_figures'):
    """Adaptable entry point for a reader's own covariance/correlation matrix."""
    M=np.asarray(M,float); lam,Q=eigensystem(M); p=M.shape[0]
    if variable_names is None: variable_names=[f'{"X" if matrix_type=="cov" else "Z"}_{j+1}' for j in range(p)]
    if planes is None: planes=list(combinations(range(min(p,4)),2))
    out=Path(output_dir); out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for pl in planes:
        C=coordinates(lam,Q,pl)
        for j in range(p): rows.append([plane_label(pl),variable_names[j],C[j,0],C[j,1]])
    pd.DataFrame(rows,columns=['plane','variable','x_coordinate','y_coordinate']).to_csv(out/'user_biplot_coordinates.csv',index=False)
    return lam,Q

def main():
    out=Path(__file__).resolve().parents[1]/'Outputs'
    export_tables(out); export_sm4(out); plot_atlas(out)
    print(f'Python outputs written to: {out}')

if __name__=='__main__': main()


# -----------------------------------------------------------------------------
# Claim-admissibility diagnostic
# -----------------------------------------------------------------------------
def evaluate_claim_admissibility(
    full_relationship,
    projected_relationship,
    tolerance,
    *,
    target_aligned=True,
    spectral_identifiable=True,
    pair_labels=None,
):
    """Evaluate the claim-specific admissibility criterion from the manuscript.

    Parameters
    ----------
    full_relationship, projected_relationship : array-like
        Full-space and displayed relationships for the prespecified pairs.
    tolerance : float
        Non-negative scientifically stated maximum discrepancy.
    target_aligned, spectral_identifiable : bool
        Results of the target and spectral checks.
    pair_labels : sequence, optional
        Labels for the claim-relevant pairs.
    """
    full = np.asarray(full_relationship, dtype=float)
    projected = np.asarray(projected_relationship, dtype=float)
    if full.shape != projected.shape:
        raise ValueError("full and projected relationships must have equal shape")
    if tolerance < 0:
        raise ValueError("tolerance must be non-negative")
    discrepancy = np.abs(projected - full)
    if pair_labels is None:
        pair_labels = list(range(discrepancy.size))
    max_discrepancy = float(np.max(discrepancy))
    critical = [pair_labels[i] for i in np.flatnonzero(discrepancy == max_discrepancy)]
    projection_adequate = max_discrepancy <= tolerance
    failures = []
    if not target_aligned:
        failures.append("target misalignment")
    if not spectral_identifiable:
        failures.append("spectral non-identifiability")
    if not projection_adequate:
        failures.append("projection inadequacy")
    return {
        "admissible": bool(target_aligned and spectral_identifiable and projection_adequate),
        "target_aligned": bool(target_aligned),
        "spectral_identifiable": bool(spectral_identifiable),
        "projection_adequate": bool(projection_adequate),
        "tolerance": float(tolerance),
        "maximum_discrepancy": max_discrepancy,
        "mean_discrepancy": float(np.mean(discrepancy)),
        "critical_pairs": critical,
        "failures": failures,
    }
