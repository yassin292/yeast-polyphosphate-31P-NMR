#!/usr/bin/env python3
"""run_p31_audit.py - master script: reruns the full revised 31P audit from raw Bruker data.
Order: p31_pipeline.py (sections 1-4, via p31_audit_core) -> core -> stats -> terminal -> exports -> addenda -> final figures (p31_audit_figures.py is legacy, not run).
With --check, compares regenerated CSVs in revised/ against a pre-run snapshot (exact hash, then numeric tolerance)."""
import os, sys, glob, hashlib, shutil, time
import numpy as np, pandas as pd
STAGES=['p31_audit_core.py','p31_audit_stats.py','p31_audit_terminal.py','p31_audit_exports.py','p31_audit_addenda.py','p31_final_figures.py']
def sha(p): return hashlib.sha256(open(p,'rb').read()).hexdigest()
def main(check=True):
    ref={}
    if check and os.path.isdir('revised'):
        os.makedirs('_ref_snapshot',exist_ok=True)
        for p in glob.glob('revised/*.csv'):
            shutil.copy(p,'_ref_snapshot/'); ref[os.path.basename(p)]=sha(p)
    ns={'__name__':'__p31__'}; t0=time.time()
    for s in STAGES:
        exec(compile(open(s).read(),s,'exec'),ns); print(f'[ok] {s}  ({time.time()-t0:.1f} s)')
    rows=[]
    for nm,h in ref.items():
        new=f'revised/{nm}'; r=dict(file=nm,exists=os.path.exists(new))
        if r['exists']:
            r['identical_sha256']=(sha(new)==h)
            a=pd.read_csv(f'_ref_snapshot/{nm}'); b=pd.read_csv(new)
            r['same_shape']=a.shape==b.shape; r['same_columns']=list(a.columns)==list(b.columns)
            num=a.select_dtypes('number').columns.intersection(b.columns)
            if r['same_shape'] and len(num):
                d=np.nanmax(np.abs(a[num].to_numpy(float)-b[num].to_numpy(float))); r['max_abs_numeric_diff']=float(d)
                r['numeric_match_1e-9']=bool(np.allclose(a[num].to_numpy(float),b[num].to_numpy(float),rtol=1e-9,atol=1e-12,equal_nan=True))
            txt=a.columns.difference(num)
            r['text_match']=bool((a[txt].astype(str).values==b[txt].astype(str).values).all()) if r['same_shape'] else False
        rows.append(r)
    if rows:
        rep=pd.DataFrame(rows); rep.to_csv('revised/p31_reproducibility_check.csv',index=False); print(rep.to_string(index=False))
    return rows
if __name__=='__main__' or True:
    ROWS=main(check='--no-check' not in sys.argv)
