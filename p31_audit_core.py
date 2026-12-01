
# ===== p31_audit_core.py : revision/audit layer (reuses p31_pipeline.py sections 1-4, excludes legacy injection test) =====
import numpy as np, pandas as pd, os, re, hashlib
src=open('p31_pipeline.py').read().split('# injection-recovery')[0]
exec(src)
null_old=null.copy()
GUARD=60   # >= kernel half-width (40) + noise correlation length (~13 pts) + margin
EXT=[(150.0,20.0),(-35.0,-150.0)]      # extended signal-free regions (verified max|Y|/sd < 4.5 in all spectra)
def windows(idx,wn,guard):
    out=[];j=0
    while j+wn<=len(idx):
        seg=idx[j:j+wn]
        if np.ptp(np.diff(seg))==0: out.append(seg)
        j+=wn+guard
    return out
def build_null(regions,wn,inset=1.0,samples=P31):
    vals=[];segs=[]
    for e in samples:
        d=D[e]; s=mf(d['Zc'],d['sd']); ppm=d['ppm']
        for hi,lo in regions:
            idx=np.where((ppm<=hi-inset)&(ppm>=lo+inset))[0]
            for seg in windows(idx,wn,GUARD): vals.append(s[seg].max()); segs.append((e,seg))
    return np.array(vals),segs
null_p,_=build_null(NOISE,win_n); null_e,SEGS_E=build_null(EXT,win_n)
rs=np.random.default_rng(SEED+1); _n=4096; _t=np.arange(_n)/a0['SW_h']; _inner=np.where(abs(D['F/3']['ppm'])<=150)[0]
SYN_SPECTRA=[]
for it in range(300):
    f=(rs.standard_normal(_n)+1j*rs.standard_normal(_n))*np.exp(-np.pi*1.0*_t)
    Zs=np.fft.fftshift(np.fft.fft(np.concatenate([f,np.zeros(SI-_n)])))
    SYN_SPECTRA.append((Zs,np.std(Zs.real[_inner],ddof=1)))
def syn_null(wn,nspec=300):
    out=[]
    for Zs,sd_s in SYN_SPECTRA[:nspec]:
        s=mf(Zs,sd_s); out+= [s[seg].max() for seg in windows(_inner,wn,GUARD)]
    return np.array(out)
syn=syn_null(win_n)
