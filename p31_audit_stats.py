
# ===== p31_audit_stats.py : revised p-values and injection-recovery =====
from statsmodels.stats.proportion import proportion_confint as pci
REV=[]
for e,o in obs.items():
    r=dict(experiment=e,sample=LABEL[e],MF_stat=o['stat'],MF_max_ppm=o['ppm'])
    for nm,x in [('extended_indep',null_e),('synthetic',syn),('old_overlap',null_old)]:
        k=int(np.sum(x>=o['stat'])); N=len(x); p=(k+1)/(N+1); lo,hi=pci(k+1,N+1,method='beta')
        r.update({f'p_{nm}':p,f'p_{nm}_CI95_lo':lo,f'p_{nm}_CI95_hi':hi,f'N_{nm}':N})
    r['thr95_extended']=np.quantile(null_e,.95); r['thr95_synthetic']=np.quantile(syn,.95)
    r['thr99_extended']=np.quantile(null_e,.99); r['thr99_synthetic']=np.quantile(syn,.99)
    r['exceeds_thr95_both']=bool(o['stat']>max(r['thr95_extended'],r['thr95_synthetic']))
    REV.append(r)
PV=pd.DataFrame(REV)
# bootstrap CI of thresholds (windows are independent -> ordinary bootstrap over windows)
rb=np.random.default_rng(SEED+2)
THRCI={nm:np.percentile([np.quantile(rb.choice(x,len(x)),q) for _ in range(2000)],[2.5,97.5]) for nm,x in [('ext95',null_e)] for q in [.95]}
THRCI['ext99']=np.percentile([np.quantile(rb.choice(null_e,len(null_e)),.99) for _ in range(2000)],[2.5,97.5])
THR_DEC=np.quantile(syn,.95)     # decision threshold used for injection-recovery (largest validated null)
# ---------- injection-recovery on independent noise windows ----------
def t2_for(fwhm):
    k=np.argmin(abs(fw-fwhm)); assert abs(fw[k]-fwhm)<0.1, f'template FWHM {fw[k]:.2f} Hz cannot reach target {fwhm} Hz'
    return T2s[k]
LWS={'3.3 Hz (F-like)':3.27,'6.5 Hz (2x)':6.5,'13 Hz (4x)':13.0}
TPL={k:ctemplate(t2_for(v)) for k,v in LWS.items()}
KER=np.conj(Tk[::-1])
def seg_stat(Z,sd,seg): return (np.abs(np.convolve(Z[seg[0]-hw:seg[-1]+hw+1],KER,'valid'))/(Tn*sd)).max()
AMPS=np.arange(1.0,12.01,0.5)
def inj(segset,lwkey,phase_mode,pos_mode,rng):
    T=TPL[lwkey]; kt=int(np.argmax(T.real)); L=len(segset); H=np.zeros((len(AMPS),L),bool)
    for j,(Zsrc,sd,seg) in enumerate(segset):
        ext=np.arange(seg[0]-hw,seg[-1]+hw+1); Zseg=Zsrc[ext]
        c= len(seg)//2 if pos_mode=='centre' else int(rng.integers(20,len(seg)-20))
        ph={'0 deg':0.0,'90 deg':np.pi/2,'random':rng.uniform(0,2*np.pi)}[phase_mode]
        line=T[np.arange(len(ext))-(c+hw)+kt]*np.exp(1j*ph)*sd
        for i,A in enumerate(AMPS):
            H[i,j]=(np.abs(np.convolve(Zseg+A*line,KER,'valid'))/(Tn*sd)).max()>THR_DEC
    return H
def a_at(curve,target):
    if not (curve>=target).any(): return np.nan
    i=int(np.argmax(curve>=target)); 
    if i==0: return AMPS[0]
    return AMPS[i-1]+(target-curve[i-1])*(AMPS[i]-AMPS[i-1])/(curve[i]-curve[i-1])
SEG_ALL=[(D[e]['Zc'],D[e]['sd'],seg) for e,seg in SEGS_E]
SEG_SB=[(D[e]['Zc'],D[e]['sd'],seg) for e,seg in SEGS_E if e in ('S/1','BYASSINE/1')]
CONDS=[('all6',k,'random','uniform') for k in LWS]+[('all6','3.3 Hz (F-like)','random','centre'),('all6','3.3 Hz (F-like)','0 deg','centre'),
       ('all6','3.3 Hz (F-like)','90 deg','centre'),('S+blank',  '3.3 Hz (F-like)','random','uniform'),('S+blank','13 Hz (4x)','random','uniform')]
rin=np.random.default_rng(SEED+3); INJ=[]; CURVES={}
for pool,lw,phm,pos in CONDS:
    sset=SEG_ALL if pool=='all6' else SEG_SB
    H=inj(sset,lw,phm,pos,rin); P=H.mean(1); k=H.sum(1); n=H.shape[1]
    ci=np.array([pci(int(x),n,method='wilson') for x in k])
    bs=[]; 
    for _ in range(1000):
        cc=H[:,rin.integers(0,n,n)].mean(1); bs.append((a_at(cc,.5),a_at(cc,.95)))
    bs=np.array(bs)
    key=f'{pool} | {lw} | phase {phm} | position {pos}'; CURVES[key]=(P,ci)
    INJ.append(dict(condition=key,noise_pool=pool,n_independent_windows=n,linewidth=lw,phase=phm,position=pos,
        A50_sd=a_at(P,.5),A50_CI95=f'{np.nanpercentile(bs[:,0],2.5):.2f}-{np.nanpercentile(bs[:,0],97.5):.2f}',
        A95_sd=a_at(P,.95),A95_CI95=f'{np.nanpercentile(bs[:,1],2.5):.2f}-{np.nanpercentile(bs[:,1],97.5):.2f}',
        false_positive_rate_A0=np.nan))
INJ=pd.DataFrame(INJ)
