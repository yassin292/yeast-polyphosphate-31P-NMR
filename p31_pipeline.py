
# ===== p31_pipeline.py : reproducible 31P analysis (Fourier 80, zgpg30) =====
import numpy as np, pandas as pd, json, os
exec(open('p31lib.py').read())          # reader, FT (TopSpin sign convention), phase()
SEED=20261130; rng=np.random.default_rng(SEED)
NOISE=[(60.0,20.0),(-40.0,-80.0)]        # signal-free noise regions, ppm (inclusive)
BASEFIT=[(80.0,12.0),(-35.0,-100.0)]     # baseline-fit regions, ppm (1st-order polynomial)
REGION22=(-20.5,-23.5)                   # search window for the -22 ppm test
REFINE={'F/3':-22.290,'GS/1':-21.578,'STMPYASSINE/1':-21.276}   # SNR>10 peaks: local p0 refinement
def msk(ppm,regs):
    m=np.zeros(len(ppm),bool)
    for hi,lo in regs: m|=(ppm<=hi)&(ppm>=lo)
    return m
def blc(ppm,X):
    mb=msk(ppm,BASEFIT); c=np.polyfit(ppm[mb],X[mb],1); return X-np.polyval(c,ppm),c
def measure(ppm,Y,center,win=0.1):
    m=np.where((ppm<=center+win)&(ppm>=center-win))[0]; k=m[np.argmax(Y[m])]
    y0,y1,y2=Y[k-1],Y[k],Y[k+1]; d=0.5*(y0-y2)/(y0-2*y1+y2); h=y1-0.25*(y0-y2)*d
    st=ppm[0]-ppm[1]; pos=ppm[k]-d*st; half=h/2; L=k
    while L>0 and Y[L]>half: L-=1
    R=k
    while R<len(Y)-1 and Y[R]>half: R+=1
    pl=ppm[L]+(ppm[L+1]-ppm[L])*(half-Y[L])/(Y[L+1]-Y[L]); pr=ppm[R-1]+(ppm[R]-ppm[R-1])*(half-Y[R-1])/(Y[R]-Y[R-1])
    return dict(k=k,shift=pos,height=h,fwhm_ppm=pl-pr)
def topspin_noise(y):
    # TopSpin 'sino' noise definition (trend-corrected); SINO = height/(2*noise)
    n=len(y); i=np.arange(n)-(n-1)/2
    return np.sqrt((np.sum(y**2)-(np.sum(y)**2+3*np.sum(i*y)**2/(n**2-1))/n)/(n-1))
# ---------- 1. load, reconstruct, compare with vendor ----------
D={}; meta=[]; vend=[]
for e in P31:
    a,p,fid,r,i=load(e); ppm=ppm_axis(p); si=int(p['SI'])
    Z=phase(ft(fid,a,si,p['LB']),p['PHC0']+180,p['PHC1'])
    v=r+1j*i; sc=np.sum(np.conj(Z)*v).real/np.sum(abs(Z)**2)
    vend.append(dict(experiment=e,sample=LABEL[e],vendor_PHC0=p['PHC0'],vendor_PHC1=p['PHC1'],scale_vendor_over_recon=sc,
        corr_real=np.corrcoef(Z.real,r)[0,1],corr_real_interior=np.corrcoef(Z.real[abs(ppm)<=170],r[abs(ppm)<=170])[0,1],corr_imag=np.corrcoef(Z.imag,i)[0,1],
        rms_resid_over_vendor_noise=np.std((sc*Z.real-r)[msk(ppm,NOISE)])/np.std(r[msk(ppm,NOISE)])))
    dp=0.0
    if e in REFINE:
        c=REFINE[e]; m=(ppm<=c+0.25)&(ppm>=c-0.25); dp=-np.rad2deg(np.angle(np.sum(Z[m]))); Z=Z*np.exp(1j*np.deg2rad(dp))
    Y,bc=blc(ppm,Z.real); Yi,_=blc(ppm,Z.imag); Zc=Y+1j*Yi
    sds=[np.std(Y[(ppm<=hi)&(ppm>=lo)],ddof=1) for hi,lo in NOISE]; sd=np.std(Y[msk(ppm,NOISE)],ddof=1)
    tsn=[topspin_noise(Y[(ppm<=hi)&(ppm>=lo)]) for hi,lo in NOISE]
    D[e]=dict(a=a,p=p,ppm=ppm,Zraw=Z,Y=Y,Zc=Zc,dp=dp,bc=bc,sd=sd,sds=sds,tsn=np.mean(tsn),r=r*1.0)
    meta.append(dict(experiment=e,sample=LABEL[e],nucleus=a.get('NUC1'),pulprog=a.get('PULPROG'),SFO1_MHz=a['SFO1'],
        TD=a['TD'],SW_Hz=a['SW_h'],SW_ppm=p['SW_p']/p['SF'],AQ_s=a['TD']/2/a['SW_h'],NS=a['NS'],D1_s=a['D'][1],
        GRPDLY=a['GRPDLY'],SI=si,LB_Hz=p['LB'],temperature_K=a.get('TE'),phase_refinement_deg=dp,
        baseline_slope=bc[0],baseline_offset=bc[1],noise_sd_region1=sds[0],noise_sd_region2=sds[1],noise_sd_pooled=sd))
META=pd.DataFrame(meta); VEND=pd.DataFrame(vend)
step=D['F/3']['ppm'][0]-D['F/3']['ppm'][1]; SF=D['F/3']['p']['SF']
# ---------- 2. instrumental line template (same truncation, filter delay, LB, zero fill) ----------
a0=D['F/3']['a']; n=4096; t=np.arange(n)/a0['SW_h']; SI=int(D['F/3']['p']['SI'])
def ctemplate(T2,n=n,t=t,SI=SI):   # bind acquisition constants (avoid later global reuse of n)
    s=np.concatenate([np.exp(-t[:n-73]/T2),np.zeros(73)])*np.exp(-np.pi*1.0*t)
    L=np.fft.fftshift(np.fft.fft(np.concatenate([s,np.zeros(SI-n)]))); return L/L.real.max()
from scipy.interpolate import CubicSpline
def fwhm_hz(y):   # FWHM from cubic-spline interpolation of the sampled line
    k=int(np.argmax(y)); x=np.arange(len(y)); lo,hi=max(k-60,0),min(k+61,len(y))
    xf=np.linspace(lo,hi-1,200001); yf=CubicSpline(x[lo:hi],y[lo:hi])(xf); a_=xf[yf>yf.max()/2]
    return (a_.max()-a_.min())*step*SF
FWHM_LIMIT=fwhm_hz(ctemplate(1e9).real)
# T2 grid: original 0.08-2 s grid (max FWHM ~5 Hz) extended down to 0.01 s so broad injected lines (6.5, 13 Hz) are reachable;
# extension only adds FWHM > 5 Hz points, so the F-like template T2F is unchanged.
T2s=np.concatenate([np.geomspace(0.01,0.0799,400),np.linspace(0.08,2,200)]); fw=np.array([fwhm_hz(ctemplate(x).real) for x in T2s])
T2F=T2s[np.argmin(abs(fw-3.27))]
TPLc=ctemplate(T2F); kc=np.argmax(TPLc.real)
# ---------- 3. peak measurements with Monte-Carlo uncertainties ----------
PEAKS=[('F/3',-22.290,'F main signal',-22.30),('F/3',1.236,'F minor signal',np.nan),('GS/1',-21.578,'GS main signal',-21.58),
       ('STMPYASSINE/1',-21.276,'STMP ring P',-21.28),('STPYASSINE/1',-5.606,'STP end-group line a',-5.60),('STPYASSINE/1',-6.237,'STP end-group line b',np.nan)]
rows=[]
for e,c,lab,pre in PEAKS:
    d=D[e]; ppm,Y,sd=d['ppm'],d['Y'],d['sd']; m0=measure(ppm,Y,c)
    mn=np.where(msk(ppm,NOISE))[0]; seg=400; res=[]
    T=np.roll(TPLc.real,200-kc)[:seg]; pp=-np.arange(seg)*step
    while len(res)<400:
        j=rng.integers(0,len(mn)-seg)
        if np.ptp(np.diff(mn[j:j+seg]))>0: continue
        mm=measure(pp,m0['height']*T+Y[mn[j:j+seg]],pp[200]); res.append((mm['shift']-pp[200],mm['height'],mm['fwhm_ppm']))
    res=np.array(res); snr=m0['height']/sd
    areas={}
    for hw in (0.15,0.2,0.3):
        w=(ppm<=c+hw)&(ppm>=c-hw); areas[hw]=Y[w].sum()*step
    w=(ppm<=c+0.2)&(ppm>=c-0.2); nw=w.sum()
    asd=np.std([Y[mn[j:j+nw]].sum()*step for j in range(0,len(mn)-nw,nw//2) if np.ptp(np.diff(mn[j:j+nw]))==0],ddof=1)
    var=(max(areas.values())-min(areas.values()))/areas[0.2]
    ok = snr>=10 and var<0.10 and areas[0.2]/asd>=10
    rows.append(dict(sample=LABEL[e],experiment=e,assignment=lab,preliminary_ppm=pre,status=('detected' if snr>=10 else 'detected (5-10 sigma, tentative)' if snr>=5 else 'not validated'),
        shift_ppm=m0['shift'],shift_sd_ppm=res[:,0].std(),height=m0['height'],height_sd=res[:,1].std(),
        fwhm_ppm=m0['fwhm_ppm'],fwhm_Hz=m0['fwhm_ppm']*SF,fwhm_sd_Hz=res[:,2].std()*SF,
        noise_sd=sd,noise_regions_ppm='+60 to +20; -40 to -80',SNR_height_over_sd=snr,
        SNR_topspin_style=m0['height']/(2*d['tsn']),
        area_window_pm0p2ppm=areas[0.2] if ok or snr>=10 else np.nan,area_sd=asd if snr>=10 else np.nan,
        area_variation_0p15_to_0p3=var if snr>=10 else np.nan,area_defensible=bool(ok),phase_refinement_deg=d['dp']))
# non-detections / upper limits
for e,c,lab in [('STPYASSINE/1',-14.03,'tentative STP signal near -14.03 ppm'),('S/1',-22.29,'S, -22 ppm region'),('BYASSINE/1',-22.29,'TE blank, -22 ppm region')]:
    d=D[e]; ppm,Y,sd=d['ppm'],d['Y'],d['sd']; m=(ppm<=c+0.3)&(ppm>=c-0.3)
    k=np.where(m)[0][np.argmax(Y[m])]
    rows.append(dict(sample=LABEL[e],experiment=e,assignment=lab,preliminary_ppm=c if 'STP' in lab else np.nan,status='not detected',
        shift_ppm=np.nan,height=np.nan,noise_sd=sd,noise_regions_ppm='+60 to +20; -40 to -80',
        local_max_ppm=ppm[k],local_max_over_sd=Y[k]/sd,threshold_3sd=3*sd,threshold_5sd=5*sd,area_defensible=False))
PK=pd.DataFrame(rows)
# ---------- 4. phase-independent matched-filter test, -22 ppm region ----------
hw=40; Tk=TPLc[kc-hw:kc+hw+1]; Tn=np.sqrt(np.sum(abs(Tk)**2))
def mf(Zc,sd):  # |complex correlation| normalised by sd -> independent of phase
    return np.abs(np.convolve(Zc,np.conj(Tk[::-1]),mode='same'))/(Tn*sd)
win_n=int(round((REGION22[0]-REGION22[1])/step))
null=[]
for e in P31:
    d=D[e]; s=mf(d['Zc'],d['sd']); ppm=d['ppm']
    for hi,lo in NOISE:
        idx=np.where((ppm<=hi-1)&(ppm>=lo+1))[0]
        for j in range(0,len(idx)-win_n,win_n//4): null.append(s[idx[j:j+win_n]].max())
null=np.array(null); THR=np.quantile(null,0.95); THR99=np.quantile(null,0.99)
obs={}
for e in ['F/3','S/1','BYASSINE/1','GS/1','STMPYASSINE/1']:
    d=D[e]; s=mf(d['Zc'],d['sd']); m=(d['ppm']<=REGION22[0])&(d['ppm']>=REGION22[1]); k=np.where(m)[0][np.argmax(s[m])]
    obs[e]=dict(stat=s[k],ppm=d['ppm'][k],p_value=(np.sum(null>=s[k])+1)/(len(null)+1))
# injection-recovery: absorptive height A (in sd units) at -22.29 ppm, random phase
amps=np.arange(0.5,8.01,0.25); DL={}
hF=PK.loc[PK.assignment=='F main signal','height'].item()
for e in ['S/1','BYASSINE/1']:
    d=D[e]; ppm=d['ppm']; k0=np.argmin(abs(ppm+22.29)); m=(ppm<=REGION22[0])&(ppm>=REGION22[1])
    curve=[]
    for A in amps:
        hit=0
        for _ in range(200):
            ph=np.exp(1j*rng.uniform(0,2*np.pi)); sh=rng.integers(-8,9)
            Zi=d['Zc']
            seg=np.roll(TPLc,k0+sh-kc)*A*d['sd']*ph
            hit+= mf(Zi+seg,d['sd'])[m].max()>THR
        curve.append(hit/200)
    curve=np.array(curve); A95=amps[np.argmax(curve>=0.95)] if (curve>=0.95).any() else np.nan
    DL[e]=dict(curve=curve,A95_sd=A95,A95_abs=A95*d['sd'],frac_of_F=A95*d['sd']/hF)
