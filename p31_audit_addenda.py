
# ===== p31_audit_addenda.py : final-revision checks (metadata/solvent/lock, template FWHM, FPR, shift reporting) =====
from statsmodels.stats.proportion import proportion_confint as pci
# ---- 1. acquisition metadata: instrument configuration vs confirmed sample composition ----
MD=[]
for e in P31:
    a=read_jcamp(f'raw/{e}/acqus'); au=open(f'raw/{e}/audita.txt',errors='ignore').read()
    pp=open(f'raw/{e}/pulseprogram.precomp',errors='ignore').read()
    MD.append(dict(experiment=e,sample=LABEL[e],SOLVENT_parameter=a.get('SOLVENT'),
        SOLVENT_audit_trail='; '.join(re.findall(r'changed parameter F1 SOLVENT to [^>\s]+',au)) or 'none',
        SOLVENT_interpretation='software parameter set by operator; NOT evidence that D2O is present in the sample (composition not documented in the data set)',
        LOCNUC=a.get('LOCNUC'),LOCKED_flag=a.get('LOCKED'),LOCKPOW=a.get('LOCKPOW'),LOCSHFT=a.get('LOCSHFT'),
        lock_interpretation='19F lock channel recorded (instrument lock configuration); field-frequency lock does not require D2O in the sample on this configuration; LOCKED flag reported as recorded, lock stability not independently verified',
        PULPROG=a.get('PULPROG'),pulse_program_statement=('p0=p1/3 (nominal 30 deg if p1 is a calibrated 90 deg pulse)' if '"p0=p1/3"' in pp else 'not found'),
        P1_us_recorded=a['P'][1],PLW1_W_recorded=a['PLW'][1],P0_us_nominal=a['P'][1]/3,
        pulse_calibration='no nutation/90-degree calibration found in data set; P1 is a recorded parameter, actual flip angle unverified',
        TE_K_setpoint=a.get('TE'),temperature_note='setpoint only; no calibrated sample temperature',
        CPD=('waltz16' if 'waltz16' in str(a.get('CPDPRG')) else ''),D1_s=a['D'][1],NS=int(a['NS'])))
META2=pd.DataFrame(MD)
# ---- 2. achieved FWHM of every simulated / template line ----
TF=[]
def _row(name,role,target,T):
    return dict(line=name,role=role,target_FWHM_Hz=target,achieved_FWHM_Hz=fwhm_hz(T.real),deviation_Hz=fwhm_hz(T.real)-target if target==target else np.nan)
TF.append(_row('matched-filter template (fixed)','detection kernel, all tests',3.27,TPLc))
for k,v in LWS.items(): TF.append(_row(f'injected line {k}','injection-recovery signal',v,TPL[k]))
TF.append(_row('instrumental limit (T2 -> inf, LB 1 Hz, truncated FID)','resolution limit',np.nan,ctemplate(1e9)))
TFW=pd.DataFrame(TF)
TFW['kernel_points']=2*hw+1
TFW['kernel_energy_fraction']=np.where(TFW.role.str.startswith('detection'),np.sum(abs(Tk)**2)/np.sum(abs(TPLc)**2),np.nan)
TFW['note']='matched-filter kernel is FIXED at the F-like linewidth for every test; only the injected linewidth varies (mismatch lowers sensitivity for broader lines)'
# ---- 3. noise-window dependence diagnostics ----
def corr_len(e):
    d=D[e]; m=msk(d['ppm'],NOISE); y=d['Y'][m]-d['Y'][m].mean(); ac=np.correlate(y,y,'full')[len(y)-1:]; ac/=ac[0]
    return int(np.argmax(np.abs(ac)<0.05))
def fisher_ci(r,n):
    z=np.arctanh(r); s=1/np.sqrt(n-3); return np.tanh(z-1.96*s),np.tanh(z+1.96*s)
r1=np.corrcoef(null_e[:-1],null_e[1:])[0,1]; lo1,hi1=fisher_ci(r1,len(null_e)-1)
DEP=pd.DataFrame([dict(item='noise autocorrelation length (|r|<0.05), points, per spectrum',value='; '.join(f'{LABEL[e]}: {corr_len(e)}' for e in P31)),
    dict(item='window length (points)',value=win_n),dict(item='guard interval between windows (points)',value=GUARD),
    dict(item='matched-filter kernel half-width (points)',value=hw),
    dict(item='lag-1 correlation of successive window maxima (extended null)',value=f'{r1:.3f} (95% CI {lo1:.3f} to {hi1:.3f}), N={len(null_e)}'),
    dict(item='interpretation',value='windows are non-overlapping and separated by a guard interval exceeding kernel half-width plus noise correlation length; no measurable serial correlation, but full statistical independence is not proven')])
# ---- 4. empirical false-positive rates with exact (Clopper-Pearson) intervals ----
FP=[]
def fpr(name,x,thr,thr_name):
    k=int(np.sum(x>thr)); n=len(x); lo,hi=pci(k,n,method='beta')
    FP.append(dict(null_set=name,threshold=thr_name,threshold_value=thr,n_windows=n,n_exceed=k,FPR=k/n,FPR_CI95_lo=lo,FPR_CI95_hi=hi))
half=len(syn)//2; thr_trainA=np.quantile(syn[:half],.95)
fpr('synthetic noise, held-out half',syn[half:],thr_trainA,'95% quantile of other half')
fpr('experimental noise windows, all 6 spectra',null_e,THR_DEC,'decision threshold (synthetic 95%)')
fpr('experimental noise windows, all 6 spectra',null_e,np.quantile(syn,.99),'synthetic 99%')
for e in P31:
    x=np.array([v for v,(ee,_) in zip(null_e,SEGS_E) if ee==e]); fpr(f'experimental noise windows, {LABEL[e]}',x,THR_DEC,'decision threshold (synthetic 95%)')
fpr('experimental noise windows (-4..-10 ppm width)',null_te,THR_T95,'terminal-region synthetic 95%')
FPR=pd.DataFrame(FP)
for pool,sset in [('all6',SEG_ALL),('S+blank',SEG_SB)]:
    st=np.array([seg_stat(Z,sd,seg) for Z,sd,seg in sset]); k=int(np.sum(st>THR_DEC)); lo,hi=pci(k,len(st),method='beta')
    INJ.loc[INJ.noise_pool==pool,'false_positive_rate_A0']=k/len(st); INJ.loc[INJ.noise_pool==pool,'FPR_A0_CI95']=f'{lo:.3f}-{hi:.3f}'
INJ['template']='fixed F-like kernel (3.27 Hz)'
INJ=INJ.merge(TFW[['line','achieved_FWHM_Hz']].assign(linewidth=lambda d:d.line.str.replace('injected line ','')),on='linewidth',how='left').drop(columns='line').rename(columns={'achieved_FWHM_Hz':'injected_achieved_FWHM_Hz'})
INJ['interpretation']='simulation-based spectral detection threshold in noise-SD units; not a concentration-based LOD'
# ---- 5. chemical-shift reporting: precision vs accuracy ----
SR=[]
for _,r in PK[PK.status.str.startswith('detected')].iterrows():
    SR.append(dict(sample=r['sample'],assignment=r.assignment,shift_ppm_full=r.shift_ppm,MonteCarlo_SD_ppm=r.shift_sd_ppm,MonteCarlo_SD_Hz=r.shift_sd_ppm*SF,
        digital_resolution_ppm=step,main_text_value=f'approx. {r.shift_ppm:.2f} ppm',
        precision_statement='statistical position precision under measured noise (Monte Carlo)',
        accuracy_statement='absolute accuracy not established: instrument-default scale (SR = 0 Hz), no internal/external reference; systematic offset unknown and may exceed the statistical precision'))
SHIFTREP=pd.DataFrame(SR)

# ---- export addenda tables (overwrites injection_recovery with FWHM-verified, FPR-annotated version) ----
for nm,df in [('acquisition_metadata_interpretation',META2),('template_fwhm_verification',TFW),('noise_window_dependence',DEP),
              ('false_positive_rates',FPR),('injection_recovery',INJ),('chemical_shift_reporting',SHIFTREP)]:
    df.to_csv(f'{OUT}/p31_{nm}.csv',index=False)
