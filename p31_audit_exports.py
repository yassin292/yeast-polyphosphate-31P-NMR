
ALT={'R1 +60..+20':[(60,20)],'R2 -40..-80':[(-40,-80)],'Pooled R1+R2 (primary)':NOISE,'Narrow +50..+30':[(50,30)],'Narrow -50..-70':[(-50,-70)],
     'Local -26..-34':[(-26,-34)],'Local +12..+6 (not signal-free in F?)':[(12,6)],'Wide +150..+20 & -35..-150':[(150,20),(-35,-150)]}
rows=[]
for _,r in PK[PK.status.str.startswith('detected')].iterrows():
    d=D[r.experiment]; ppm,Y=d['ppm'],d['Y']
    for nm,reg in ALT.items():
        m=msk(ppm,reg); sd_=np.std(Y[m],ddof=1); det=[]
        for hi,lo in reg:
            mm=(ppm<=hi)&(ppm>=lo); c=np.polyfit(ppm[mm],Y[mm],1); det.append(Y[mm]-np.polyval(c,ppm[mm]))
        sdd=np.std(np.concatenate(det),ddof=1)
        rows.append(dict(sample=r['sample'],signal=r.assignment,shift_ppm=r.shift_ppm,noise_region_ppm=nm,n_points=int(m.sum()),noise_sd=sd_,noise_sd_detrended=sdd,
             SNR_height_over_sd=r.height/sd_,SNR_detrended=r.height/sdd,SNR_height_over_2sd=r.height/(2*sd_)))
SENS=pd.DataFrame(rows)

# ===== p31_audit_exports.py : reader validation, acquisition audit, shift table, CSV export =====
OUT='revised'; os.makedirs(OUT,exist_ok=True)
DT={0:'i4',1:'f4',2:'f8'}
def load_checked(e):
    a=read_jcamp(f'raw/{e}/acqus'); p=read_jcamp(f'raw/{e}/pdata/1/procs')
    ea='<' if int(a['BYTORDA'])==0 else '>'; ep='<' if int(p['BYTORDP'])==0 else '>'
    raw=np.fromfile(f'raw/{e}/fid',dtype=ea+DT[int(a['DTYPA'])]).astype(float)
    assert raw.size==int(a['TD']), 'TD mismatch'
    r=np.fromfile(f'raw/{e}/pdata/1/1r',dtype=ep+DT[int(p['DTYPP'])]).astype(float)*2.0**p['NC_proc']
    assert r.size==int(p['SI']), 'SI mismatch'
    return a,p,raw[0::2]+1j*raw[1::2],r
AQ=[]
for e in P31:
    a,p,fidc,rc=load_checked(e); _,_,fid0,r0,_=load(e)
    t=open(f'raw/{e}/pdata/1/auditp.txt',errors='ignore').read()
    m=re.search(r'fid double data hash MD5: 8K\s+([0-9A-F ]+?)\s*\n\s*data hash',t); h=m.group(1).replace(' ','').lower() if m else ''
    md=hashlib.md5(open(f'raw/{e}/fid','rb').read()).hexdigest()
    AQ.append(dict(experiment=e,sample=LABEL[e],PULPROG=a['PULPROG'],NUC1=a['NUC1'],CPD='waltz16' if 'waltz16' in str(a.get('CPDPRG')) else '',
      BYTORDA=int(a['BYTORDA']),DTYPA=int(a['DTYPA']),DTYPA_meaning=DT[int(a['DTYPA'])],TD=int(a['TD']),fid_values_read=fidc.size*2,
      BYTORDP=int(p['BYTORDP']),DTYPP=int(p['DTYPP']),SI=int(p['SI']),NC_proc=int(p['NC_proc']),
      checked_reader_identical_to_pipeline=bool(np.array_equal(fidc,fid0) and np.array_equal(rc,r0)),
      NS=int(a['NS']),DS=int(a['DS']),RG=a['RG'],P1_us=a['P'][1],PLW1_W=a['PLW'][1],PLW2_W=a['PLW'][2],
      D1_s=a['D'][1],TE_K_setpoint=a['TE'],SW_Hz=a['SW_h'],AQ_s=a['TD']/2/a['SW_h'],DECIM=a['DECIM'],GRPDLY=a['GRPDLY'],
      SFO1_MHz=a['SFO1'],BF1_MHz=a['BF1'],O1_Hz=a['O1'],SF_MHz=p['SF'],SR_Hz=(p['SF']-a['BF1'])*1e6,OFFSET_ppm=p['OFFSET'],SREF_mod=p.get('SREF_mod'),
      LOCNUC=a.get('LOCNUC'),SOLVENT=a.get('SOLVENT'),LB_Hz=p['LB'],WDW=p['WDW'],vendor_baseline='abs ABSG=5 (audit trail)',
      audit_fid_md5=h,computed_fid_md5=md,md5_match=(h==md)))
AQ=pd.DataFrame(AQ)
assert AQ.md5_match.all() and AQ.checked_reader_identical_to_pipeline.all()
same=[c for c in AQ.columns if c not in('experiment','sample','audit_fid_md5','computed_fid_md5') and AQ[c].nunique()==1]
diff=[c for c in AQ.columns if c not in same and c not in('experiment','sample','audit_fid_md5','computed_fid_md5')]
DIGRES=step; ACQRES_Hz=a0['SW_h']/(a0['TD']/2)
SH=PK[PK.status.str.startswith('detected')][['sample','assignment','shift_ppm','shift_sd_ppm','fwhm_Hz','SNR_height_over_sd']].copy()
SH['shift_sd_Hz']=SH.shift_sd_ppm*SF; SH['digital_resolution_ppm']=DIGRES; SH['acquired_resolution_Hz']=ACQRES_Hz
SH['reference_applied']='none (SF=BF1, SR=0 Hz; sref ran without changing data)'
SH['absolute_accuracy']='not established - no internal/external reference recorded'
SH['note']='precision = Monte-Carlo SD of position under measured noise; cross-sample offsets not assumed identical'
PKR=PK[PK.status.str.startswith('detected')].copy()
PKR['status']=np.where(PKR.SNR_height_over_sd>=10,'detected','detected (5-10 sigma)')
PKR['noise_regions_ppm']='+60 to +20; -40 to -80 (pooled)'
PKR=PKR.merge(SENS.groupby('signal').SNR_height_over_sd.agg(SNR_min_alt_regions='min',SNR_max_alt_regions='max'),left_on='assignment',right_index=True,how='left') if 'SENS' in globals() else PKR
PKR['SNR_MestReNova_reported']=np.where(PKR.assignment=='F main signal',14.11,np.nan)
PKR['SNR_MestReNova_note']=np.where(PKR.assignment=='F main signal','software-derived value supplied by user; definition/noise region unavailable; not recomputed','')
ND=[]
for _,r in PV.iterrows():
    if not r.exceeds_thr95_both: ND.append(dict(sample=r['sample'],region_ppm='-20.5 to -23.5',test='matched filter',MF_stat=r.MF_stat,MF_max_ppm=r.MF_max_ppm,p_extended=r.p_extended_indep,p_synthetic=r.p_synthetic,result='no signal detected'))
for _,r in TERM.iterrows():
    if r.result!='signal detected': ND.append(dict(sample=r['sample'],region_ppm='-4.0 to -10.0',test='matched filter',MF_stat=r.MF_max_stat,MF_max_ppm=r.MF_max_ppm,p_extended=r.p_extended,p_synthetic=r.p_synthetic,result=r.result))
ND.append(dict(sample='STP',region_ppm='-13.73 to -14.33',test='height/sd at preliminary position',result='not detected (local max %.2f sd)'%PK.loc[PK.assignment.str.contains('14.03'),'local_max_over_sd'].item()))
ND=pd.DataFrame(ND)
NULLSUM=pd.DataFrame([dict(null='old 75%-overlap (superseded)',N=len(null_old),lag1_r=np.corrcoef(null_old[:-1],null_old[1:])[0,1],q95=np.quantile(null_old,.95),q99=np.quantile(null_old,.99)),
  dict(null='primary regions, non-overlapping',N=len(null_p),lag1_r=np.corrcoef(null_p[:-1],null_p[1:])[0,1],q95=np.quantile(null_p,.95),q99=np.quantile(null_p,.99)),
  dict(null='extended regions, non-overlapping',N=len(null_e),lag1_r=np.corrcoef(null_e[:-1],null_e[1:])[0,1],q95=np.quantile(null_e,.95),q99=np.quantile(null_e,.99),q95_CI=f'{THRCI["ext95"][0]:.2f}-{THRCI["ext95"][1]:.2f}',q99_CI=f'{THRCI["ext99"][0]:.2f}-{THRCI["ext99"][1]:.2f}'),
  dict(null='synthetic white noise, identical processing (decision threshold)',N=len(syn),q95=np.quantile(syn,.95),q99=np.quantile(syn,.99))])

for nm,df in [('acquisition_audit',AQ),('peaks_revised',PKR),('nondetections',ND),('snr_noise_sensitivity',SENS),('matched_filter_pvalues',PV),
              ('null_distributions',NULLSUM),('injection_recovery',INJ),('terminal_region_m4_m10',TERM),('terminal_region_peaks',TPEAKS),('chemical_shift_precision',SH)]:
    df.to_csv(f'{OUT}/p31_{nm}.csv',index=False)
