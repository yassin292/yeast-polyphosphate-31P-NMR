
# ===== p31_audit_terminal.py : targeted -4 to -10 ppm analysis =====
TREG=(-4.0,-10.0); wn_t=int(round((TREG[0]-TREG[1])/step))
null_te,_=build_null(EXT,wn_t); syn_t=syn_null(wn_t)
THR_T95=np.quantile(syn_t,.95); THR_T99=np.quantile(syn_t,.99)
LOCAL=[(-26.0,-34.0)]
TERM=[];TPEAKS=[]
for e in ['F/3','S/1','GS/1','BYASSINE/1','STPYASSINE/1']:
    d=D[e]; ppm,Y,Zc=d['ppm'],d['Y'],d['Zc']; m=(ppm<=TREG[0])&(ppm>=TREG[1]); idx=np.where(m)[0]
    mm=msk(ppm,LOCAL); c=np.polyfit(ppm[mm],Y[mm],1); sd_loc=np.std(Y[mm]-np.polyval(c,ppm[mm]),ddof=1)
    s=mf(Zc,d['sd']); k=idx[np.argmax(s[idx])]
    kr=idx[np.argmax(Y[idx])]; kn=idx[np.argmin(Y[idx])]
    p_ext=(np.sum(null_te>=s[k])+1)/(len(null_te)+1); p_syn=(np.sum(syn_t>=s[k])+1)/(len(syn_t)+1)
    TERM.append(dict(sample=LABEL[e],experiment=e,region_ppm='-4.0 to -10.0',noise_sd_pooled=d['sd'],noise_sd_local_m26_m34=sd_loc,
        max_real_ppm=ppm[kr],max_real_over_sd=Y[kr]/d['sd'],min_real_over_sd=Y[kn]/d['sd'],
        MF_max_stat=s[k],MF_max_ppm=ppm[k],MF_thr95=THR_T95,MF_thr99=THR_T99,p_extended=p_ext,p_synthetic=p_syn,
        n_null_ext=len(null_te),result=('signal detected' if s[k]>THR_T99 else 'marginal (95-99%)' if s[k]>THR_T95 else 'no signal detected')))
    # individual local maxima of MF statistic above 95% threshold (separated by >=0.3 ppm)
    above=[i for i in idx[1:-1] if s[i]>THR_T95 and s[i]>=s[i-1] and s[i]>=s[i+1]]
    above=sorted(above,key=lambda i:-s[i]); keep=[]
    for i in above:
        if all(abs(ppm[i]-ppm[j])>0.3 for j in keep): keep.append(i)
    for i in keep:
        r=dict(sample=LABEL[e],experiment=e,MF_ppm=ppm[i],MF_stat=s[i])
        if e!='F/3' or True:
            mm_=measure(ppm,Y,ppm[i],win=0.08); r.update(real_shift_ppm=mm_['shift'],real_height_over_sd=mm_['height']/d['sd'],fwhm_Hz=mm_['fwhm_ppm']*SF)
        TPEAKS.append(r)
TERM=pd.DataFrame(TERM); TPEAKS=pd.DataFrame(TPEAKS)
