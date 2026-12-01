
# ===== p31_final_figures.py : main Figure 1 (A-C) and supplementary Figures S1-S4 (SVG, PDF, 600 dpi PNG) =====
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
FIG=os.path.join(OUT,'figures'); os.makedirs(FIG,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6,
    'xtick.direction':'out','ytick.direction':'out','axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none',
    'pdf.fonttype':42,'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white','legend.frameon':False})
COL={'F/3':'#D55E00','S/1':'#0072B2','BYASSINE/1':'#666666','GS/1':'#009E73','STMPYASSINE/1':'#CC79A7','STPYASSINE/1':'#B8860B'}
SHORT={'F/3':'F (Pi-refed, 2.5 h)','S/1':'S (Pi-starved, 6 h)','BYASSINE/1':'TE buffer blank','GS/1':"Graham's salt",'STMPYASSINE/1':'Na trimetaphosphate','STPYASSINE/1':'Na tripolyphosphate'}
XL=r'$\delta$($^{31}$P) / ppm (instrument-default scale, unreferenced)'
def save(fig,name):
    for ext in ('svg','pdf'): fig.savefig(f'{FIG}/{name}.{ext}',bbox_inches='tight')
    fig.savefig(f'{FIG}/{name}.png',dpi=600,bbox_inches='tight'); plt.close(fig)
def nz(e): d=D[e]; return d['ppm'],d['Y']/d['sd']
def plabel(ax,s): ax.text(-0.11,1.02,s,transform=ax.transAxes,fontsize=10,fontweight='bold',va='bottom',ha='left')
pk=PK.set_index('assignment')
# ---------------- Figure 1 ----------------
fig=plt.figure(figsize=(7.2,6.6)); gs=fig.add_gridspec(2,2,height_ratios=[1.25,1],width_ratios=[1.35,1],hspace=0.42,wspace=0.32)
axA=fig.add_subplot(gs[0,:]); order=['BYASSINE/1','S/1','F/3','GS/1','STMPYASSINE/1']; OFF=40
for j,e in enumerate(order):
    x,y=nz(e); m=(x<=10)&(x>=-30); axA.plot(x[m],y[m]+j*OFF,lw=0.55,color=COL[e])
    axA.text(-29.7,j*OFF+7,SHORT[e],color=COL[e],fontsize=6.5,va='bottom',ha='right')   # names on signal-free right edge
# peak labels: placed on the low-field (left) side of each peak with a horizontal leader, clear of neighbouring traces
for e,lab,dx in [('F/3','F main signal',4.2),('GS/1','GS main signal',4.2),('STMPYASSINE/1','STMP ring P',4.2),('F/3','F minor signal',4.0)]:
    j=order.index(e); r=pk.loc[lab]; h=r.height/D[e]['sd']; yt=j*OFF+min(0.6*h,0.55*OFF)+3
    axA.annotate(f'{r.shift_ppm:.2f}',(r.shift_ppm,j*OFF+0.6*h),xytext=(r.shift_ppm+dx,yt),fontsize=6,ha='center',va='center',
                 bbox=dict(boxstyle='square,pad=0.1',fc='white',ec='none'),arrowprops=dict(arrowstyle='-',lw=0.4,color='0.3',shrinkA=1,shrinkB=0))
axA.set_xlim(10,-30); axA.set_xlabel(XL); axA.set_ylabel('Intensity / noise SD (offset traces)')
axA.set_yticks([]); axA.spines['left'].set_visible(False)
axA.plot([8.8,8.8],[OFF*4+5,OFF*4+15],color='k',lw=0.8); axA.text(8.5,OFF*4+10,'10 SD',fontsize=6,va='center',ha='left')
axA.set_ylim(-12,OFF*4+38)
axA.text(1.0,1.015,'Each spectrum divided by its own noise SD (pooled +60 to +20 and -40 to -80 ppm); traces offset by %d SD'%OFF,
         transform=axA.transAxes,ha='right',va='bottom',fontsize=5.8,color='0.3')
plabel(axA,'A')
# Panel B: three rows, common noise-normalised scale
sub=gs[1,0].subgridspec(3,1,hspace=0.12); axB=[fig.add_subplot(sub[k]) for k in range(3)]
for ax,e in zip(axB,['F/3','S/1','BYASSINE/1']):
    x,y=nz(e); m=(x<=-18)&(x>=-27); ax.plot(x[m],y[m],lw=0.6,color=COL[e])
    for s_,ls in [(3,'--'),(5,':')]:
        for sg in (1,-1): ax.axhline(sg*s_,lw=0.5,ls=ls,color='0.35')
    ax.set_xlim(-18,-27); ax.set_ylim(-8,36); ax.set_yticks([-5,0,5,15,30]); ax.text(0.02,0.86,SHORT[e],transform=ax.transAxes,color=COL[e],fontsize=6.5)
    if ax is not axB[-1]: ax.tick_params(labelbottom=False)
axB[0].annotate('%.2f'%pk.loc['F main signal'].shift_ppm,(pk.loc['F main signal'].shift_ppm+0.25,24),xytext=(-24.3,22),fontsize=6,va='center',ha='left',arrowprops=dict(arrowstyle='-',lw=0.4,color='0.3'))
axB[1].set_ylabel('Intensity / noise SD (common scale)'); axB[-1].set_xlabel(r'$\delta$($^{31}$P) / ppm (unreferenced)')
axB[2].legend([Line2D([],[],ls='--',color='0.35',lw=0.6),Line2D([],[],ls=':',color='0.35',lw=0.6)],[r'$\pm$3$\sigma$',r'$\pm$5$\sigma$'],fontsize=5.8,loc='upper right',handlelength=1.6,ncol=2)
plabel(axB[0],'B')
# Panel C: Python SNR only, error bars = range over alternative noise regions
axC=fig.add_subplot(gs[1,1]); sigs=[('F main signal','F/3','F\n-22.29'),('F minor signal','F/3','F\n+1.24'),('GS main signal','GS/1','GS\n-21.57'),('STMP ring P','STMPYASSINE/1','STMP\n-21.27')]
SS=SENS[~SENS.noise_region_ppm.str.contains('not signal-free')]
C_ROWS=[]
for k,(lab,e,tx) in enumerate(sigs):
    v=pk.loc[lab].SNR_height_over_sd; rng=SS[SS.signal==lab].SNR_height_over_sd
    axC.bar(k,v,0.62,color=COL[e],edgecolor='none'); axC.errorbar(k,v,yerr=[[v-rng.min()],[rng.max()-v]],color='k',lw=0.7,capsize=2.5)
    axC.text(k,rng.max()+0.8,f'{v:.1f}',ha='center',fontsize=6)
    C_ROWS.append(dict(signal=lab,sample=SHORT[e],SNR_primary=v,SNR_min=rng.min(),SNR_max=rng.max(),n_noise_regions=len(rng)))
axC.set_xticks(range(len(sigs))); axC.set_xticklabels([s[2] for s in sigs],fontsize=6.2); axC.set_ylabel('SNR (peak height / noise SD)')
axC.set_xlim(-0.55,3.95); axC.axhline(10,lw=0.5,ls='--',color='0.5'); axC.text(3.93,10.5,'SNR 10',fontsize=5.5,color='0.4',ha='right',va='bottom')
axC.text(0.98,0.98,'Error bars: sensitivity to noise-region\nselection (range over %d regions);\nnot confidence intervals'%SS.noise_region_ppm.nunique(),transform=axC.transAxes,va='top',ha='right',fontsize=5.6,color='0.25')
axC.set_ylim(0,40); plabel(axC,'C')
save(fig,'Figure1_main'); pd.DataFrame(C_ROWS).to_csv(f'{OUT}/p31_figure1C_snr_values.csv',index=False)
# ---------------- S1: STP characterisation ----------------
e='STPYASSINE/1'; x,y=nz(e); fig,axs=plt.subplots(1,2,figsize=(7.2,2.6),gridspec_kw=dict(width_ratios=[1.3,1],wspace=0.25))
m=(x<=10)&(x>=-30); axs[0].plot(x[m],y[m],lw=0.55,color=COL[e]); axs[0].set_xlim(10,-30)
m=(x<=-2)&(x>=-17); axs[1].plot(x[m],y[m],lw=0.6,color=COL[e]); axs[1].set_xlim(-2,-17)
for ax in axs:
    for s_,ls in [(3,'--'),(5,':')]: ax.axhline(s_,lw=0.5,ls=ls,color='0.4')
    ax.set_xlabel(r'$\delta$($^{31}$P) / ppm (unreferenced)'); ax.set_ylabel('Intensity / noise SD')
for lab,dx in [('STP end-group line a',0.9),('STP end-group line b',-0.9)]:
    r=pk.loc[lab]; h=r.height/D[e]['sd']; axs[1].annotate(f'{r.shift_ppm:.2f}\nSNR {r.SNR_height_over_sd:.1f}',(r.shift_ppm,h+0.15),xytext=(r.shift_ppm+dx*1.6,h+2.2),ha='center',va='bottom',fontsize=5.8,arrowprops=dict(arrowstyle='-',lw=0.4,color='0.3'))
for ax in axs: ax.set_ylim(-3,12.5)
lm=pk.loc['tentative STP signal near -14.03 ppm'].local_max_over_sd; axs[1].axvline(-14.03,lw=0.5,ls=':',color='0.5')
axs[1].text(-14.35,11.8,f'-14.03 ppm:\nnot detected\n(local max\n{lm:.1f} SD)',fontsize=5.8,color='0.3',ha='left',va='top',bbox=dict(boxstyle='square,pad=0.1',fc='white',ec='none'))
axs[1].legend([Line2D([],[],ls='--',color='0.4',lw=0.6),Line2D([],[],ls=':',color='0.4',lw=0.6)],['3$\\sigma$','5$\\sigma$'],fontsize=5.8,loc='lower right',bbox_to_anchor=(1.0,1.0),ncol=2)
plabel(axs[0],'A'); plabel(axs[1],'B'); save(fig,'FigureS1_STP_characterisation')
# ---------------- S2: detection probability ----------------
fig,axs=plt.subplots(1,2,figsize=(7.2,3.4),gridspec_kw=dict(wspace=0.3))
cs=['#D55E00','#0072B2','#009E73','#CC79A7','#555555','#E69F00','#56B4E9','#000000']
for c,k in zip(cs,[k for k in CURVES if 'position uniform' in k]):
    P_,ci_=CURVES[k]; lw_=k.split('|')[1].strip(); fwa=TFW.set_index('line').loc['injected line '+lw_,'achieved_FWHM_Hz']
    axs[0].plot(AMPS,P_,lw=0.8,color=c,label=f"{'all 6 spectra' if k.startswith('all6') else 'S + TE blank'}; injected FWHM {fwa:.2f} Hz")
    axs[0].fill_between(AMPS,ci_[:,0],ci_[:,1],color=c,alpha=0.18,lw=0)
for c,k in zip(cs[3:],[k for k in CURVES if 'centre' in k]):
    P_,ci_=CURVES[k]; axs[1].plot(AMPS,P_,lw=0.8,color=c,label='phase '+k.split('|')[2].replace('phase','').strip()+', centred'); axs[1].fill_between(AMPS,ci_[:,0],ci_[:,1],color=c,alpha=0.18,lw=0)
for ax in axs:
    ax.axhline(0.95,ls=':',lw=0.5,color='k'); ax.set_xlim(0,9); ax.set_ylim(0,1.02)
    ax.set_xlabel('Injected absorptive peak height / noise SD'); ax.set_ylabel('Detection probability (95% Wilson CI)'); ax.legend(fontsize=5.5,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2)
axs[0].text(1.0,1.02,'Fixed matched-filter kernel (FWHM 3.27 Hz); injected linewidth varies',transform=axs[0].transAxes,va='bottom',ha='right',fontsize=5.8,color='0.3')
plabel(axs[0],'A'); plabel(axs[1],'B'); save(fig,'FigureS2_detection_probability')
# ---------------- S3: reconstruction vs vendor ----------------
fig,axs=plt.subplots(2,1,figsize=(3.6,3.6),sharex=True,gridspec_kw=dict(height_ratios=[2,1],hspace=0.12))
a_,p_,fid_,r_,_i=load('F/3'); ppm_=ppm_axis(p_); Z_=phase(ft(fid_,a_,int(p_['SI']),p_['LB']),p_['PHC0']+180,p_['PHC1'])
sc=VEND.set_index('experiment').loc['F/3','scale_vendor_over_recon']; m=(ppm_<=10)&(ppm_>=-30); nsd=np.std(r_[msk(ppm_,NOISE)])
axs[0].plot(ppm_[m],r_[m]/nsd,lw=0.9,color='0.65',label='TopSpin 1r (vendor)'); axs[0].plot(ppm_[m],sc*Z_.real[m]/nsd,lw=0.5,color=COL['F/3'],label='Python reconstruction')
axs[1].plot(ppm_[m],(sc*Z_.real[m]-r_[m])/nsd,lw=0.5,color='k'); axs[0].legend(fontsize=6); axs[0].set_ylabel('Intensity / noise SD'); axs[1].set_ylabel('Residual / SD')
axs[0].tick_params(labelbottom=False)
axs[1].set_xlim(10,-30); axs[1].set_xlabel(r'$\delta$($^{31}$P) / ppm (unreferenced)'); plabel(axs[0],'A'); plabel(axs[1],'B'); save(fig,'FigureS3_reconstruction_QC')
# ---------------- S4: terminal-phosphate region ----------------
fig,axs=plt.subplots(4,1,figsize=(3.6,4.6),sharex=True,sharey=True,gridspec_kw=dict(hspace=0.1))
tr=TERM.set_index('sample')
for ax,e in zip(axs,['F/3','S/1','GS/1','BYASSINE/1']):
    x,y=nz(e); m=(x<=-3)&(x>=-11); ax.plot(x[m],y[m],lw=0.6,color=COL[e]); ax.axvspan(-10,-4,color='0.93',lw=0,zorder=0)
    for s_,ls in [(3,'--'),(5,':')]:
        for sg in (1,-1): ax.axhline(sg*s_,lw=0.5,ls=ls,color='0.4')
    r=tr.loc[LABEL[e]]; ax.text(0.02,0.93,f'{SHORT[e]}: {r.result} (MF p = {r.p_extended:.2f})',transform=ax.transAxes,fontsize=5.8,color=COL[e],va='top')
    ax.set_ylim(-7,12)
axs[-1].set_xlim(-3,-11); axs[-1].set_xlabel(r'$\delta$($^{31}$P) / ppm (unreferenced)'); axs[1].set_ylabel('Intensity / noise SD (common scale)')
axs[0].legend([Line2D([],[],ls='--',color='0.4',lw=0.6),Line2D([],[],ls=':',color='0.4',lw=0.6)],['$\\pm$3$\\sigma$','$\\pm$5$\\sigma$'],fontsize=5.5,loc='lower right',bbox_to_anchor=(1.0,1.0),ncol=2)
save(fig,'FigureS4_terminal_region')
print('figures written:',sorted(os.listdir(FIG)))
