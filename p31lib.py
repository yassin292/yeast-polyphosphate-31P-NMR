
import numpy as np, re, os, zipfile
if not os.path.exists('raw/F'):
    zipfile.ZipFile('Uploads/F.zip').extractall('raw')
def read_jcamp(fn):
    d={}; txt=open(fn,errors='ignore').read()
    for b in re.split(r'\n##', '\n'+txt):
        if '=' not in b: continue
        k,v=b.split('=',1); k=k.strip().lstrip('$'); v=v.strip()
        m=re.match(r'\((\d+)\.\.(\d+)\)\s*(.*)',v,re.S)
        if m:
            try: d[k]=[float(x) for x in m.group(3).split()]
            except: d[k]=m.group(3).strip()
        else:
            v=v.split('\n$$')[0].strip()
            if v.startswith('<') and v.endswith('>'): d[k]=v[1:-1]
            else:
                try: d[k]=float(v)
                except: d[k]=v
    return d
P31=['BYASSINE/1','F/3','GS/1','S/1','STMPYASSINE/1','STPYASSINE/1']
LABEL={'BYASSINE/1':'TE blank','F/3':'F (Pi-refed, 2.5 h)','GS/1':"Graham's salt",'S/1':'S (Pi-starved, 6 h)','STMPYASSINE/1':'STMP','STPYASSINE/1':'STP'}

# --- integrity guard: raw FIDs must match the checksums verified in the original audit (and the TopSpin audit trail) ---
import hashlib
EXPECTED_FID_MD5={'BYASSINE/1': '98a685c5df10f7ecdbf1b904c3b626d5', 'F/3': '56d388e2c80fd30a2708701ff2fff43a', 'GS/1': 'c78c08c79adfaa117beab66c293ffdb1', 'S/1': '02d199bc98842c1b4c74886e0bd288cc', 'STMPYASSINE/1': '9bb92ae9504dedca2d4cbeaa092fceff', 'STPYASSINE/1': 'e3c7265e22241417f07a7b872a6b4179'}
def verify_raw():
    bad=[]
    for e,h in EXPECTED_FID_MD5.items():
        a=open(f'raw/{e}/acqus',errors='ignore').read()
        got=hashlib.md5(open(f'raw/{e}/fid','rb').read()).hexdigest()
        if got!=h or '<31P>' not in a: bad.append((e,got))
    if bad: raise RuntimeError('raw data integrity check FAILED (re-extract Uploads/F.zip into ./raw): %s'%bad)
    return True
verify_raw()

def load(e):
    a=read_jcamp(f'raw/{e}/acqus'); p=read_jcamp(f'raw/{e}/pdata/1/procs')
    raw=np.fromfile(f'raw/{e}/fid',dtype='<f8'); fid=raw[0::2]+1j*raw[1::2]
    r=np.fromfile(f'raw/{e}/pdata/1/1r',dtype='<i4').astype(float)*2**p['NC_proc']
    i=np.fromfile(f'raw/{e}/pdata/1/1i',dtype='<i4').astype(float)*2**p['NC_proc']
    return a,p,fid,r,i
def ppm_axis(p):
    si=int(p['SI']); sw=p['SW_p']/p['SF']; return p['OFFSET']-np.arange(si)*sw/si
def ft(fid,a,si,lb,grp=None):
    grp=a['GRPDLY'] if grp is None else grp
    n=len(fid); t=np.arange(n)/a['SW_h']
    f=np.concatenate([fid*np.exp(-np.pi*lb*t),np.zeros(si-n)])
    S=np.fft.fftshift(np.fft.fft(f)); k=np.arange(si)-si/2
    S=S*np.exp(1j*2*np.pi*grp*k/si)
    return np.conj(np.roll(S[::-1],1))  # TopSpin sign convention (verified)

from scipy.optimize import minimize_scalar
def phase(S,p0,p1):
    n=len(S); return S*np.exp(1j*np.deg2rad(p0+p1*np.arange(n)/n))
def fit_to_vendor(S,v):
    n=len(S); x=np.arange(n)/n; w=np.conj(S)*v
    f=lambda b: -abs(np.sum(w*np.exp(-1j*np.deg2rad(b)*x)))
    bs=np.arange(-1080,1080,2.0); b0=bs[int(np.argmin([f(b) for b in bs]))]
    b=minimize_scalar(f,bounds=(b0-3,b0+3),method='bounded',options={'xatol':1e-4}).x
    z=np.sum(w*np.exp(-1j*np.deg2rad(b)*x)); return np.rad2deg(np.angle(z)),b,abs(z)/np.sum(abs(S)**2)
