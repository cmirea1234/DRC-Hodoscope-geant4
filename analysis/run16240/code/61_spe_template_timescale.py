import numpy as np, warnings
from scipy.ndimage import maximum_filter1d
from scipy.optimize import curve_fit
from scipy.signal import fftconvolve
from config import WAVE, MIDS, PED, REPO
warnings.filterwarnings('ignore')
d=np.loadtxt(str(REPO / 'data/runtime/single_pe_template_group1.csv'),delimiter=',',skiprows=1)
t,tpl=d[:,0],d[:,1]
def kernel(dt):
    s=np.arange(int(np.floor(-12/dt)),int(np.ceil(24/dt))+1)
    k=np.interp(s*dt,t,tpl); k0=k-k.mean(); return k0,(k0*k0).sum(),int(np.argmax(k))
def plane_model(x,A,lam,N1,mu,sg,N2):
    return A*np.exp(-(x-10)/lam)+N1*np.exp(-.5*((x-mu)/sg)**2)+N2*np.exp(-.5*((x-2*mu)/(np.sqrt(2)*sg))**2)
DTS=(0.2,0.35,0.6667)
for m in MIDS:
    r=np.concatenate([np.fromfile(f,'u1').reshape(-1,65536) for f in sorted((WAVE/f'Run_16240_Wave_MID_{m}').glob('*.dat'))])
    a=r[:,64:].copy().view('<u2').reshape(-1,1023,32).transpose(0,2,1).astype(np.float32)
    y=a[...,PED[0]:PED[1]].mean(-1)[...,None]-a; del a,r
    out=[]
    for dt in DTS:
        k0,norm,pk=kernel(dt)
        A=fftconvolve(y,k0[::-1][None,None,:],mode='full',axes=-1)[...,len(k0)-1-pk:len(k0)-1-pk+1023]/norm
        reg=np.zeros(1023,bool); reg[600:980]=True
        win=max(41,int(round(41*0.2/dt)) | 1)
        e,c,s=np.nonzero((A==maximum_filter1d(A,41,axis=-1))&reg&(A>10)); amp=A[e,c,s]
        h,b=np.histogram(amp,bins=np.arange(10,90,1.5)); x=(b[1:]+b[:-1])/2
        try:
            p,cov=curve_fit(plane_model,x,h,p0=[h[0],4,h[15],35,6,h[15]/5],sigma=np.sqrt(h+1),maxfev=20000)
            out.append(f'dt={dt:.2f}: 1pe {p[3]:.1f}±{np.sqrt(cov[3,3]):.1f} ADC width {abs(p[4]):.1f} noise rms {np.median(A[...,600:980].std(-1)):.1f}')
        except Exception as ex:
            out.append(f'dt={dt:.2f}: fit failed ({ex.__class__.__name__}), noise rms {np.median(A[...,600:980].std(-1)):.1f}')
    print(f'MID{m}: '+' | '.join(out), flush=True)
