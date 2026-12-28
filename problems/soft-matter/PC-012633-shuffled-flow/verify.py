import numpy as np
import subprocess,tempfile,io
from scipy.optimize import minimize_scalar
rates=.025*2**(np.arange(7.)/2)
def fit(y):
    def obj(e):
        x=rates**e
        r=np.corrcoef(x,y)[0,1]
        return 1-r*r
    a=minimize_scalar(obj,bounds=(.001,2),method='bounded')
    return a.x
def kernels(L):
    q=(np.fft.fftfreq(L)*2*np.pi)**2
    den=q[:,None]+q[None,:]
    den[0,0]=1
    k=-4*np.outer(q,q)/den**2;k[0,0]=-1.
    g=np.fft.ifft2(k).real
    g/=abs(g[0,0])
    assert g.max()>0 and g[0,1]*g[1,1]<0
    return ' '.join(map(str,g.ravel().tolist()))
def fmt(x):
    return ' '.join('%.5f'%v for v in x)
with tempfile.TemporaryDirectory() as tmp:
    f=tmp+'/flow'
    subprocess.run(['g++','-std=c++17','-O3','flow.cpp','-o',f],check=True)
    print('rates',rates)
    for L,M,B in [(12,8,10),(16,8,10),(12,16,8)]:
        g=kernels(L)
        for T in [0.,.025]:
            jobs=[f'{L} {M} {k} {284910+30000*L+1000*M+int(20000*T)+20*b+2*j+k} {T} {r}\n{g}\n' for k in range(2) for b in range(B) for j,r in enumerate(rates)]
            data=subprocess.check_output([f],input=''.join(jobs).encode())
            a=np.loadtxt(io.BytesIO(data)).reshape(2,B,len(rates),12)
            print('L,steps/tau,reps,T',L,M,B,T)
            print('kind rate stress overlap events/cell/strain drift kurt rho1 H[1,8] raw shuffled-time')
            for k,z in enumerate(a.mean(1)):
                for r,v in zip(rates,z):
                    H=np.polyfit(np.log([1,2,4,8]),np.log(v[6:10]),1)[0]/2
                    print(k,fmt([r,*v[:6],H,*v[-2:]]))
            # Matched fits on pooled replicates. Delete independent replica pairs.
            def stats(d):
                y=d.mean(1)
                out=[]
                for idx in (0,10,11):
                    u,v=map(fit,y[:,:,idx])
                    out.extend([u,v,v-u])
                out.extend([out[5]-out[2],out[8]-out[2]])
                return np.array(out)
            t=stats(a)
            j=np.array([stats(np.delete(a,i,axis=1)) for i in range(B)])
            print('spatial shuffled gap (system,raw,timeperm) and gap residuals')
            print('fit',fmt(t));print('SE ',fmt(np.sqrt(B-1)*j.std(0)))
            j=a[:,:,:,0]-a[:,:,:,10]
            print("spatial stress error",fmt(j[0].mean(0)),"SE",fmt(j[0].std(0,ddof=1)/np.sqrt(B)))
            print("shuffled stress error",fmt(j[1].mean(0)),"SE",fmt(j[1].std(0,ddof=1)/np.sqrt(B)))
            print('max stress discrepancy raw, timeperm',fmt([np.max(abs(a[:,:,:,0].mean(1)-a[:,:,:,idx].mean(1))) for idx in (10,11)]),flush=True)
