import numpy as np
from scipy.fft import rfft2,irfft2
import sys
from scipy.ndimage import map_coordinates
def run(n,a,la,h,seed,duration,npair=512):
    rng=np.random.default_rng(seed)
    k=np.fft.fftfreq(n,1/n)[:,None]
    l=np.arange(n//2+1)[None,:]
    K=k*k+l*l
    mask=K<(n/4)**2
    den=np.maximum(1,K)
    def project(v):
        x,y=v
        s=(k*x+l*y)/den
        return (v-np.array([k*s,l*s]))*mask
    u=project(rfft2(rng.standard_normal((2,n,n))))*np.exp(-K/400)
    E=np.exp(h*(.045*K-.045**3*K**2-a)/2)
    p=rng.random((2,npair))*2*np.pi
    def rhs(u,p):
        v=irfft2(u)
        x,y=v
        w=irfft2(1j*(k*u[1]-l*u[0]))
        g=la*np.array([y*w,-x*w])-.5*v*(x*x+y*y)
        du=project(rfft2(g))
        dp=np.array([map_coordinates(i,p*(n/(2*np.pi)),order=1,mode='grid-wrap') for i in v])
        return h*du,h*dp
    history=[]
    for j in range(round(duration/h)):
        A,A1=rhs(u,p)
        B,B1=rhs(E*(u+A/2),p+A1/2)
        C,C1=rhs(E*(E*(u-A)+2*B),p-A1+2*B1)
        if j%round(.004/h)==0:
            history.append(np.array([p,A1/h],np.float32))
        p+=(A1+4*B1+C1)/6
        u=E*(E*(u+A/6)+(2/3)*B)+C/6
        if j%round(1/h)==0:
            assert np.isfinite(u).all()
            print(n,a,la,j*h,np.mean(irfft2(u)**2)*2,np.linalg.norm(u[:,K>(n*.21)**2])/np.linalg.norm(u),flush=True)
    return np.array(history)
if __name__=='__main__':
    x=run(128,-6,3.5,.001,52,4)
    print(x.shape)
