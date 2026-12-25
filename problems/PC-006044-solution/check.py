# SPDX-License-Identifier: Apache-2.0
import numpy as np
pi = np.pi
H = .18
unit = pi/4
# x-harmonics of the covariant spatial momentum of the stream.
def trig(x,modes):
    return sum(a*np.sin(k*x) for k,a in modes),sum(k*a*np.cos(k*x) for k,a in modes)

def geometry(x,case):
    # 8 pi G = c = 1. Fejer density and odd longitudinal/transverse data.
    peak,f,ux,uy = case
    R=3*H**2*(1+2*f*sum((1-j/peak)*np.cos(j*x) for j in range(1,peak)))
    v,dv=trig(x,ux)
    w,dw=trig(x,uy)
    gam=np.sqrt(1+v*v+w*w)
    # The zero-mean primitive of R times an odd field, finite convolution
    def primitive(z):
        t={}
        for k,a in z:
            t[k]=t.get(k,0)+a
            for j in range(1,peak):
                for i in (k-j,k+j):
                    if i:
                        t[abs(i)]=t.get(abs(i),0)+np.sign(i)*a*f*(1-j/peak)
        return (-3*H**2*sum(a*np.cos(k*x)/k for k,a in t.items()),
                3*H**2*sum(a*np.sin(k*x) for k,a in t.items()),
                3*H**2*sum(abs(a/k) for k,a in t.items()))
    L,Lx,bound=primitive(ux)
    s,sx,_=primitive(uy)
    b=-H-.5*L
    a=(gam*R+s*s-b*b)/(2*b)
    assert H>.5*bound
    assert min(R)>0 and max(b)<0
    assert max(abs(2*a*b+b*b-s*s-gam*R))<1e-12
    assert max(abs(Lx-R*v))+max(abs(sx-R*w))<1e-12
    K=np.zeros((len(x),3,3))
    K[:,0,0]=a
    K[:,1,1]=K[:,2,2]=b
    K[:,0,1]=K[:,1,0]=s
    return K,R/gam,bound*.5

def field(x,K,case,m,style="box",check=False):
    ux,uy=case[2:]
    def filt(k):
        if m==0:return 1.
        if style=="box":
            if (m*k)%8==0:return 0.
            return np.sinc(m*k/8)
        if k%8==0:return 0.
        return np.sinc(k/8)*np.exp(-(m**2-1)*(unit*k)**2/24)
    p=np.zeros((len(x),3))
    M=np.zeros_like(K)
    for j,q in enumerate((ux,uy)):
        p[:,j],M[:,0,j]=trig(x,[(k,filt(k)*a) for k,a in q])
    gam=np.sqrt(1+(p*p).sum(axis=1))
    M-=gam[:,None,None]*K
    v=p/gam[:,None]
    h=np.eye(3)-v[:,:,None]*v[:,None,:]
    A=h @ M
    theta=A.trace(axis1=1,axis2=2)
    def tr2(D):
        return np.einsum('nij,nji->n',D,D)
    MT=M.transpose(0,2,1)
    shear2=tr2(h @ (.5*(M+MT)))-theta**2/3
    vort2=-tr2(h @ (.5*(M-MT)))
    assert max(abs(tr2(A)-theta**2/3-shear2+vort2))<2e-12
    assert min(shear2)>-2.e-12 and min(vort2)>-2.e-12
    if m: assert max(abs(vort2))<1e-14
    if check:
        B=np.zeros((len(x),4,4))
        B[:,1:,1:]=M
        B[:,0,1:]=-np.einsum('ni,nij->nj',v,M)
        B[:,1:,0]=-np.einsum('nij,nj->ni',M,v)
        B[:,0,0]=-np.einsum('ni,ni->n',v,B[:,1:,0])
        g=np.diag([-1.,1.,1.,1.])
        BT=B.transpose(0,2,1)
        assert max(abs((g @ B).trace(axis1=1,axis2=2)-theta))<1.e-12
        assert max(abs(tr2(g @ (.5*(B+BT)))-theta**2/3-shear2))<2.e-12
        assert max(abs(tr2(g @ (.5*(B-BT)))+vort2))<2.e-12
    return np.stack([theta,theta**2,shear2,vort2])

def calc(f,L):
    n=f.shape[-1]
    freq=np.arange(n//2+1)
    win=np.sinc(freq*L/(2*pi))
    if L==2*pi: win[1:]=0.
    coeff=np.fft.rfft(f)
    a,b,s,o=np.fft.irfft(coeff*win,n=n)
    variance=2*(b-a**2)/3
    k2=abs(coeff[0]*win/n)**2
    mean_sq=2*k2.sum()-k2[0]-k2[-1]
    assert abs(variance.mean()-2*(f[1].mean()-mean_sq)/3)<1.e-12
    return np.stack([variance,-s,o,variance-s+o])/H**2

cases=[(12,.85,[(1,-.23),(3,-.10),(5,-.065)],[(8,.18)]),
       (8,.80,[(1,.16),(2,-.12),(4,.055)],[(8,.12),(16,-.05)])]
def report(case,n,style):
    x=np.arange(n)*(2*pi/n)
    K,r,bound=geometry(x,case)
    raw=field(x,K,case,0,check=True)
    smooth=[field(x,K,case,m,style,True) for m in [1,2,4,6,8]]
    out=[]
    for L in [pi/8,pi/4,pi/2,pi,2*pi]:
        ref=calc(raw,L)
        for y in smooth:
            alt=calc(y,L)
            d=alt-ref
            q=d[3]
            out.append([ref[3,0],alt[3,0],*d[:,0],q.mean(),np.sqrt(np.mean(q*q)),q.min(),q.max(),q[n//2]])
    return np.asarray(out),[r.max()/r.mean(),r.min()/r.mean(),bound]

def table():
    for ci,case in enumerate(cases,1):
        for style in ("box","heat"):
            a,b=report(case,2048,style)
            z,t=report(case,4096,style)
            # Open-grid center extrema are sampled. Compare only center-
            # aligned values and integrated/squared-mean quantities here.
            assert np.max(abs(a[:,[0,1,2,3,4,5,6,7,10]]-z[:,[0,1,2,3,4,5,6,7,10]]))<2.e-10
            assert np.max(abs(a[:,8:10]-z[:,8:10]))<.001
            print('case',ci,style,'max/mean density, min/mean, bound on |b+H|', '%.6f %.6f %.6f'%tuple(t))
            print('L/pi m Qf0 Qc0 dExpansion0 dShear0 dVort0 Delta0 mean rms sampledMin sampledMax DeltaPi')
            for i,row in enumerate(z):
                print('%g %d'%([.125,.25,.5,1,2][i//5],[1,2,4,6,8][i%5]),' '.join('%.5f'%v for v in row))
    print('ADM, direct 4D contraction, Parseval and mesh checks passed')
if __name__=='__main__':
    table()
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    import normal
    normal.report()
