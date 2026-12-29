import numpy as np
from scipy.special import erfcx
from scipy.fft import fft2,ifft2,fftfreq
from scipy.ndimage import maximum_filter
from math import pi
def solve(N=96,L=25,gs=2,c=1.5,angle=0,r=9,seed=4,steps=1600,gd=10):
    x=(np.arange(N)-N//2)*L/N
    X,Y=np.meshgrid(x,x)
    R=np.hypot(X,Y)
    K,H=np.meshgrid(2*pi*fftfreq(N,L/N),2*pi*fftfreq(N,L/N))
    T=(K*K+H*H)/2;Q=np.sqrt(T)
    pot=22*(R/r)**6 +.015*X**2
    dip=3*np.sqrt(pi)*Q*erfcx(Q)
    F=gs+gd*(2-dip+np.tan(angle)**2*dip*K**2/np.maximum(2*T,1.e-20))
    density=np.maximum(1-pot/24,0)
    mass=density.sum()
    rng=np.random.default_rng(seed)
    y=np.sqrt(density)*(1.+.01*rng.normal(size=X.shape))
    norm=lambda a:a*np.sqrt(mass/np.sum(a*a))
    def fun(y):
        f=y*y
        h=ifft2(F*fft2(f)).real
        kin=ifft2(T*fft2(y)).real
        g=kin+y*(h+pot+c*abs(y)**3)
        E=(kin*y+f*(.5*h+pot+.4*c*abs(y)**3)).sum()/mass
        return E,g-y*(g*y).sum()/mass
    y=norm(y)
    E,g=fun(y)
    init=E
    step=.1
    B=1/(1+T+F.clip(min=0))
    for j in range(steps):
        scale=1/np.sqrt(1+pot/15)
        z=scale*ifft2(B*fft2(scale*g)).real
        z-=y*(z*y).sum()/mass
        if j%60==0:p=-z
        else:p=-z+min(4,max(0,np.sum(z*(g-last))/lasts))*p
        p-=y*(p*y).sum()/mass
        if (p*g).sum()>=0:p=-z
        last=g;lasts=(z*g).sum()
        if lasts/mass<1.e-16:break
        step=min(2,step*1.4)
        while step>1.e-10:
            t=norm(y+p*step)
            A,a=fun(t)
            if A<E:break
            step*=.5
        if step<1.e-10:break
        y,E,g=t,A,a
    f=y*y
    err=np.sqrt((g*g).sum()/mass)
    print('run',N,gs,angle,gd,j,round(init,6),round(E,6),f'{err:.3g}')
    assert E<init and abs(f.sum()/mass-1)<1.e-10 and f[R>11].max()<1.e-4
    return f,X,Y,R
def fit(f,X,Y,R):
    from scipy.ndimage import gaussian_filter
    m=(R<4.5)
    dx=X[0,1]-X[0,0]
    a=gaussian_filter(f,1/dx)
    q=2.76
    ph=q*np.array([Y,np.sqrt(.75)*X-Y/2,-np.sqrt(.75)*X-Y/2])
    C=(a*np.array([1+0*X,X,Y,X**2,Y**2,X*Y,*np.cos(ph),*np.sin(ph)]))[:,m].T
    y=f[m]
    assert np.linalg.matrix_rank(C)==12
    J=np.linalg.pinv(C)
    b=J@y
    e=np.linalg.norm(y-C@b)*np.linalg.norm(J[6:],2)
    u=b[6:9]-1j*b[9:]
    V=abs(u);B=u.prod().real
    de=(V+e).prod()-V.prod()
    flag='unresolved'
    if V.min()>e and B>de:flag='triad'
    if V[0]>e and max(V[1:])+e<.01:flag='stripe'
    # independent band pass difference in trap units
    k=2*pi*fftfreq(len(f),dx)
    rad=np.hypot(k[:,None],k[None,:])
    wave=ifft2(fft2(f)*((rad>1.9)&(rad<3.6))).real
    T=(rad>1.9)&(rad<3.6)
    kx,ky=np.meshgrid(k,k)
    W=abs(fft2(f*np.exp(-(R/6)**4))[T])**2
    ang=np.arctan2(ky[T],kx[T])
    print("harmonics 2,4,6",*(round(float(abs(W@np.exp(1j*l*ang))/W.sum()),5) for l in [2,4,6]))
    peaks=(f==maximum_filter(f,size=5))&(R<7.5)&(f>1.8)
    z=X[peaks]+1j*Y[peaks]
    local=[]
    for t in z[abs(z)<4.5]:
        delta=z-t
        nn=delta[(abs(delta)>1.8)&(abs(delta)<3.45)]
        if len(nn)>=5:local.append(abs(np.mean(np.exp(6j*np.angle(nn)))))
    print("peaks, interior with >=5 neighbours, sixfold order",len(z),len(local),round(float(np.mean(local)),4) if local else "-")
    ctr=np.sqrt(np.mean(wave[m]**2))
    edge=np.sqrt(np.mean(wave[(R>6)&(R<8)]**2))
    print('data',' '.join(f'{x:.6g}' for x in [*V,B,e,de,ctr,edge]),flag,flush=True)
if __name__=='__main__':
    for N in [96,144,192]:
        for gs,ang in [(.2,.04),(.2,.47),(.9,.04),(1.3,.47)]:
            fit(*solve(N,gs=gs,c=3,angle=ang))
            fit(*solve(N,gs=gs+20,c=3,angle=ang,gd=0))
