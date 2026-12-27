import numpy as np
from scipy.linalg import eig,solve
from itertools import product
def model(R,L,gap,m,n,loss=.035):
    # units gn=hbar=M=1
    d=(1+gap**2)**.5-1
    c=(1+d)**.5
    h=16/(n+1)
    r=R-5+h*np.arange(1,n+1)
    v=-c*R/r
    p=np.exp(-.5*((r-R-7)/1.)**2)
    p/=np.linalg.norm(p)
    b=np.r_[p,np.zeros(n)]
    H=np.diag(h**-2+(m*m-.25)/(2*r*r)+1+d)-.5*(np.eye(n,k=1)+np.eye(n,k=-1))/h**2
    u=-.25j*(v[:-1]+v[1:])/h
    W=np.diag(m*L/r**2)+np.diag(u,1)+np.diag(u.conj(),-1)
    K=np.diag(loss+.55*np.exp(-(r-R+5)/1.2))+.20*np.outer(p,p)
    I=np.eye(n)
    M=np.block([[H+W-1j*K,I],[-I,-H+W-1j*K]])
    return M,b,.55*np.exp(-(r-R+5)/1.2)

w=np.arange(1,151)*.01
def data(R,L,g,m,n,check=False):
    M,b,K=model(R,L,g,m,n)
    z,V=eig(M)
    U=V@(solve(V,b)[:,None]/(w[None,:]-z[:,None]))
    r=1-.4j*(b@U)
    idler=.4*(b[:n]@U[n:])
    q=abs(U[:n])**2-abs(U[n:])**2
    core=.8*(K@q)
    balance=abs(r)**2-abs(idler)**2+core+.8*.035*q.sum(axis=0)
    err=max(abs(balance-1))
    if check:
        for j in [0,25,89,149]:
            err=max(err,abs(1-.4j*b@solve(w[j]*np.eye(2*n)-M,b)-r[j]))
    if err>1e-7 or max(z.imag)>=0:raise RuntimeError((err,max(z.imag)))
    radii=R-5+16*np.arange(1,n+1)/(n+1)
    inside=.8*(((K+.035)*(radii<R))@q)
    return z,r,inside,err
def fit(r,z):
    # common squeezer, passive splitting and recombination
    # identify only the effective relative coefficient of the filtered path
    q=z[(z.real>-.2)&(z.real<1.8)]
    tr=np.arange(len(w))%2==0
    Y=r-1
    # fit prompt plus resonant transfer to allow direct optical path
    f=(-q.imag[:,None])/(1j*(q[:,None]-w[None,:]))
    d=np.arange(17)*.5
    x=(f[:,None,:]*np.exp(1j*d[None,:,None]*w)).reshape(-1,len(w))
    C=(x[:,tr].conj()@Y[tr])/(abs(x[:,tr])**2).sum(axis=1)
    j=np.argmin(np.linalg.norm(C[:,None]*x[:,tr]-Y[tr],axis=1))
    y=1+C[j]*x[j]
    i=~tr
    rms=lambda a:np.sqrt(np.mean(abs(a)**2))
    return (q[j//len(d)],d[j%len(d)],abs(C[j]),np.angle(C[j]),
            rms((r-y)[i])/rms(r[i]),rms(np.angle((y*r.conj())[i])),rms((1-r)[i])/rms(r[i]))
def bands(mask):
    ids=np.where(mask)[0]
    return ','.join('%g-%g'%(w[ii[0]],w[ii[-1]]) for ii in np.split(ids,1+np.where(np.diff(ids)>1)[0]) if len(ii)) or '-'
def row(R,L,g,m,n):
    z,r,k,e=data(R,L,g,m,n,True)
    a=data(R,L,g,-m,n)[1]
    sub=(w>g+1e-7)&(w<m*L/R**2)&(abs(r)>1)&(abs(r)>abs(a))&(k<0)
    return z,r,k,sub,e
def main():
    print('R L gap m ; kappa Omega ; pole(real,-imag) delay modulus phase testError phaseError promptError ; gain,strict bands ; peakStrict ; meshDr meshPole mismatches')
    rec=[]
    for R,L,g,m in product([9,13],[7,22],[.1,.35],[2,4]):
        z,r,k,mask,e=row(R,L,g,m,200)
        z0,r0,_,mask0,_=row(R,L,g,m,100)
        pole,*a=fit(r,z)
        drift=min(abs(z0-pole))
        dif=max(abs(r-r0))
        rec.append([dif,drift,np.sum(mask!=mask0),e,a[-3],a[-2],a[-1],max(z.imag)])
        print(R,L,g,m,';',*(round(float(x),5) for x in ((1+g*g)**.25/R,L/R**2,pole.real,-pole.imag,*a)),';',bands(abs(r)>1),bands(mask),';', round(float(max(abs(r[mask])**2,default=0)),4),';',round(dif,5),round(drift,5),sum(mask!=mask0))
        if (R,L,g,m)==(9,22,.1,4):
            zz,rr,_,mm,_=row(R,L,g,m,320)
            print('refine',bands(mm),max(abs(rr-r)),min(abs(zz-pole)))
    print('max',np.max(rec,axis=0))
    print('median',np.median(rec,axis=0))
if __name__=='__main__':
    main()
