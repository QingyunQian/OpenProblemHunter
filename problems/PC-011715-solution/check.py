# SPDX-License-Identifier: Apache-2.0
"""Complex amplitudes, same smooth Weyl reference for all staircases."""
from math import comb,isqrt
import numpy as np
from scipy.special import j1

pi=np.pi
a=pi/8
b=(1+1/np.sqrt(2))/2
d=b/(2*a)
h=d*d-3/(8*a)
def x(q):
    return d+np.sqrt(q*q+h)
def q(x):
    return np.sqrt((x-d)**2-h)

def weight(m,n):
    g=np.gcd(m,n)
    m,n=m//g,n//g
    rot=(m+n)%2==0
    m,n=np.where(rot,(m+n)//2,m),np.where(rot,(m-n)//2,n)
    mult=g*g*(1+rot.astype(int))
    k=(m-n-1)//2
    val=np.zeros(len(k),dtype=np.int64)
    l=val.copy()
    active=np.flatnonzero((n>1)&(k>0))
    while len(active):
        N,K=n[active],k[active]
        i=active[2*K+1<N]
        j=active[2*K+1>2*N]
        z=active[(N<2*K+1)&(2*K+1<2*N)]
        assert len(i)+len(j)+len(z)==len(active)
        val[i]+=n[i]//(2*k[i]+1)*(l[i]*k[i]+(2*l[i]+1)*k[i]**2)
        n[i]%=2*k[i]+1
        val[j]+=k[j]//n[j]*(2*l[j]+1)*(n[j]**2-n[j])//2
        k[j]%=n[j]
        K,N=k[z],n[z]
        val[z]+=((2*l[z]+1)*(2*K*K+N*N-N-2*N*K+K)+K)//2
        k[z],n[z]=N-K-1,2*K-N+1
        l[z]+=1
        active=active[(n[active]>1)&(k[active]>0)]
    return mult*val

def band(U,V):
    # Enumerate an annulus with padding. Count the omitted prefix by columns.
    lo=int(x(U))-3
    hi=int(x(V))+4
    start=0
    ms,ns=[],[]
    for n in range(1,hi):
        i=max(n,isqrt(max(0,lo*lo-n*n)))
        j=isqrt(hi*hi-n*n)
        start+=i-n
        if j>i:
            ms.append(np.arange(i+1,j+1))
            ns.append(np.full(j-i,n))
    m,n=np.concatenate(ms),np.concatenate(ns)
    e=m*m+n*n
    ids=np.lexsort((n,e))
    e=e[ids]
    m,n=m[ids],n[ids]
    amps=weight(m,n)
    ranks=np.arange(start+1,start+1+len(m))
    R=np.sqrt(ranks/a)
    Y=q(np.sqrt(e))
    assert max(R[0],Y[0])<U and min(R[-1],Y[-1])>V
    r=(U<R)&(R<=V)
    y=(U<Y)&(Y<=V)
    nr=np.flatnonzero(r)
    assert ranks[nr[0]]==int(a*U**2)+1 and ranks[nr[-1]]==int(a*V**2)
    bins=np.flatnonzero(y & np.r_[True,np.diff(e)!=0])
    cuts=np.r_[bins,np.flatnonzero(y)[-1]+1]
    return (np.arctan2(n,m),amps,cuts),R[r],amps[r],Y[bins],np.add.reduceat(amps,np.r_[bins,np.flatnonzero(y)[-1]+1])[:-1],np.diff(np.r_[bins,np.flatnonzero(y)[-1]+1])

def shell(s2):
    # s2 is the squared length in units of (2 pi)^2.
    if int(s2)!=s2:
        return 0
    r=isqrt(int(s2))
    return sum(u*u+v*v==s2 for u in range(-r,r+1) for v in range(-r,r+1))

def window(U,V,orders):
    T=V-U
    angles,R,rankwt,Y,blockwt,sizes=band(U,V)
    g=rankwt.mean()
    print('q=%.4f..%.4f, ranks %d, average loops %.4f'%(U,V,len(R),g))
    print('order   Q           C           -disk/8      shell       boundary       rank-floor     centered')
    # Smooth terms by composite Gauss integration.
    nodes,ws=np.polynomial.legendre.leggauss(12)
    nseg=int(np.ceil(10*T))
    grid=U+T*((np.arange(nseg)[:,None]+(1+nodes)/2)/nseg).ravel()
    wg=np.tile(ws,nseg)/(2*nseg)*np.sin(pi*(grid-U)/T)**8*(128/35)
    X=x(grid)
    # Integrate a step starting at score t in [U,V] exactly against
    # sin^8 window times exp(-2*pi*i*s*(q+d)).
    coef=np.array([(-1)**i*comb(8,4+i)/70 for i in range(-4,5)])
    def series(t):
        return (t-U)/T, np.exp(2j*pi*(t-U)/T)
    r0,r1=series(R)
    y0,y1=series(Y)
    for letter,j in orders:
        s2=j*j/(2 if letter=='D' else 1)
        s=np.sqrt(s2)
        p=2j*pi*s
        freq=p*T
        scale=np.exp(-p*(U+d))
        def steps(t,w):
            # Evaluate the 9-term Laurent polynomial at exp(2*pi*i*y).
            c=coef/(freq-2j*pi*np.arange(-4,5))
            return scale*(np.exp(-freq*t)*np.polynomial.polynomial.polyval(w,c)/w**4-np.exp(-freq)*sum(c))
        kernel=wg*np.exp(-p*(grid+d))
        smooth=kernel @ (a*(grid**2-U**2))
        sr=steps(r0,r1)
        sy=steps(y0,y1)
        Q=sr @ rankwt/g-smooth
        C=sy @ blockwt/g-smooth
        floor=sr.sum()-smooth
        inv=smooth-sy @ sizes
        centered=sr @ (rankwt/g-1)-sy @ (blockwt/g-sizes)
        boundary=0
        for scale_x in (1.,np.sqrt(2.)):
            axis=scale_x*np.arange(int(x(U)/scale_x)+1,int(x(V)/scale_x)+1)
            boundary+=(steps(*series(q(axis))).sum()-kernel @ ((X-x(U))/scale_x))/2
        disk=inv-boundary
        main=-shell(s2)*kernel @ (X*j1(2*pi*X*s))/(8*s)
        assert abs(floor)<1.e-5
        if j==1 and letter=='D':
            assert shell(s2)==0 and abs(boundary+1j/(4*pi))<.0002
            assert abs(centered)<.025
        if j==1 and letter=='A':
            assert abs(disk-main)<.0002 and abs(Q)>5*abs(C)
        assert abs(Q-C-floor-centered-disk-boundary)<1.e-9
        z=[Q,C,disk,main,boundary,floor,centered]
        print(letter+str(j),' '.join(f'{v.real:.5f}{v.imag:+.5f}i' for v in z),flush=True)
        if s2 in (25,50):
            th,amp,cut=angles
            center=np.arctan(3/4 if s2==25 else 1/7)
            for width in (.055,.11):
                distance=abs(th-center)/width
                f=(1+np.cos(pi*np.clip(2*distance-1,0,1)))/2
                pts=np.add.reduceat(amp*f,cut)[:-1]
                value=sy @ pts/g-smooth*pts.sum()/blockwt.sum()
                print('  angular',width, f'{value.real:.5f}{value.imag:+.5f}i')

if __name__=='__main__':
    assert weight(np.array([9,18,13]),np.array([4,8,5])).tolist()==[4,16,8]
    terms=[('D',1),('D',2),('D',3),('A',1),('A',2),('A',5),('D',10)]
    for U,V in [(373.,533.),(2200.,2560.),(np.sqrt(38877209/a),np.sqrt(39269906/a))]:
        window(U,V,terms)
