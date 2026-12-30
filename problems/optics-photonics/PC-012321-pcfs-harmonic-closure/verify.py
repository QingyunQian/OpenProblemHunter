"""Reanalyse Delteil, Buil & Hermier (CC BY 4.0, doi:10.5281/zenodo.18771837).
Run with Python 3, SciPy and NumPy. SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
import hashlib
root=Path(__file__).resolve().parent
if not (root/'raw').is_dir():root=Path.cwd()
raw=root/'raw'
def load(f,h):
    p=raw/(f+'.txt')
    binary=p.read_bytes()
    assert h in [hashlib.md5(s).hexdigest() for s in (binary,binary.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n'))]
    return np.loadtxt(p)
inputs=[
('Fig5a_PCFS_0p3mW','839d43756ff7907b16473e14dead6fdf'),
('Fig5b_PCFS_1mW','6c5773558962c2f669a5dcb231f5f604'),
('Fig5c_PCFS_2mW','584d60645cffedee5c69f3a3d6b3dd9f'),
('Fig5d_PCFS_4mW','b993e9fd0ff9d28b432f9a765639a0ca')]
def data(f,h):
    a=load(f,h)
    return a[:,0],a[:,1::2],a[:,2::2]
def profiles():
    for inp in inputs:
        x,y,s=data(*inp)
        def score(b,i=0,j=1):
            w=np.exp(-b*x*x)
            return np.sum((y[:,j]-w*y[:,i])**2/(s[:,j]**2+w*w*s[:,i]**2))
        def rscore(r):
            a=np.array([-r,1.,r-1])
            return np.sum((y@a)**2/((s*s)@(a*a)))
        print(inp[0],'df',len(x)-1)
        for i,j in [(0,1),(1,2)]:
            opt=minimize_scalar(score,args=(i,j),bounds=(0,20),method='bounded')
            print('G',i+1,j+1,'delta b, score',np.round([opt.x,opt.fun],5))
        opt=minimize_scalar(rscore,bounds=(0,1),method='bounded')
        print('affine reset, r and score',np.round([opt.x,opt.fun],5))
def bounds():
    x,y,s=data(*inputs[1])
    for m,f in [(2,0),(3,0),(3,.01),(3,.02)]:
        lo,hi=y-m*s-f,y+m*s+f
        def at(d):return np.flatnonzero(np.isclose(x,d))[0]
        l=lo[at(.1),1]
        g=lo[at(.80),1]-hi[at(.80),2]
        a=hi[at(1.3),0]
        # Supremum tau_1 / infimum tau_2 for third-decade log bins.
        eta=10**(-2/3)
        r=max(g,0)**eta
        bound=l**13*r
        d1,d2=at(.65),at(.45)
        bmin=np.log(lo[d1,1]/hi[d1,2])/x[d1]**2
        bmax=np.log(hi[d2,1]/lo[d2,2])/x[d2]**2
        print(m,f,'L,g,r,lower,observed upper, G lower and upper',np.round([l,g,r,bound,a,bmin,bmax],6))
        if m==3 and f<=.01:assert bound>a and bmin>bmax
        # Allow positive mixtures of centered Gaussian increments in the reference.
        if m==3:
            ga=lo[d1,1]-hi[d1,2]
            stronger=l**13*max(ga,0)**eta
            print('clock using .65 ns gap, lower, upper',np.round([ga,stronger,a],7))
            assert stronger>a
            for start in (.10,.20):
                i=at(start)
                weight=(x[d1]**2-x[d2]**2)/(x[d1]**2-x[i]**2)
                upper=hi[i,2]**weight*hi[d1,2]**(1-weight)
                print('reference .45 ns weight, required upper, observed lower',np.round([weight,upper,lo[d2,2]],7))
                assert upper<lo[d2,2]
    # Published fitted weights serve only as a separate consistency diagnostic.
    t,u,e=load('Fig9b_a','8ce1551b097ce76e278d3876aded03c1').T
    upper=(u[2]+2*e[2])**(t[6]/t[2]/10**(1/3))
    lower=u[6]-2*e[6]
    print('reset weights cross-check',t[[2,6]],upper,lower)
    assert upper<lower
def consistency():
    x,y,s=data(*inputs[1])
    v=np.array([1,-3,4,-4,3,-1])
    k=np.arange(1,len(v))
    c=np.array([2*(v[:-j]@v[j:]) for j in k])*np.exp(.1*k/1.9)
    loc=[np.flatnonzero(np.isclose(x,.1*j)).item() for j in k]
    base=v@v+c@y[loc,2]
    upper=base+abs(c)@(3*s[loc,2]+.02)
    need=-(base+abs(c)@(3*s[loc,2]))/abs(c).sum()
    print("PSD coefficients, nominal, upper, necessary floor",c,base,upper,need)
    assert upper<0 and need>.02
    # A common family for the two viable columns.
    f=np.array([1.,10.])
    for law,a,B,L in [('redraw',.811,2.89,2.153),('OU',.850,2.86,.955)]:
        for m in (1000,10000):
            # Uniform time weighting over each third-decade bin.
            ends=10**np.array([-1/6,1/6])
            t=np.linspace(*ends,m+1)
            t=.5*(t[1:]+t[:-1])
            q=np.exp(-L*f[:,None]*t[None,:])
            z=np.exp(-B*x[:,None,None]**2)
            g=(q+(1-q)*z) if law=='redraw' else z**(1-q)
            pred=np.exp(-a*x[:,None])*g.mean(axis=-1)
            err=abs(y[:,:2]-pred)
            # A monotone integrand in [0,1] has quadrature error at most 1/m.
            print(law,m, 'guaranteed upper on box fraction',
                  ((err+1/m)/(3*s[:,:2]+.02)).max(axis=0))
            assert ((err+1/m)<3*s[:,:2]+.02).all()
def forecast():
    T2=load('Fig6_coherence_time','0cb095a78a767ec132a378c86b4fb0c1')[1,1]
    R=load('FigS4a_time_traces','9f614a4a0ef3ef7e141a0bf33f43ce36')[:,1:3].mean(axis=0).sum()
    print('T2, total rate as labeled',T2,R)
    # Short-lag pair model at t=32 us, d=.50 ns. Gaussian and complete resets
    # agree exactly at d. V is an assumed single-photon fringe visibility.
    r=.54;B=3.;d=.50;V=.8
    h=np.exp(-2*d/T2);z=np.exp(-B*d*d)
    b=-np.log(r+(1-r)*z)/(d*d)
    prob=lambda c:(1+V**2*c/2)/2
    G=lambda j:h**j*np.exp(-b*(j*d)**2)
    J=lambda j:h**j*(r+(1-r)*np.exp(-B*(j*d)**2))
    assert abs(G(1)-J(1))<1e-12 and J(2)>G(2)
    print('h,z,b,C1,G2,J2,Delta',np.round([h,z,b,G(1),G(2),J(2),J(2)-G(2)],7))
    N=100000
    print('two settings, expected hours at quoted rate, 2 us bin',2*N/R**2/2e-6/3600)
    print('Gaussian binning bound for OU over 31-33 us',6*(B*d*d*2/(31*np.e))**2/4*h*h)
    print('Gaussian fourier closure error for h relative error 3%',G(2)*(.97**-2-1))
    # Wider uniform bin for a finite acquisition, with rates set at bin centre.
    t=np.linspace(22,42,40001)
    rg=np.exp(np.log(1-b/B)*t/32)
    rj=r**(t/32)
    vals=lambda f: (f[0],f[1],f[1]-f[0]**4/h**2)
    mean=lambda a:(a[0]/2+a[-1]/2+np.sum(a[1:-1]))/(len(a)-1)
    for F in [lambda m:mean(h**m*z**((1-rg)*m*m)),lambda m:mean(h**m*(rj+(1-rj)*z**(m*m)))]:
        print('20 us uniform bin C1, C2, D',np.round(vals([F(1),F(2)]),6))
    print('20 us pair-hours label rate and 1 kcps',np.round([2*N/rr**2/20e-6/3600 for rr in (R,1000)],4))
    rng=np.random.default_rng(831097)
    for name,fn in [('Gaussian',G),('reset',J)]:
        # Check the characteristic functions by drawing increments.
        eps=rng.normal(size=300000)*np.sqrt(2*(b if name=='Gaussian' else B))
        if name=='reset':eps[rng.random(len(eps))<r]=0.
        arr=np.array([np.cos(j*d*eps).mean()*h**j for j in [1,2]])
        print(name,'direct increment simulation',np.round(arr,6))
        np.testing.assert_allclose(arr,[fn(1),fn(2)],atol=.003)
        C=lambda j:2*(2*rng.binomial(N,prob(fn(j)),size=30000)/N-1)/V**2
        c1,c2=C(1),C(2)
        stat=c2-c1**4/h**2
        print(name,'mean, sd, 1%, 99%, fraction above midpoint',np.round([stat.mean(),stat.std(),*np.quantile(stat,[.01,.99]),np.mean(stat>(J(2)-G(2))/2)],6))
if __name__=='__main__':
    consistency()
    profiles()
    bounds()
    forecast()
    print('PASS')
