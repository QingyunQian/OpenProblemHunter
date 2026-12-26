# SPDX-License-Identifier: Apache-2.0
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq,minimize_scalar
K=600.
a=2.86
w=6.241509074*a*a*.75*a*np.sqrt(2)/3.
def f(q,x,stress,T=300.,adjust=0.,get=False):
    t=np.sin(np.pi*q*.5)**2
    core=40*t+K*(np.minimum(0.,q)**2+np.maximum(q-1.,0.)**2)-w*stress*q
    b0=256+(134+adjust)*t
    b2=256-67*t
    h=.08617333262*T
    z=(x+b0)/h
    r=(x+b2)/h
    potential=core-h*(np.logaddexp(0,z)+2.*np.logaddexp(0,r))
    if get:
        n,m=expit(z),expit(r)
        return potential,q,b0,b2,n,m,n+2*m
    return potential
def branch(x,stress,T,adjust,lo,res=60):
    t=-.15 if lo else .5
    d=.65/res
    a=np.linspace(t,t+.65,res+1)
    y=f(a,x,stress,T,adjust)
    cand=[(y[0],a[0]),(y[-1],a[-1])]
    for j in 1+np.flatnonzero((y[1:-1]<=y[:-2])&(y[1:-1]<=y[2:])):
        m=minimize_scalar(f,args=(x,stress,T,adjust),method='bounded',
                         bounds=(a[j-1],a[j+1]),options={'xatol':1.e-12})
        cand.append((m.fun,m.x))
    l,q=min(cand)
    return np.array(f(q,x,stress,T,adjust,True))
def compare(x,stress,T,adj=0,res=60):
    return np.array([branch(x,stress,T,adj,b,res) for b in (True,False)])
def gap(x,*args):
    t=compare(x,*args)
    return t[1,0]-t[0,0]
def roots(stress,T=300,adj=0,res=60):
    Q=np.arange(-650.,51.,5.)
    y=np.array([gap(x,stress,T,adj,res) for x in Q])
    return np.array([brentq(gap,Q[i],Q[i+1],args=(stress,T,adj,res))
                     for i in np.flatnonzero(y[:-1]*y[1:]<0)])
print('stress coefficient %.7f'%w)
for T in (200,300,400,500):
    for stress in (-.2,0.,.2):
        r=roots(stress,T)
        print(T,stress,len(r),*('%.5f'%x for x in r))
        for x in r:
            v=compare(x,stress,T)
            print('coordinates and loading',*(f'{z:.6f}' for z in v[:,[1,-1]].ravel()))
for stress in (-.2,0.,.2):
    for x in (-380,-335,-300,-255,-205,-160):
        v=compare(x,stress,300.)
        i=np.argmin(v[:,0])
        print(stress,x,i,*(f'{z:.5f}' for z in v[i]))
for adj in (-32.,32.):print('sensitivity',adj,roots(0.,300.,adj))

# Bracket checks using a separate mesh with a one-sided curvature bound.
u=np.linspace(-.15,.5,6001)
v=np.linspace(.5,1.15,6001)
tol=(2*K+(40+134)*np.pi**2/2)*(.65/6000)**2/8
margin=1.e9
for T in (200,300,400,500):
    x=np.linspace(-289.5,-256.,336)
    assert (f(0.,x,0.,T)-f(1.,x,0.,T)).min()-.15>22.5
    for stress in (-.2,0.,.2):
        ra=roots(stress,T)
        assert len(ra)==2 and ra[0]<-289.5 and ra[1]>-256.
        for j,root in enumerate(ra):
            for s in (-1,1):
                x=root+.001*s
                g=f(v,x,stress,T).min()-f(u,x,stress,T).min()
                assert (2*j-1)*s*g>tol
                margin=min(abs(g),margin)
print('gap error and minimum bracketing margin',f'{tol:.4g}',f'{margin:.4g}')
for j,x in enumerate(roots(0.)):
    a=compare(x,0.,300.)
    d=a[1]-a[0]
    pred=-w*d[1]/d[-1]
    fd=(roots(.001)[j]-roots(-.001)[j])/.002
    print('load derivative %.5f %.5f'%(pred,fd))
    assert abs(pred-fd)<.05
for p in (-.2,.2):
    print('gas fugacity ratios',p,*(f'{v:.6g}' for v in np.exp(2*(roots(p)-roots(0.))/(300*.08617333262))))
# Independent direct sum over all 8 occupancy configurations at 300 K.
for x in (-363.,-325.,-240.,-212.,-192.):
    for q in np.linspace(-.15,1.15,19):
        a=f(q,x,.2,300.,get=True)
        t=.08617333262*300.
        occ=(np.arange(8)[:,None]>>np.arange(3))%2
        Z=np.exp(occ @ (x+np.array([a[2],a[3],a[3]]))/t)
        assert abs(Z @ occ.sum(axis=1)/Z.sum()-a[-1])<1.e-11
        e=40*np.sin(q*np.pi/2)**2+K*(min(q,0)**2+max(q-1,0)**2)-w*.2*q
        assert abs(e-t*np.log(Z.sum())-a[0])<1.e-10
print("microstate sums agree")
