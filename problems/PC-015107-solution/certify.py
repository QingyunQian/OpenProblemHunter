# SPDX-License-Identifier: Apache-2.0
"""Interval verification of finite entry into two different asymptotic regimes."""
from flint import arb as R, arb_series as Series, ctx
ctx.prec=256
ORDER=36
ctx.cap=ORDER+1

gamma=R(19)/80
lam=(4*R(3).sqrt()*R.pi()*gamma).sqrt()
kappa=R(3)/(2*gamma*lam)
V0=R(6000000000).sqrt()
unit=V0/(100*kappa)
def start(rho):
    p=list(map(R,[1000,2000,3000]))
    z=[100/(v*v.sqrt()) for v in p]
    x=[(-3*lam/(100*v.sqrt())).sin()/t for v,t in zip(p,z)]
    q=8*R.pi()*(gamma*lam)**2*rho*(V0/100)**2
    x[2]=(q-x[0]*x[1])/(x[0]+x[1])
    c=[(1-(a*b)**2).sqrt() for a,b in zip(x,z)]
    assert all(abs(a*b)<R(29)/10000 for a,b in zip(x,z))
    assert q>0 and all(t<0 for t in sums(x))
    return x+c+z+[R(0),R(1)]

def sums(v):
    a,b,c=v
    return b+c,a+c,a+b
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def expansion(y):
    return dot(y[3:6],sums(y[:3]))
def qval(x):
    a,b,c=x[:3]
    return a*b+(a+b)*c
def rhs(y,f):
    x,c,z,t,v=y[:3],y[3:6],y[6:9],y[9],y[10]
    s=sums(x)
    d=qval(x)*f
    return ([i*d for i in c]+[i*j*j*(i*l-d) for i,j,l in zip(x,z,s)]
        +[-i*j*l for i,j,l in zip(c,z,s)]+[v*unit,v*dot(c,s)/3])
def slope(y,f):
    dy=rhs(y,f)
    return dot(dy[3:6],sums(y[:3]))+dot(y[3:6],sums(dy[:3]))

def jet(y,f,r):
    coefs=[[v] for v in y]
    for j in range(1,r+1):
        fn=rhs([Series(a,j) for a in coefs],f)
        for a,b in zip(coefs,fn):
            a.append(b[j-1]/j)
    return coefs

def tube(y,h,f):
    I=(h/2)*R(1,1)
    b=y
    for j in range(10):
        t=[v+I*d for v,d in zip(y,rhs(b,f))]
        if all(v.contains_interior(u) for v,u in zip(b,t)):
            return b
        b=[R(v.mid(),v.rad()*R(5)/4+R(2)**(-140)) for v in t]
    return None
def evalpolys(p,s):
    def value(a):
        x=a[-1]
        for c in reversed(a[:-1]):x=x*s+c
        return x
    return list(map(value,p))
def step(y,h,f):
    b=tube(y,h,f)
    if b is None:return
    if not (qval(b)>0 and all(t>0 for t in b[6:9]) and b[10]>0):return
    if not (expansion(b)>0 or expansion(b)<0 or slope(b,f)>0 or slope(b,f)<0):return
    coeff=jet(b,f,ORDER)
    if not all(abs(a[-1]*h**ORDER)<R(2)**-130 for a in coeff):return
    p=jet(y,f,ORDER-1)
    for a,r in zip(p,coeff):a.append(r[-1])
    return evalpolys(p,h),p

def sign(x):
    if x>0:return 1
    if x<0:return -1
    raise ArithmeticError('ambiguous sign')
def isolate(p,h,initial):
    l=R(0)
    for j in range(32):
        m=(l+h)/2
        if sign(expansion(evalpolys(p,m)))==initial:l=m
        else:h=m
    root=evalpolys(p,l.union(h))
    return root[9],root[10]*V0

def integrate(f,rho,end):
    y=start(rho)
    roots=[]
    work=[R(1)/16]*(end*16)
    count=0
    pos=R(0)
    while work:
        h=work.pop()
        r=step(y,h,f)
        if r is None:
            if h<R(2)**-17:raise ArithmeticError([pos,y])
            work.extend([h/2,h/2])
            continue
        yn,p=r
        a=sign(expansion(y))
        if a!=sign(expansion(yn)):
            roots.append(isolate(p,h,a))
            print('event',a,roots[-1],flush=True)
        pos+=h
        count+=1
        y=yn
    assert pos==R(end) and len(roots)==3 and sign(expansion(y))==1
    print('steps',count,'end',end,'proper time',y[9].str(13),flush=True)
    return y,roots

def positive_margin(x):
    assert x>0
    return x.str(12)
def run(case):
    print(case,flush=True)
    dust=R(1)/3
    if case=='original dust':
        y,r=integrate(dust,R(1)/1000000,24)
        u=[-x for x in y[:3]]
        d=[-c for c in y[3:6]]
        print('U/100',*(positive_margin(x) for x in u))
        print('d',*(positive_margin(c) for c in d))
        assert all(4*i>j for i in u for j in u) and all(4*i>1 for i in d)
        print('escape certified')
        return
    if case=='radiation':
        f=R(2)/9
        y,r=integrate(f,R(1)/1000000,21)
    else:
        assert case=='dust variant'
        f=dust
        y,r=integrate(f,R(17)/20000000,40)
    A,B,c,d=[-y[i] for i in [0,1,3,4]]
    print('A/100 B/100 c d',*(positive_margin(x) for x in (A,B,c,d)))
    u=(1/A+1/B)/y[8]
    assert 0<u and u<f/(1-f)
    F=u/(1-u*y[2]*y[8])**(1/f)
    limit=f*(1-f)**((1-f)/f)
    print('u F limit',u.str(13),F.str(13),limit.str(13))
    print('winding certified, margin',positive_margin(limit-F))

if __name__=='__main__':
    for case in ('original dust','dust variant','radiation'):
        run(case)
