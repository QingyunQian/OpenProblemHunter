"""Enclose the largest symmetric interval of viable static amplitude errors.
Obtain rigor.py from Zhang & Cui, PC-90121 #1782, revision 695eb7915bb097dd98e32fe476e604f5aaf51019.
Put its directory on PYTHONPATH. Run with assertions enabled and python-flint 0.9.0.
"""
import sys,hashlib,os
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
from datetime import datetime,timezone
import json
import rigor as r

def split(coeff,t):
    """Exact de Casteljau restriction to [0,t] and [t,1]."""
    assert 0<=t<=1
    a=[coeff[0]];b=[coeff[-1]]
    while len(coeff)>1:
        coeff=[u+(v-u)*t for u,v in zip(coeff[:-1],coeff[1:])]
        a.append(coeff[0]);b.append(coeff[-1])
    return a,b[::-1]

def interval(coeff,lo,hi):
    assert 0<=lo<=hi<=1 and hi>0
    return split(split(coeff,hi)[0],lo/hi)[1]

def run(path,jobs=4,degree=28):
    if not __debug__:raise RuntimeError('Assertions required')
    assert degree>=2 and degree%2==0
    raw=r.read(path)
    print('input SHA256',hashlib.sha256(Path(path).read_bytes()).hexdigest(),flush=True)
    total=Q(0)
    for n,V,nominal in [(4,20,9999),(6,15,9995),(8,12,9990)]:
        rows=r.pulse(raw,n)
        T=sum(x[0] for x in rows)
        total+=T
        if n!=8:
            value=r.value(n,V,rows,Q(0))
            assert value-r.ERR>Q(nominal,10000)
            print('N',n,'T',r.ball(T).str(22),'nominal',r.ball(value).str(20),'error <= 2^-88',flush=True)
    # Evaluate 29 full-space samples, uniform in [-0.025,0.025].
    a=Q(1,40)
    xx=[a*Q(2*i-degree,degree) for i in range(degree+1)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        vals=list(pool.map(r.sample,[(8,12,rows,x) for x in xx]))
    assert vals[degree//2]-r.ERR>Q(999,1000)
    print('N 8 T',r.ball(T).str(22),'nominal',r.ball(vals[degree//2]).str(20),'error <= 2^-88')
    print('Total T',r.ball(total).str(22))
    R=16*a*sum(d*o for d,o,_,_ in rows)
    error=(R/degree)**(degree+1)/(degree+1)+r.ERR*(1<<degree)
    print('degree',degree,'R',r.ball(R).str(12),'uniform error',r.ball(error).str(12))
    b=r.bernstein(vals)
    goal=Q(995,1000)
    def check(e):
        c=interval(b,(a-e)/(2*a),(a+e)/(2*a))
        bound=min(c)-error
        end=min(c[0],c[-1])+error
        return bound,end,('-' if c[0]<c[-1] else '+')
    lower=Q(1,50);upper=a
    print('Certified F at ±2% and between exceeds',r.ball(check(lower)[0]).str(17))
    assert check(lower)[0]>goal and check(upper)[1]<goal
    # Two-sided test, no assumption that the fidelity is monotone.
    for _ in range(32):
        m=(lower+upper)/2
        lb,ub,side=check(m)
        if lb>goal:lower=m
        elif ub<goal:upper=m
        else:break
    print('radius lower',lower,r.ball(lower).str(16),'uniform lower fidelity',r.ball(check(lower)[0]).str(17))
    print('radius upper',upper,r.ball(upper).str(16),'failing endpoint',check(upper)[2],'upper fidelity there',r.ball(check(upper)[1]).str(17))
    print('enclosure width',r.ball(upper-lower).str(9))
    assert upper-lower<Q(1,10**7)
    print('PASS')
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
