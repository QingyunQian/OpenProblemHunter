"""Exact distributions, accounting for conditional reserves in each row."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product

def p(k):
    return 1-F(1,2**k)

def reserve():
    # State before spending the next pair of arms. 0,1 = number of bridges.
    live={0:F(1),1:F(0)}
    out=defaultdict(F)
    reusable=F(0)
    for a in range(7,2,-1):
        empty,one=live[0],live[1]
        live={0:empty/2,1:empty/2+one/2+one/4}
        if one:
            out[a]+=one/4
        if a==4:
            reusable+=live[0]*64
            live[0]=F(0)
        if a==3:
            reusable+=live[1]*16
            live[1]=F(0)
    assert sum(live.values())==0
    P=sum(out.values())
    assert P==F(285,512)
    Q=(256-reusable)/P+2*104
    return Q,{a:z/P for a,z in out.items()}

def law():
    Q,L=reserve()
    # Bottom or top row. l,r are the outer vertical reserves after reflection,
    # h is the vertical reserve on each of the two inner ports.
    rows=defaultdict(F)
    for a,b,k in product(L,L,range(1,6)):
        rows[min(a,b),max(a,b),7-k]+=L[a]*L[b]*p(min(a,b))*F(1,2**k)
    R=sum(rows.values())
    S=F(0)
    for (a,b,h),w in rows.items():
        for (c,d,j),v in rows.items():
            S+=w*v*p(min(a,c))*p(min(b,d))*p(min(h,j))**2
    S/=R**2
    val=4*Q/R/S
    print('Single quadrant',Q,'reserve law',sorted(L.items()))
    print('Row acceptance',R,'final acceptance',S)
    print('Adaptive cost',val,float(val))
    print('Reduction relative to #32 (%)',float(100*(1-val/F(18398797304,3472875))))
    return val

def enumerate_quadrant():
    # Separate recursion on each decision outcome. Track payments before
    # stopping the trial and the unspent credit in each discarded trial.
    trials=defaultdict(F)
    def walk(r,c,prob,cost):
        if (r==4 and not c) or r==3:
            trials[0,cost-(64 if r==4 else 16)]+=prob
            return
        walk(r-1,c,prob/2,cost)
        if c:
            walk(r-1,True,prob/4,cost+104)
            trials[r-1,cost+104]+=prob/4
        else:
            walk(r-1,True,prob/2,cost)
    walk(8,False,F(1),256)
    res=defaultdict(F)
    assert sum(trials.values())==1
    for (r,cost),z in trials.items():
        if r: res[r]+=z
    success=sum(res.values())
    q=sum(v*k[1] for k,v in trials.items())/success
    assert (q,{a:z/success for a,z in res.items()})==reserve()

def fixed():
    # Success by trial four. Each 8-leaf replacement costs 128-32.
    s=1+F(1,16)-2*F(3,4)**4
    q=64+192/s+256
    return 4*q/p(4)**6

if __name__=='__main__':
    enumerate_quadrant()
    print('Compact cost',fixed(),float(fixed()))
    law()
