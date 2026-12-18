from math import asin,log
from itertools import groupby
def test(N,k,mode):
    r=[.05]*k+[.06+.03*(j+.5)/(N-k) for j in range(N-k)]
    n=N
    last=t=0
    jumps=[]
    for x,g in groupby(r):
        m=len(list(g))
        if mode=='creep':
            a=n/N
            t+=log((.12-a*last)/(.12-a*x))/a
        elif mode=='cycle': t=asin(x/.11)
        else: t=x/.01
        vec=(0,-x) if mode=='compression' else (x,0)
        mid=[v/2 for v in vec]
        if abs(sum(v*v for v in mid)-x*x/4)>1e-14: raise ArithmeticError
        ds=m*x/N
        de=m*x*x/(2*N)
        jumps.append((m/N,ds,de,t))
        last=x
        n-=m
    if abs(jumps[0][1]/.05-k/N)>1e-12 or abs(jumps[0][2]/.00125-k/N)>1e-12: raise ArithmeticError
    return max(j[0] for j in jumps)
for N in [200,2000]:
    for k in [N//10,N//4,N//2]:
        b=[test(N,k,v) for v in ['startup','creep','cycle','compression']]
        if b!=[k/N]*4: raise ArithmeticError
        print(N,b)
