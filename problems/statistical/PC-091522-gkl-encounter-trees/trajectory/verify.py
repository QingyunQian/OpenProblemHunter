"""Run python3 verify.py in submission/. Requires a C++17 g++ with 128-bit integers.
Optional --reuse uses a histogram already generated from histogram.cpp.
"""
import subprocess,sys
from collections import Counter
if __name__=='__main__' and '--reuse' not in sys.argv:
    subprocess.run(['g++','-std=c++17','-O3','histogram.cpp','-o','histogram'],check=True)
    with open('histogram.dat','w') as f:
        subprocess.run(['./histogram'],stdout=f,check=True)

def tables(W):
    A=Counter()
    with open("histogram.dat") as f:
        for row in f:
            w,l,r,n,z,c = map(int,row.split())
            if w<=W:
                A[w,l,r,n,z]+=c
    assert set(t[0] for t in A)==set(range(1,W+1))
    return A

from fractions import Fraction as F

def certify(A,W,p0,p):
    # Small histories: z is the number of forced zero sites, including
    # three trailing zeros for each seed and additional internal padding.
    # Evaluate p^n (1-p)^z at its maximum over this whole interval.
    q=1-p
    Q=1-p0
    L=Counter()
    R=Counter()
    def wt(n,z):
        b=max(p0,min(p,F(n,n+z)))
        return b**n*(1-b)**z
    for (w,l,r,n,z),c in A.items():
        if l+r:
            v=wt(n,z)*c
            if l:L[w,l]+=v
            if r:R[w,r]+=v
    # Single long seeds: a leaf has n ones and at most 2n+1 zeroes.
    # For p <= 1/4 the weight is increasing. The extension factor of
    # length d is p*q^(d-1), d=1,2,3.
    assert 0<=p0<=p<=F(1,4)
    h=[0,1]
    for j in range(2,W+1):
        h.append(sum(p*q**(d-1)*h[j-d] for d in (1,2,3) if j>d))
    B=sum(p*i*q**(i-1) for i in (1,2,3))
    T=sum(p*q**3*h[j]*p*q**(d-1)*((j+d+1)/q**3+B/q**6)
          for d in (1,2,3) for j in range(W+1-d,W+1))
    # Two short children giving a long parent.
    for (j,l),v in L.items():
        for (i,r),u in R.items():
            T+=u*v*sum(Q**min(g-3,3)*(j+i+g+1)
                       for g in range(max(3,W+1-j-i),3+min(l,r)))
    # One short child and one long.
    C=F(0)
    for D in (L,R):
        for (j,l),v in D.items():
            C+=v*sum(Q**min(3,g-3)*(1+F(j+g,W+2)) for g in range(3,3+l))
    # Two long children.
    K=6*Q**3+F(3,W+2)*(1+Q+Q**2-3*Q**3)
    def up(v):
        return (v*10**7).__ceil__()
    print(p0,p,'T C K test (ceilings in units 1e-7)',
          up(T),up(C),up(K),up(C+4*K*T/(1-C)))
    assert C<1 and 4*K*T<(1-C)**2

if __name__=='__main__':
    W=32
    A=tables(W)
    from depth import tables as independent
    assert independent(19)==tables(19)
    print("all histogram entries checked independently through width 19")
    for left,right in [(0,200),(200,225),(225,240),(240,245),(245,250)]:
        certify(A,W,F(left,1000),F(right,1000))
    print('all interval certificates passed')
