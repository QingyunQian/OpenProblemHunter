"""Exact comparisons only, no numerical diagonalization."""
from fractions import Fraction as F
from itertools import product,combinations
from math import comb

def repeated(A):
    # tr(A^(i+j)) is a Vandermonde Gram matrix for the real eigenvalues.
    n=len(A)
    B=[list(row) for row in A]
    traces=[n]
    for t in range(1,2*n-1):
        traces.append(sum(B[i][i] for i in range(n)))
        if t<2*n-2:
            B=[[sum(x*y for x,y in zip(row,col)) for col in A] for row in B]
    G=[traces[i:i+n] for i in range(n)]
    last=1
    for i in range(n):
        if not G[i][i]:return True
        for j in range(i+1,n):
            for k in range(i+1,n):
                G[j][k]=(G[i][i]*G[j][k]-G[i][k]*G[j][i])//last
        last=G[i][i]
    return False
def examples(n):
    # Global negation fixes A00. Sign switching fixes the rest of row zero.
    slots=[(i,j) for i in range(1,n) for j in range(i,n)]
    for vals in product((-1,1),repeat=len(slots)):
        A=[[1]*n for _ in range(n)]
        for (i,j),v in zip(slots,vals):A[i][j]=A[j][i]=v
        yield A
def twin(A,i,j):
    # Signed coordinate difference is an eigenvector.
    if A[i][i]!=A[j][j]:return None
    s={A[k][i]*A[k][j] for k in range(len(A)) if k not in [i,j]}
    if len(s)!=1:return None
    return A[i][i]-s.pop()*A[i][j]
def occurrences(A):
    pairs=list(combinations(range(len(A)),2))
    lam={p:twin(A,*p) for p in pairs}
    triple=double=0
    for p,q in combinations(pairs,2):
        if lam[p] is None or lam[p]!=lam[q]:continue
        if set(p)&set(q):triple+=1
        else:double+=1
    assert triple%3==0
    return triple//3,double
def verify():
    for n in range(3,7):
        count=rep=loc=trip=dbl=0
        for A in examples(n):
            count+=1
            a,b=occurrences(A)
            trip+=a
            dbl+=b
            yes=repeated(A)
            if a+b:
                assert yes
                loc+=1
            rep+=yes
        assert F(trip,count)==F(16*comb(n,3),4**n)
        assert F(dbl,count)==F(36*comb(n,4),4**n)
        print(n,'reduced samples',count,'repeated',F(rep,count),'block union',F(loc,count),'first moment',F(trip+dbl,count))
if __name__=='__main__':verify()
