from collections import Counter
def tr(a):
 t=l=r=0
 w=a.bit_length()
 while a:
    l=max(l,t+1-(a&-a).bit_length())
    r=max(r,a.bit_length()-w)
    a=a&((a>>1)|(a>>3))|~a&(a<<1)&(a<<3)
    t+=1
 return l,r
def tables(W):
 # overcount by counting every admissible binary parenthesization
 words=[[] for _ in range(W+1)]
 A=Counter()
 for w in range(1,W+1):
    stack=[(1,0,1)]
    def add(a,n,z):
        l,r=tr(a)
        A[w,l,r,n,z]+=1
        if l+r and w<=W-5: words[w].append((a,l,r,n,z))
    while stack:
        a,b,n=stack.pop()
        if b==w-1:add(a,n,w-n+3)
        for j in range(1,min(3,w-b-1)+1):stack.append(((a<<j)|1,b+j,n+1))
    for i in range(2,w-4):
        for j in range(2,w-i-2):
            g=w-i-j
            for a,l,r,n,z in words[i]:
                if r<g-2:continue
                for b,k,s,m,y in words[j]:
                    if k>=g-2:add(a|(b<<(i+g)),n+m,z+y+min(3,g-3))
    print('width',w,'retained for joins',len(words[w]),flush=True)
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
    W=24
    A=tables(W)
    for left,right in [(0,200),(200,220),(220,230)]:
        certify(A,W,F(left,1000),F(right,1000))
    print('all interval certificates passed')
