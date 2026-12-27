"""Exact finite-pulse checks. No approximation of an infinite train."""
from fractions import Fraction as F
from math import comb

def purity(m):
    # Integrate populations in physical time. X is their time Gramian.
    # h_i(delay) is the conditional coherence including both ladder
    # factors. It obeys h'_i = -d_i h_i + r_i h_{i+1}, h_i(0)=r_i.
    r = [(i+1)*(m-i) for i in range(m+1)]
    d = [F(r[i]+r[i+1],2) for i in range(m)]
    X, Y = {}, {}
    for i in range(m):
        for j in range(m):
            X[i,j] = F(int(i==j==0)+r[i-1]*X.get((i-1,j),0)
                       +r[j-1]*X.get((i,j-1),0),r[i]+r[j])
    for i in reversed(range(m)):
        for j in reversed(range(m)):
            Y[i,j] = (r[i]*r[j]+r[i]*Y.get((i+1,j),0)
                       +r[j]*Y.get((i,j+1),0))/(d[i]+d[j])
    assert all(X[i,j]==X[j,i] and Y[i,j]==Y[j,i] for i,j in X)
    assert all(sum(X[i,j] for j in range(m))*r[i]<=1 for i in range(m))
    return F(2,m*m)*sum(X[k]*Y[k] for k in X)

def checks(m,eta,I):
    p=[comb(m,k)*eta**k*(1-eta)**(m-k) for k in range(m+1)]
    slope=var=F(0)
    for i,u in enumerate(p):
        for j,v in enumerate(p):
            a,b=j*(1+i*I),i*(1+j*I)
            slope += u*v*(a+b-(i-j)**2)/2
            var += u*v*((i-j+1)**2*a+(i-j-1)**2*b)/4
    assert slope == eta**2*(m+m*m*I)
    bound = slope*slope/var
    if eta==1:
        assert bound==2*m*(1+m*I)
    else:
        assert bound<=2*m*eta/(1-eta)
    if I==1:
        # Direct diagonal single-mode QFI, including empty neighbors.
        exact=F(0)
        for i in range(1,m+2):
            for j in range(m+1):
                a=p[i]*p[j] if i<=m else 0
                b=p[i-1]*p[j+1] if j<m else 0
                if a+b:
                    exact+=(a-b)**2*i*(j+1)/(a+b)
        assert bound<=exact

for m in (1,2,3,4,8,12,16,24):
    I = purity(m)
    assert 0<I<=1
    if m==1: assert I==1
    print(m,"purity floor in 1e-6 units",int(I*10**6))
    for eta in (F(1,5),F(1,2),F(2,3),F(9,10),F(1)):
        for val in (I,F(0),F(1)):
            checks(m,eta,val)
print("PASS 120 count tests, including 40 direct single-mode QFI comparisons")
