if not __debug__:
    raise SystemExit("Enable assertions")
import math
from fractions import Fraction as F
def row(a,n):
    return {n-1:n*(n-1-a)/a,n:-2*n*n/a,n+1:n*(n+1+a)/a} if n else {}
def coeff(a,m,K):
    # v[k] = i**k times a rational vector
    v=[{m:F(1)}]
    out=[F(1)]
    d=2*m*m/a
    for k in range(1,K+1):
        h={}
        for n in range(max(0,m-k),m+k+1):
            if n==m:continue
            y=sum(s*v[-1].get(j,0) for j,s in row(a,n).items())+(d+k-1)*v[-1].get(n,0)
            h[n]=y/(n-m)
        h[m]=-sum(s*h.get(j,0) for j,s in row(a,m).items())/F(k)
        out.append(sum(h.values()))
        v.append(h)
    return v,out
def test():
    for a in [F(1,10),F(1,3),F(2,3),F(1),F(3,2),F(2),F(7,2),F(8)]:
        for m in range(6):
            v,c=coeff(a,m,10)
            for k in range(1,len(v)):
                for n in range(18):
                    t=sum(s*v[k-1].get(j,0) for j,s in row(a,n).items())
                    assert t+(2*m*m/a+k-1)*v[k-1].get(n,0)==(n-m)*v[k].get(n,0)
            if m==0:assert c[2]==1/a
            if a==1 and m<=1:assert all(y==0 for y in c[3:])
            if a.denominator==1 and m<=a:
                assert all(all(not h[n]for n in h if n>a)for h in v)
            if m<=2 and a in (F(2,3),F(2),F(7,2)):
                print('a',a,'m',m,'sum v / i^k',*[str(x)for x in c[:4]])
    print('48 mode series through order 10')
if __name__=='__main__':test()
