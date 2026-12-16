"""Exact quartet certificate for a dense nonsymmetric 8-by-8 center."""
from itertools import combinations
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O")

I = range(8)
K = [
    [0, -4, 4, 1, -1, -1, -2, -2],
    [4, 0, -2, 5, 3, 5, 2, 2],
    [-4, 2, 0, 0, 1, -2, 4, 0],
    [-1, -5, 0, 0, -1, -1, -5, 1],
    [1, -3, -1, 1, 0, -5, 5, -3],
    [1, -5, 2, 1, 5, 0, -3, 0],
    [2, -2, -4, 5, -5, 3, 0, -5],
    [2, -2, 0, -1, 3, 0, 5, 0],
]
D = Q(1, 1000)
unit = 1 << 72

def lower_sqrt(x):
    assert x >= 0
    return Q(isqrt((x.numerator*unit*unit)//x.denominator), unit)

def upper_sqrt(x):
    return lower_sqrt(x) + Q(1,unit)

def center():
    # Solve (14I+K) V = 14I-K by exact Gauss-Jordan elimination.
    assert all(K[i][j]==-K[j][i] for i in I for j in I)
    B = [[Q(14*(i==j)+s*K[i][j]) for s in (1,-1) for j in I] for i in I]
    for j in I:
        B[j] = [x/B[j][j] for x in B[j]]
        for i in I:
            if i!=j:
                B[i] = [x-B[i][j]*y for x,y in zip(B[i],B[j])]
    assert all(B[i][j]==(i==j) for i in I for j in I)
    return [row[8:] for row in B]

V = center()
assert all(sum(V[i][k]*V[j][k] for k in I)==(i==j) for i in I for j in I)
magnitudes = {abs(v) for row in V for v in row}
assert len(magnitudes)==64 and 0 not in magnitudes
assert max(magnitudes)>Q(1,2)
cuts = list(combinations(I,4))
energy = min(2*sum(V[i][j]**2 for i in A for j in B) for A in cuts for B in cuts)
assert energy > 1
print("Orthogonality, 64 distinct nonzero magnitudes and all 4900 cut energies above 1 passed.")
v = [V[i][i] for i in I]
a = list(map(abs,v))
gap = sum(a)-2*sum(sorted(a)[-3:])
assert gap > 8*D and min(a)>D

def minor(T):
    i,j,k = T
    return (V[i][i]*(V[j][j]*V[k][k]-V[j][k]*V[k][j])
          - V[i][j]*(V[j][i]*V[k][k]-V[j][k]*V[k][i])
          + V[i][k]*(V[j][i]*V[k][j]-V[j][j]*V[k][i]))

def shapes(A):
    c = {i:minor(j for j in A if j!=i) for i in A}
    samples = []
    for j in A[1:]:
        i=A[0]
        k,l=[x for x in A if x not in (i,j)]
        rlo=max(abs(a[i]-a[j]),abs(a[k]-a[l])) + 2*D
        rhi=min(a[i]+a[j],a[k]+a[l]) - 2*D
        if rlo>=rhi:
            continue
        for t in range(1,20):
            r=(rlo*(20-t)+rhi*t)/20
            def pair(p,q):
                x=(r*r+a[p]**2-a[q]**2)/(2*r)
                y2=a[p]**2-x*x
                y=lower_sqrt(y2)
                assert y>0
                # Absolute changes when each diagonal entry moves by at most D.
                dx=D*(a[p]+a[q]+D)/r
                dy=(D*(2*a[p]+D)+dx*(2*abs(x)+dx))/y
                # Squared heights use the common p-coordinate for both entries.
                err=(D+dx+dy)*(abs(c[p])/a[p]+abs(c[q])/a[q])
                # The center's sqrt truncation has error less than 1/unit.
                slope=c[p]/v[p]-c[q]/v[q]
                err+=abs(slope)/unit
                return c[p]*x/v[p]+c[q]*(r-x)/v[q], y*slope, err
            u,b,e=pair(i,j)
            w,d,h=pair(k,l)
            err=e+h+12*D
            for sign in (-1,1):
                m2=(u-w)**2+(b-sign*d)**2
                samples.append((lower_sqrt(m2)-err, upper_sqrt(m2)+err))
    assert samples
    return min(h for _,h in samples),max(b for b,_ in samples)

cover=[]
for u in range(1,8):
    A=tuple(i for i in I if (u&i).bit_count()%2==0)
    B=tuple(i for i in I if i not in A)
    cover.extend(combinations(A,3))
    cover.extend(combinations(B,3))
    l,h=shapes(A)
    p,q=shapes(B)
    # Round guaranteed overlap margins down to millionths.
    margins=[int(10**6*x//1) for x in (q-l,h-p)]
    print(u,A,B,*margins)
    assert min(margins)>0
assert sorted(cover)==list(combinations(I,3))
print("All 56 triples covered. Certified operator-norm radius",D)
