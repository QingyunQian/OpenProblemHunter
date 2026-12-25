# PC-2969 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T06:12:05.507898+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Critical box crossings for a Bargmann–Fock series with uniform coefficients",
  "number": 2969,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-2969",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T06:12:05.508288+00:00 · Literature search and source review

```text
{
  "query": "Non-Gaussian Bargmann-Fock coefficients, box crossings, RSW and universality",
  "opened": [
    "https://arxiv.org/pdf/2207.13448",
    "https://arxiv.org/pdf/1605.08605"
  ],
  "finding": "Question 6.6 concerns replacing the Gaussian coefficients. Use Beffara and Gayet Theorem 1.1 only for the Gaussian field."
}
```

### 2026-12-25T06:12:05.508377+00:00 · Research note

Instead of approximating the field at the origin, take two transverse crossing corridors where at least one coordinate is of order R. Group coefficients by floor of the square root of each index. Only polylogarithmic many moments per block are needed for uniform polynomial accuracy.

### 2026-12-25T06:12:05.508428+00:00 · Research note

For symmetric uniform coefficients the first density correction after exponential tilting has degree four. Summing squared Hellinger costs over the blocks gives the convergent estimate polylog(R) times sum of 1/((1+j)(1+k))^2 for max(j,k) at least R/8. This also handles the blocks on the axes. Monotonicity of kernel coefficients in the first quadrant allows a common Gaussian mean shift to transfer a strict crossing.

### 2026-12-25T06:12:24.114114+00:00 · Write exploratory program

```text
def check(x):
    if not x:raise ArithmeticError
from fractions import Fraction as F
from math import log, exp, factorial, sqrt, fsum, lgamma
def leverage(j,D):
    # Gram-Schmidt for P(m) times the Poisson amplitude. The common normalization cancels.
    m=2*j+1
    w=[F(1)]
    for i in range(1,m):
        w.append(w[-1]*F((2*j+1)**2,4*(j*j+i)))
    diag=[F(0)]*m
    basis=[]
    def dot(u,v):
        return sum(a*b*c for a,b,c in zip(u,v,w))
    for k in range(D+1):
        u=[F((i-j)**k) for i in range(m)]
        for v,norm in basis:
            z=dot(u,v)/norm
            u=[a-z*b for a,b in zip(u,v)]
        norm=dot(u,u)
        check(norm>0)
        basis.append((u,norm))
        diag=[a+b*b*c/norm for a,b,c in zip(diag,u,w)]
    check(sum(diag)==D+1 and max(diag)<=1)
    return max(diag)
for j in (8,32,128,256):
    h=leverage(j,4)
    check(h*(1+j)<100)
    print('block',j,'max leverage x 10^6 (floor)',int(h*10**6))
for R in (16,32,64,128,256):
    # Exact sum over differences of squares of one-dimensional sums
    a=sum(F(1,j*j) for j in range(1,4*R+2))
    b=sum(F(1,j*j) for j in range(1,R//8+1))
    cost=a*a-b*b
    check(cost*R<=32)
    print('scale',R,'R times squared-cost proxy x 1000 (floor)',int(cost*1000*R))
# Fourth-order cancellation in the univariate uniform MGF
check(F(3,6)==F(1,2) and F(9,120)-F(1,8)==-F(1,20))
for j in (15,100,500):
    c=j+0.5
    for x in (c-2,c+2):
        for m in (j*j,j*j+j,j*j+2*j):
            u=(m-j*j-j)*log(x/c)
            poly=fsum(u**n/factorial(n) for n in range(38))
            exact=exp(-x*x/2+m*log(x)-lgamma(m+1)/2)
            approx=exp(-c*c/2+m*log(c)-lgamma(m+1)/2+(c*c-x*x)/2+(j*j+j)*log(x/c))*poly
            check(abs(exact-approx)<1e-8)
print('kernel factorization and fourth coefficient OK')
```

### 2026-12-25T06:13:36.734964+00:00 · Write exploratory program

```text
def check(x):
    if not x:raise ArithmeticError
from fractions import Fraction as F
from math import log, exp, factorial, sqrt, fsum, lgamma
def leverage(j,D):
    # Gram-Schmidt for P(m) times the Poisson amplitude. The common normalization cancels.
    m=2*j+1
    w=[F(1)]
    for i in range(1,m):
        w.append(w[-1]*F((2*j+1)**2,4*(j*j+i)))
    diag=[F(0)]*m
    basis=[]
    def dot(u,v):
        return sum(a*b*c for a,b,c in zip(u,v,w))
    for k in range(D+1):
        u=[F((i-j)**k) for i in range(m)]
        for v,norm in basis:
            z=dot(u,v)/norm
            u=[a-z*b for a,b in zip(u,v)]
        norm=dot(u,u)
        check(norm>0)
        basis.append((u,norm))
        diag=[a+b*b*c/norm for a,b,c in zip(diag,u,w)]
    check(sum(diag)==D+1 and max(diag)<=1)
    return max(diag)
for j in (8,16,32,48):
    h=leverage(j,4)
    check(h*(1+j)<100)
    print('block',j,'max leverage x 10^6 (floor)',int(h*10**6))
for R in (16,32,64,128,256):
    # Exact sum over differences of squares of one-dimensional sums
    a=sum(F(1,j*j) for j in range(1,4*R+2))
    b=sum(F(1,j*j) for j in range(1,R//8+1))
    cost=a*a-b*b
    check(cost*R<=32)
    print('scale',R,'R times squared-cost proxy x 1000 (floor)',int(cost*1000*R))
# Fourth-order cancellation in the univariate uniform MGF
check(F(3,6)==F(1,2) and F(9,120)-F(1,8)==-F(1,20))
for j in (15,100,500):
    c=j+0.5
    for x in (c-2,c+2):
        for m in (j*j,j*j+j,j*j+2*j):
            u=(m-j*j-j)*log(x/c)
            poly=fsum(u**n/factorial(n) for n in range(38))
            exact=exp(-x*x/2+m*log(x)-lgamma(m+1)/2)
            approx=exp(-c*c/2+m*log(c)-lgamma(m+1)/2+(c*c-x*x)/2+(j*j+j)*log(x/c))*poly
            check(abs(exact-approx)<1e-8)
print('kernel factorization and fourth coefficient OK')
```

### 2026-12-25T06:13:37.436983+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "block 8 max leverage x 10^6 (floor) 755906\nblock 16 max leverage x 10^6 (floor) 504679\nblock 32 max leverage x 10^6 (floor) 296537\nblock 48 max leverage x 10^6 (floor) 209198\nscale 16 R times squared-cost proxy x 1000 (floor) 17493\nscale 32 R times squared-cost proxy x 1000 (floor) 20921\nscale 64 R times squared-cost proxy x 1000 (floor) 23041\nscale 128 R times squared-cost proxy x 1000 (floor) 24224\nscale 256 R times squared-cost proxy x 1000 (floor) 24848\nkernel factorization and fourth coefficient OK\n",
  "stderr": ""
}
```

### 2026-12-25T06:14:03.183898+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "block 8 max leverage x 10^6 (floor) 755906\nblock 32 max leverage x 10^6 (floor) 296537\nblock 128 max leverage x 10^6 (floor) 84372\nblock 256 max leverage x 10^6 (floor) 43137\nscale 16 R times squared-cost proxy x 1000 (floor) 17493\nscale 32 R times squared-cost proxy x 1000 (floor) 20921\nscale 64 R times squared-cost proxy x 1000 (floor) 23041\nscale 128 R times squared-cost proxy x 1000 (floor) 24224\nscale 256 R times squared-cost proxy x 1000 (floor) 24848\nkernel factorization and fourth coefficient OK\n",
  "stderr": ""
}
```

### 2026-12-25T06:14:51.307980+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T06:14:54.037227+00:00 · python3 -IB check.py

```text
block 8 max leverage x 10^6 (floor) 755906
block 16 max leverage x 10^6 (floor) 504679
block 32 max leverage x 10^6 (floor) 296537
block 48 max leverage x 10^6 (floor) 209198
scale 16 R times squared-cost proxy x 1000 (floor) 17493
scale 32 R times squared-cost proxy x 1000 (floor) 20921
scale 64 R times squared-cost proxy x 1000 (floor) 23041
scale 128 R times squared-cost proxy x 1000 (floor) 24224
scale 256 R times squared-cost proxy x 1000 (floor) 24848
kernel factorization and fourth coefficient OK

```

### 2026-12-25T06:14:57.733260+00:00 · python3 -IOB check.py

```text
block 8 max leverage x 10^6 (floor) 755906
block 16 max leverage x 10^6 (floor) 504679
block 32 max leverage x 10^6 (floor) 296537
block 48 max leverage x 10^6 (floor) 209198
scale 16 R times squared-cost proxy x 1000 (floor) 17493
scale 32 R times squared-cost proxy x 1000 (floor) 20921
scale 64 R times squared-cost proxy x 1000 (floor) 23041
scale 128 R times squared-cost proxy x 1000 (floor) 24224
scale 256 R times squared-cost proxy x 1000 (floor) 24848
kernel factorization and fourth coefficient OK

```
