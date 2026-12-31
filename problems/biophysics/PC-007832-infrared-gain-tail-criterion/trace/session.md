# PC-7832 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007832/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The construction uses a logarithmically varying tail. Review checked the stationary coupling, the tangent estimate with the transient constant mode, Gaussian Poincaré, and the separation between Gaussian subsequences and a fixed interacting law. The partial claim records the remaining range of gains.

## Session events

### 01 · 2026-12-31T05:54:26.712Z · github.search_issues

~~~text
{"query":"\"PC-7832\" OR \"PC-007832\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T05:58:41.137Z · github.search_issues

~~~text
{"query":"\"PC-7832\" OR \"PC-007832\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T06:02:00.557Z · Manuscript input

[7832_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A class with completely determined infrared limits
Consider $\partial_t h=\Delta G(h)+\sigma\xi$ in two dimensions with $\sigma>0$ and space-time white noise. Time has been rescaled to remove $\tau$, absorbing the noise factor in $\sigma$. Use a periodic square of side $L$ with fixed microscopic Fourier cutoff in physical units. After $x=L X$, $t=L^2 T$, the field carries no power of $L$ and the noise retains its strength. In macroscopic coordinates the model is exactly
~~~

~~~text
## 2. Pointwise scale of the nonlinear solution
Use normalized spatial measure. Write $\|z\|_{-1}^2=\langle z,A^{-1}z\rangle$ for mean-free fields. For finite $L$ the drift is Lipschitz. In the pinned model two solutions with the same noise satisfy
~~~

~~~text
## 3. From (5) to macroscopic Gaussianity
Differentiate (1) along a deterministic shift of the white noise by $v\in L^2(dt\,dX)$. The tangent field $u$ solves
~~~

~~~text
## 4. Arbitrarily small analytic perturbations
Fix an integer $J\ge1$, $D>0$ and $0<\epsilon<D/2$. Define an entire real gain by $G(0)=0$ and
~~~

~~~text
## 5. Scope
The conclusion concerns dynamic infrared laws under diffusive scaling of (1). It supplies a sufficient class with a necessary and sufficient convergence test within it, plus an obstruction to inferring convergence to a single Gaussian diffusivity from small coefficients. It does not classify gains beyond (2). In particular growing derivatives such as the one for a cubic gain, and the possibility of a genuinely interacting fixed point for more general stable gains, remain open. No claim of convergence of a formal infinite stability matrix is needed.
~~~

### 04 · 2026-12-31T06:02:00.620Z · File input

[7832_verify.py](../trajectory/verify.py)

~~~python
"""Deterministic consistency tests. The limit argument is analytic."""
from math import exp,log,sin,cos,pi,fsum,sqrt
from fractions import Fraction as F

def slope(log_x):
    # e^{-x^2/e^{2j}} in log coordinate, avoiding overflow
    def cut(j):
        t=2*(log_x-j)
        return 0.0 if t>8 else exp(-exp(t))
    lo=max(1,int(log_x)-10)
    return fsum(sin(log(j))*(cut(j+1)-cut(j)) for j in range(lo,int(log_x)+30))

print('r = log of the field amplitude; comparison is to sin(log r)')
for i in (1,3,7,11,17):
    x=exp(1.7*i)
    errors=[abs(slope(x+log(t))-sin(log(x))) for t in (.125,.5,1,2,8)]
    assert max(errors)<5/x
    print('r=%.5g uniform grid error %.4g'%(x,max(errors)))
print('Stationary linear point variance at unit diffusivity, unit noise')
for n in [8,32,128,512]:
    S=4*fsum(fsum(1/(k*k+l*l) for l in range(-k,k)) for k in range(1,n+1))
    # frequency shells have 8k points, corners assigned once
    assert 4*sum(1/k for k in range(1,n+1)) < S < 8*sum(1/k for k in range(1,n+1))
    print(n,'variance/log n = %.6g'%(S/(8*pi*pi*log(n))))

# Check the energy identities exactly on a mean-free discrete torus.
# L is positive -Delta and phi is the H^{-1} test vector.
n=7
def shift(a,i,j):return {(x,y):a[(x+i)%n,(y+j)%n] for x,y in a}
def lap(a):
    nbr=[shift(a,*h) for h in ((0,1),(1,0),(-1,0),(0,-1))]
    return {k:4*a[k]-sum(b[k] for b in nbr) for k in a}
def dot(a,b):return sum(a[k]*b[k] for k in a)
def gain(t):return 2*t+F(t,1)/(1+t*t)
def gainprime(t):return 2+(1-t*t)/(1+t*t)**2
def vec(z):return {(i,j):F((z*i+2*j*i+3*j+4)%17-8,13) for i in range(n) for j in range(n)}
for z in range(1,21):
    phi=vec(z)
    h=vec(z+2)
    D=lap(phi)
    B={k:gain(h[k]+D[k])-gain(h[k]) for k in D}
    C={k:gainprime(h[k])*D[k] for k in D}
    for T in (B,C):
        assert dot(phi,lap(T))==dot(D,T)>=dot(D,D)
print('40 exact nonlinear and tangent H^-1 contraction tests passed')
~~~

### 05 · 2026-12-31T06:02:02.908Z · Web search

~~~text
{"type":"search","query":null,"queries":["Wilson Cowan diffusive gains marginal Gaussian logarithmic diffusivity stochastic nonlinear diffusion 2d nonperturbative","\"Wilson-Cowan\" Tiberi stochastic dynamics fixed point higher powers marginal infrared"]}
~~~

### 06 · 2026-12-31T06:02:07.199Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
r = log of the field amplitude; comparison is to sin(log r)
r=5.4739 uniform grid error 0.1046
r=164.02 uniform grid error 0.005242
r=1.4727e+05 uniform grid error 1.218e-05
r=1.3222e+08 uniform grid error 1.707e-08
r=3.5572e+12 uniform grid error 5.238e-13
Stationary linear point variance at unit diffusivity, unit noise
8 variance/log n = 0.101888
32 variance/log n = 0.0919078
128 variance/log n = 0.0881935
512 variance/log n = 0.0862415
40 exact nonlinear and tangent H^-1 contraction tests passed
~~~

### 07 · 2026-12-31T06:02:27.490Z · Remote command

~~~text
python3 pack.py 7832
~~~

Output

~~~text
7832 problems/biophysics/PC-007832-infrared-gain-tail-criterion partial result 2026-12-31T06:02:25Z
~~~
