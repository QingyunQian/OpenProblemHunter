# Research record for PC-91728

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:13:12 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: 18609.

2027-01-02 00:21:16 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/4586.json) · PC-091728.

All infinitely many signal ranks simultaneously at four modes in the intermediate-noise regime. The certificate covers a closed real interval without sampling noise strengths.

## 2027-01-02 00:14:29 UTC · Literature search and source inspection

````text
"four" Gaussian crosstalk high rank theta positivity GUE trureturing positivity 4 modes proof 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-91728"
https://arxiv.org/abs/2612.03989
https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html
https://clopen.solutions/
Effective weak- and strong-noise positivity for four-mode GUE crosstalk - trureturing — Discovering truth (https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/truret
Gaussian tails and translated pairing - trureturing — Discovering truth (https://the-omega-institute.github.io/trureturing-mdbook/Blueprint/D5/S3/Fourier/ThetaGaussianPairing.html)
Replica order four for the (m, 1, 1) Gaussian state · trureturing knowledge (https://www.trureturing.org/knowledge/node/c5826515eb427f0e8b044121022eb3de656f743648007a083d9a484f46817963/)
Conjectures | trureturing (https://www.trureturing.org/conjectures.html?lang=en)
[2612.03989] Multiphoton classical shadow tomography in noisy linear-optical networks: Adjoint-tower inversion and coherent crosstalk (https://arxiv.org/abs/2612.03989)
Problems — clopen.solutions (https://clopen.solutions/)
````

## 2027-01-02 00:16:02 UTC · Inspect source

````text
https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html (1/512, weak noise, small noise, small-noise)
````

## 2027-01-02 00:16:56 UTC · Remote CPU check · certificate.py

````text
from collections import defaultdict, Counter
from itertools import combinations, combinations_with_replacement
from math import factorial, isqrt

def heat():
    a={(0,)*4:1}
    for i,j in list(combinations(range(4),2))*2:
        b=defaultdict(int)
        for m,v in a.items():
            for l,s in [(i,1),(j,-1)]:
                t=list(m); t[l]+=1
                b[tuple(t)]+=v*s
        a=b
    out=[]
    for j in range(7):
        out.append(a)
        b=defaultdict(int)
        for m,v in a.items():
            for i,e in enumerate(m):
                if e>=2:
                    t=list(m);t[i]-=2
                    b[tuple(t)]-=e*(e-1)*v
        a={m:v//(2*j+2) for m,v in b.items()}
        assert all(v%(2*j+2)==0 for v in b.values())
    assert out[-1][(0,)*4]==288
    return out[::-1]

def rows(Q):
    pol=heat()
    assert sum(abs(v) for a in pol for v in a.values())<=2**30
    sums=defaultdict(lambda:[0]*7)
    b=isqrt(2*Q)
    for i,j,h in combinations_with_replacement(range(-b,b+1),3):
        m=(i,j,h,-i-j-h)
        if m[3]<h:continue
        q=sum(t*t for t in m)//2
        if q>Q:continue
        s=sum(max(t,0) for t in m)
        mult=24
        for v in Counter(m).values():mult//=factorial(v)
        for l,d in enumerate(pol):
            sums[q,s][l]+=mult*sum(v*i**a*j**c*h**e*m[3]**f for (a,c,e,f),v in d.items())
    return sums

from math import comb
Q=1200
S=isqrt(2*Q)
N=100
R=1<<600
data=rows(Q)
f=factorial(N)
W=[[comb(N-i,j-i) if i<=j else 0 for i in range(N+1)] for j in range(N+1)]
def cell(p,b):
    # x=(p-u)/b on 0<=u<=1
    assert 16<=p and 4*(p-1)>=b and p<=3*b
    L=300
    A=sum((-p)**j*b**(L-j)*(factorial(L)//factorial(j)) for j in range(L+1))
    d=b**L*factorial(L)
    assert R*3**(L+1)<factorial(L+1)
    z=(R*A)//d
    assert 0<z<R
    fixed=f*b**(N+6)*R
    e=[R]
    for q in range(Q):e.append(e[-1]*z//R)
    C=[[0]*(N+1) for s in range(S+1)]
    # Truncate the exponential, keeping terms of total degree <= N.
    coeff=[[(-1)**j*comb(t,j)*p**(t-j)*b**(6-t) if j<=t else 0 for t in range(7)] for j in range(7)]
    byq=defaultdict(list)
    for (q,s),poly in data.items():
        if not e[q]:continue
        a=[sum(x*y for x,y in zip(row,poly))*e[q] for row in coeff]
        byq[q].append((s,a))
    for q,items in byq.items():
        r=f*b**N
        for j in range(N+1):
            t=r
            for s,a in items:
                C[s][j]+=t*a[0]
            for h in range(1,min(6,N-j)+1):
                for s,a in items:
                    C[s][j+h]+=t*a[h]
            if j<N:
                assert (r*q)%(b*(j+1))==0
                r=r*q//(b*(j+1))
    margin=fixed//10**67
    def test(P,k):
        # Positivity in the Bernstein basis. Short circuit with a power bound.
        if P[0]+sum(min(0,t) for t in P[1:])>margin:return
        for j in range(N+1):
            h=sum(x*y for x,y in zip(W[j][:j+1],P))
            assert h>margin*comb(N,j),(p,b,k,j,h/fixed/comb(N,j))
    test([-sum(s*C[s][j] for s in range(S+1)) for j in range(N+1)],-1)
    for i in range(3):
        for s in range(1,S+1):
            C[s]=[x+y for x,y in zip(C[s-1],C[s])]
    for k,P in enumerate(C):test(P,k)

for b in (8,16,32,64):
    for p in range(min(32,3*b),16,-1):cell(p,b)
    print("b",b,"passed",flush=True)
print("certified",S,len(data))
````

## 2027-01-02 00:18:12 UTC · Output · python3 certificate.py

````text
b 8 passed
b 16 passed
b 32 passed
b 64 passed
certified 48 4370
````

## 2027-01-02 00:20:21 UTC · Comparison with the open submission

````text
https://github.com/OpenRSI-Foundation/physics-commons/issues/18609
[PC-91728] Solution: All-strength positivity at each fixed rank for sufficiently many modes and a sharp parity law
The new regime is uniform in rank at four modes. The previous submission takes the mode count large for each fixed rank.
````

## 2027-01-02 00:20:21 UTC · Manuscript and verification notes

## Reduction to 50 inequalities per cell

Use the variance convention of the card and $x=\sigma^2$. As in the four-mode source below let $m\in\mathbb Z^4$ have sum zero, $q=|m|^2/2$ (an integer), $s=\|m\|_1/2$, and
$$
 F(z)=e^{-\Delta/2}\prod_{i<j}(z_i-z_j)^2,\qquad
 W_m=F(\sqrt{x}m)e^{-qx}.
$$
The exponential of the Laplacian terminates at order six. We retain the factor 288 in all computations. The character numerator multiplied by 288 is
$$
 N_k=\sum_{s\le k}\binom{k-s+2}{2}W_m .
$$
Its sign is that of the requested multiplier. To recall the normalization, expand the difference of squared complete homogeneous characters of degrees $k,k-1$. Exponent vectors differing by $m$ have common remainder of mass $k-s$, giving the displayed multiplicity by subtraction. The GUE eigenvalue density is the Gaussian times squared Vandermonde normalized by 288 relative to four standard normals. Gaussian shifting by $i\sqrt{x}m$ gives the displayed polynomial since its initial degree is 12. These are the source reductions, not new here.

Put $A=\sum W_m$ and $B=-\sum s W_m$. One has $A\ge0$ by periodizing the distribution of the three phase differences from coordinate four. Indeed $W_m/288$ are its Fourier coefficients, absolutely summable for $x>0$, so the sum is the value of a continuous nonnegative density relative to normalized Haar measure. Direct differencing yields
$$
 N_{k+1}-N_k=(k+2)A+B-\sum_{s>k+1}(k+2-s)W_m .
$$
For $q\le1200$, $s\le\sqrt{2q}<49$. Thus for $k\ge48$ the last term involves only the discarded tail and $|k+2-s|\le s$ there. In fact after combining with the tail of $B$, the tail coefficient is either $-s$ or $-(k+2)$, so one tail bound suffices. It is enough to verify positivity with margin of the **truncations** of $B$ and $N_0,\ldots,N_{48}$. This bypasses resolving a very small fully wrapped density numerically.

## Error budget in the unnormalized sums

All estimates below hold on $[1/4,3]$. The code checks the coefficient one-norm of $F$ is at most $2^{30}$. For $q>1200$ there are at most $64q^2$ choices by counting the first three coordinates. The multiplicity for the low ranks or the absolute tail coefficient above is at most $3q$. Thus the discarded absolute contribution is at most
$$
 192\cdot2^{30}6^6\sum_{q>1200}q^9 e^{-q/4}<10^{-80}.
$$
For example the ratio is below $4/5$ and $e^{-300}<10^{-130}$.

On each of the 56 cells put $x=(p-u)/b$, $0\le u\le1$, as in the final loop. Then $p\ge17$, $b\ge8$. In the retained terms the sum of absolute polynomial coefficient norms in $u$, including multiplicities but excluding exponentials, is below $10^{42}$. Indeed there are at most $99^3$ lattice points, multiplicities at most 1225, and the per-point bound is $2^{30}(2400\cdot 25/8)^6$ by substitution and $(p+1)/b\le25/8$.

Expand $e^{-pq/b}e^{qu/b}$ through **total** degree 100 including the polynomial. The first omitted exponential index is at least 95. With $z=pq/b$, $e^{-z}z^j/j!\le1$, so discarded terms cost at most $10^{42}\sum_{j\ge95}17^{-j}<10^{-73}$.

Use $R=2^{600}$. The degree-300 exponential at $-p/b$ has error below $1/R$ by the alternating remainder. Flooring after multiplication by $R$ therefore gives error at most $2/R$ in real units. Successive fixed-point products, each with a floor, give error at most $3q/R$ for the $q$th power by induction, since both factors are at most one. This includes any values rounded to zero. The resulting total error is at most
$$
 10^{42}(3600/R)e^{150}<10^{-70},
$$
using $q/b\le150$. All remaining operations used for the comparisons are exact.

## Replaying the certificate

Run `python3 certificate.py` with assertions on. The code expands the discriminant and applies the Laplacian recurrence with exact division. It enumerates ordered representatives and restores orbit sizes by factorials. The common polynomial denominator is $100!\, b^{106}R$. Each exponential column uses integer $100!\, b^{100}(q/b)^j/j!$. Three cumulative sums in $s$ give the binomial weights.

For each polynomial $P=\sum_i P_i u^i$ in integer numerator units, the program first tests a crude lower bound and otherwise checks every Bernstein coefficient
$$
 \binom{100}{j}^{-1}\sum_{i=0}^j \binom{100-i}{j-i}P_i .
$$
The degree-100 Bernstein basis is nonnegative and sums to one. The threshold is the common denominator divided by $10^{67}$ and rounded down, still above $0.99\cdot10^{-67}$ after rescaling. All cells pass. This exceeds the combined error, proving the strict claims including cell boundaries.

The 56 closed cells run from 1/4 to 3. The program checks 4,370 distinct (q,s) rows including the origin. Its floating expression is confined to failure diagnostics. The output records the four completed groups.

## 2027-01-02 00:20:30 UTC · Review and revision

````text
Use the conservative bound 2 times ten to the minus seventy for fixed-point error.
````

## 2027-01-02 00:21:30 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: #18609 [PC-91728] Solution: All-strength positivity at each fixed rank for sufficiently many modes and a sharp parity law.
````

[Official statement for PC-91728](https://openrsi.foundation/openrsi-physics/commons/p/PC-091728/)

- [Four-mode normalization and earlier exterior intervals](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html)
- [Baumann et al., multiphoton tomography](https://arxiv.org/abs/2612.03989)
