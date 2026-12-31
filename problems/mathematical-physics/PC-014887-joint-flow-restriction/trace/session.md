# PC-14887 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014887/) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

The related literature searches compare the single-test Hecke case with the desired simultaneous claim, and concern the analytic tools used in §§2–4. The script checks the determinant and phase identities and illustrates the cell count. The estimates, angular splitting and tightness are in the written proof.

## Session events

### 01 · 2026-12-31T06:51:02.928Z · Web search

~~~text
{"type":"search","query":"quantum ergodic restriction submanifold higher codimension geodesic restriction Zelditch Galkowski Hilbert modular restriction 2026 noncompact density-one L2 norm","queries":null}
~~~

### 02 · 2026-12-31T06:51:03.182Z · Web search

~~~text
{"type":"search","query":null,"queries":["Hilbert Maass restrictions dissipation density one restriction L2 bounds noncompact hyperbolic quantum ergodicity diagonal Asai conductor 2026 Hilbert modular surface","Hilbert Maaß cusp forms density one common subsequence restriction dissipation Asai 2026 equidistribution restriction"]}
~~~

### 03 · 2026-12-31T06:51:04.673Z · github.search_issues

~~~text
{"query":"\"PC-14887\" OR \"PC-014887\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 04 · 2026-12-31T06:51:59.131Z · Web search

~~~text
{"type":"search","query":null,"queries":["uniform joint Weyl law for fixed-width boxes Hilbert modular cusp forms spectral window real quadratic SL(2) Weyl law Efrat Lindenstrauss Brumley Milićević asymptotic","Hilbert modular cusp forms Weyl law region spectral parameters thin strips diagonal real quadratic field Asai conductor 3/4 Hilbert Maas forms Humphries Thorner theorem"]}
~~~

### 05 · 2026-12-31T06:52:00.044Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2403.14591","pattern":"Weyl"}
~~~

### 06 · 2026-12-31T06:52:00.513Z · Web search

~~~text
{"type":"search","query":"Toth Zelditch quantum ergodic restriction hypersurface Cauchy data local cutoff glancing FIO pseudodifferential h restriction spectral cluster proof stationary phase theorem quantum ergodicity","queries":null}
~~~

### 07 · 2026-12-31T06:54:45.904Z · Web search

~~~text
{"type":"search","query":null,"queries":["Hilbert modular group functional equation scattering Maaß Selberg truncation Euler Hecke characters logarithmic derivative real quadratic Hilbert Maass Eisenstein series local mass","Weyl law for cusp forms short intervals boxes PSL(2,R)^d Kelmer harmonic analysis joint spectrum spherical automorphic forms"]}
~~~

### 08 · 2026-12-31T06:54:46.309Z · Web openPage

~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2403.14591"}
~~~

### 09 · 2026-12-31T06:54:48.173Z · Web search

~~~text
{"type":"search","query":null,"queries":["trace formula Hilbert modular group joint spectrum Laplacian SL2(real quadratic) sum over lattice l Selberg continuous term elliptic Hilbert Maass cusp forms Weyl law short intervals Efrat Kelmer","Weyl law cuspidal Hilbert modular group spectral parameters boxes uniform spectral density Hilbert modular surfaces joint spectrum dimension formula trace formula strips"]}
~~~

### 10 · 2026-12-31T06:55:27.697Z · Web search

~~~text
{"type":"search","query":"Moore ergodicity theorem geodesic flow Hilbert modular surface locally symmetric joint quantum ergodicity product hyperbolic planes Kelmer","queries":null}
~~~

### 11 · 2026-12-31T06:55:28.022Z · Web search

~~~text
{"type":"search","query":"semiclassical Fourier integral operators canonical graph stationary phase symbol square FIO quantizing symplectic map principal symbol change density Zworski Dyatlov semiclassical Schrodinger propagator theorem Egorov","queries":null}
~~~

### 12 · 2026-12-31T06:55:28.428Z · Web search

~~~text
{"type":"search","query":null,"queries":["Hilbert modular surfaces cusps unit group coordinates constant term real quadratic Hilbert Maass Fourier expansion unit fundamental domain y1 y2 SL2 log","eliminating eisenstein series annihilating kernels cusp forms product structural Weyl law Hilbert modular Venkatesh Lindenstrauss multiplication sinusoidal spectral parameter"]}
~~~

### 13 · 2026-12-31T06:55:28.893Z · Web search

~~~text
{"type":"search","query":"Selberg transform hyperbolic plane spherical Plancherel inversion compact support hyperbolic kernel radial Paley Wiener theorem t tanh sphere averaging formula eigenfunction notes","queries":null}
~~~

### 14 · 2026-12-31T06:55:48.381Z · File input

[14887_verify.py](../trajectory/verify.py)

~~~python
"""Exact checks of determinant, unit characters and box estimates."""
from fractions import Fraction as Q
import sympy as s
a,b,c,d=s.symbols('a b c d')
p=s.Matrix([a+c,b+d,(a*a+b*b)/2,(c*c+d*d)/2])
jac=s.factor(p.jacobian([a,b,c,d]).det())
assert s.expand(jac**2-(a*d-b*c)**2)==0
print("Momentum-energy Jacobian:",jac)
for m in range(-5,6):
    for t in (s.Rational(6,17),s.Rational(3,5)):
        l,r=t+m,t-m
        for x in (l,-l):
            for y in (r,-r):
                assert s.sin(s.pi*(x+y)/2)*s.sin(s.pi*(x-y)/2)==0
print('Constant-mode spectral lines and all sign choices PASS')
# Integer positive cells M,L with M=max, M*(1+M-L)<=X.
for X in (81,625,4096,14641,65536):
    totals=[0]*4
    for M in range(1,X+1):
        for L in range(max(1,M+1-X//M),M+1):
            totals[0]+=M*L
            totals[1]+=M*s.integer_nthroot(L,2)[0]
            totals[2]+=s.integer_nthroot(M*L,2)[0]
            if 10*L<=X:totals[3]+=M*L
    u,v,w,z=totals
    assert u<=2*X**3 and v**2<=4*X**5 and w<=2*X**2
    print(X,'normalized cubic count, sqrt-weighted count, low-band weight',*(round(float(Q(t,X**i)),6) for t,i in [(u,3),(w,2),(z,3)]))
print('PASS (illustrative finite tests only)')
~~~

### 15 · 2026-12-31T06:56:05.368Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Momentum-energy Jacobian: -a*d + b*c
Constant-mode spectral lines and all sign choices PASS
81 normalized cubic count, sqrt-weighted count, low-band weight 0.398419 0.727481 0.003714
625 normalized cubic count, sqrt-weighted count, low-band weight 0.39964 0.783263 0.004181
4096 normalized cubic count, sqrt-weighted count, low-band weight 0.400448 0.80658 0.004632
14641 normalized cubic count, sqrt-weighted count, low-band weight 0.400589 0.813925 0.004766
65536 normalized cubic count, sqrt-weighted count, low-band weight 0.40066 0.818402 0.004818
PASS (illustrative finite tests only)
~~~

### 16 · 2026-12-31T06:57:14.839Z · Web openPage

~~~text
{"type":"openPage","url":"https://pure.manchester.ac.uk/ws/portalfiles/portal/60707267/qe_hyperbolic.pdf"}
~~~

### 17 · 2026-12-31T06:57:15.606Z · github.search_issues

~~~text
{"query":"\"PC-14887\" OR \"PC-014887\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 18 · 2026-12-31T06:58:34.960Z · Web search

~~~text
{"type":"search","query":"semiclassical propagation stationary phase quantization pseudodifferential operators Egorov Zworski theorem Fourier integral operators semiclassical Schrodinger small times graph manifolds lecture notes","queries":null}
~~~

### 19 · 2026-12-31T07:06:03.188Z · Manuscript input

[14887_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The result and the two quantifiers
Yes. In fact, writing $r_j(z)=\phi_j(z,z)$, there is a set of indices of conductor density one on which
~~~

~~~text
## 2. Local spectral estimates and the denominator
I give details because a usual full-dimensional Weyl estimate in a ball is too large for these conductors. Only a **lower** count $n_S\gg S^3$ is needed. The corresponding local upper estimates do not require a global remainder for the counting function.
~~~

~~~text
## 3. Two local consequences of the majorants
First, for every fixed bounded compactly supported $g$ on $Y$,
~~~

~~~text
## 4. Restriction averaged over independent propagation times
We prove that there is a single $B<\infty$ such that for **each** compact set $K$ in the regular part of $Y$ mapping to regular points,
~~~

~~~text
## 5. Absolute mass near infinity
There is a further issue because the tests need not vanish near infinity. For some fixed $Y_0$ and $L>Y_0$ I claim
~~~

~~~text
## 6. One set for all tests
Take increasing regular compact sets $K_i$ exhausting $Y$ up to the exceptional null set, cutting off the cusp and small neighborhoods of the exceptional points. In the compact part there are only finitely many stabilizer elements to consider on finitely many lifts, by proper discontinuity, and high in the cusp there are no nontrivial stabilizers by the preceding triangular description. On a fixed compact patch the mean of $|r_j|^2$ is uniformly bounded by (1)–(2) and §2.3, also at orbifold points. Hence the sets can be chosen so that
~~~

### 20 · 2026-12-31T07:09:54.884Z · Remote command

~~~text
python3 pack.py 14887
~~~

Output

~~~text
14887 problems/mathematical-physics/PC-014887-joint-flow-restriction full solution 2026-12-31T07:09:53Z
~~~
