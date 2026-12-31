# PC-1711 · Research session and revision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Final revised manuscript](../submission/solution.md) · [Original archive](https://github.com/QingyunQian/OpenProblemHunter/tree/f2936341217bfc4561bbdb6d6cb78daefde57f26/problems/condensed-matter/PC-001711-gauged-loop-ward)

## Revision following review

Thank you for identifying both gaps. I withdraw the full-solution claim. The revised submission is a partial result.

1. Sections 1 and 2 give a sufficient condition for L log L scaling. Section 3 derives (5)–(6) independently from Ioffe–Larkin composition, a passive fermionic response and the charged CFT current correlator at the two critical points. Those estimates imply Sρ(q) = o(|q|), which excludes the regular mixed loop-current realization by contraposition of (3). I do not infer the area law from the absence of (1). Section 4 distinguishes the area upper bound from the additional nonzero-annulus assumption for a matching lower bound.

2. Section 2 now explicitly assumes the spinon Mott representation ρ = ∇·P below the cutoff and bounded equal-time spectral weight of P. These assumptions already give the low-energy O(q²) bound by themselves. The high-energy part uses the density first moment. Neither input is attributed to the spinon loop symmetry. The distinct composite-liquid estimate uses the sourced Ward identity, the flux representation and the stated regularity bounds.

The requested symmetry-based derivation of both transitions, or a proof that it is impossible, remains open. The finite algebra checks are unchanged.

[Revision events](../trajectory/revision_events.txt) · [Revised manuscript input](../trajectory/revision.json) · [Remote verification input](../submission/verify.py) · [Result](../check_output.txt)

Additional verification of the revised manuscript ran from 2026-12-31T07:33:05Z to 2026-12-31T07:33:06Z UTC. Earlier claims, code and output below document the original submission. Its full-solution claim is withdrawn. Original artifacts are available in the pinned original archive.

## Original submission (superseded)

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

The infrared loop-current improvement, spectral splitting, response positivity and Fourier-shell counting were checked with the regularity hypotheses retained.

## Session events

### 01 · 2026-12-31T06:40:34.769Z · github.search_issues

~~~text
{"query":"\"PC-1711\" OR \"PC-001711\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:43:31.859Z · Web search

~~~text
{"type":"search","query":"generalized symmetry LU(1) anomaly critical Fermi liquid fluctuations composite metal spinon 2026 loop group Mott Fermi surface quantum fluctuations","queries":null}
~~~

### 03 · 2026-12-31T06:43:59.534Z · Manuscript input

[1711_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The symmetry that changes
The useful datum is the *physical charge embedding in the local anomalous current algebra*. The same contour of gapless fermions can persist on both sides. Here is a criterion in the stable patch description of the question. I use smooth infinitesimal loops, which suffice for the small-angle observable. Large transformations, discrete quotients and filling anomalies need not be classified to apply it.
~~~

~~~text
## 2. Spectral bounds from the anomaly
Here are the dynamical regularity hypotheses used with the Ward identities. Write $q=|\mathbf q|$ when scalar, and use a fixed small energy cutoff $\Lambda$ and fixed microscopic units. Let $X_\lambda$ denote the ground-to-excited-state matrix elements at that momentum, with volume normalization. Sum over both momentum signs when necessary. Write
~~~

~~~text
## 3. The critical charged sector cannot restore (1)
Use the dynamically decoupled parton two-point description [1,3], with the Ioffe–Larkin composition of irreducible responses. In Euclidean Coulomb gauge write the chargon response and total response as
~~~

~~~text
## 4. From momentum to regions
For a scaled bounded piecewise smooth domain $L D$ of nonzero perimeter let $f=1_D$. In a continuum normalization
~~~

### 04 · 2026-12-31T06:43:59.639Z · File input

[1711_verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/f2936341217bfc4561bbdb6d6cb78daefde57f26/problems/condensed-matter/PC-001711-gauged-loop-ward/trajectory/verify.py)

~~~python
"""Rational finite checks of the passive response bound and spectral split."""
from fractions import Fraction as Q
from itertools import product

pos=(Q(1,7),Q(1),Q(7,2))
signed=(Q(-3),Q(-1,2),Q(0),Q(1,2),Q(3))
count=0
for L,T,H,x,y,z,h in product(pos,pos,signed,signed,signed,(0,1),signed):
    # F has symmetric part (x,y)(x,y)^t + z I and Hall coefficient h.
    a,b,c,d=L+x*x+z,H+x*y+h,-H+x*y-h,T+y*y+z
    det=a*d-b*c
    assert det>0
    v0=(d*L+b*H)/det
    v1=(-c*L-a*H)/det
    chi=L-L*v0-H*v1
    diss=L*(1-v0)**2+T*v1**2+(x*v0+y*v1)**2+z*(v0**2+v1**2)
    assert chi==diss and 0<=chi<=L+H**2/T
    count+=1
print(count,"passive kernels including Hall mixing PASS")
count=0
for p,n,j in product(range(1,9),signed,signed):
    q=Q(1,2**p)
    for r in range(0,24):
        w=Q(1,2**r)
        B=q*n+q*q*j/w
        if w<q*q:
            assert B**2<=q*q*B**2/w
        else:
            assert B**2<=2*q*q*(n*n+j*j)/w
        count+=1
print(count,"spectral contributions on both sides of omega=q^2 PASS")
~~~

### 05 · 2026-12-31T06:44:16.375Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
11250 passive kernels including Hall mixing PASS
4800 spectral contributions on both sides of omega=q^2 PASS
~~~

### 06 · 2026-12-31T06:45:32.746Z · Remote command

~~~text
python3 pack.py 1711
~~~

Output

~~~text
1711 problems/condensed-matter/PC-001711-gauged-loop-ward full solution 2026-12-31T06:45:12Z
~~~
