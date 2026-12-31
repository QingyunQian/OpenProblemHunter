# PC-91508 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14687) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

The local sector construction is in sectors.py. The scalar determinant and label checks are in verify.py. The attached manuscript develops the RG perturbation and endpoint comparison, including the reducibility limitation.

## Session events

### 01 · 2026-12-31T05:50:57.075Z · Web search

~~~text
{"type":"search","query":null,"queries":["AdS boundary F theorem direct sum boundary superselection sectors irreducible degenerate vacua counterexample Bason 2512.18392","PC-91508 boundary F theorem end unitary AdS 4 reducible boundary vacua topological"]}
~~~

### 02 · 2026-12-31T05:51:47.517Z · github.search_issues

~~~text
{"query":"\"PC-91508\" OR \"PC-091508\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T05:51:48.308Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2512.18392","pattern":"boundary flow"}
~~~

### 04 · 2026-12-31T05:51:48.506Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2512.18392","pattern":"unitary"}
~~~

### 05 · 2026-12-31T05:51:48.926Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2512.18392","pattern":"scalar"}
~~~

### 06 · 2026-12-31T05:51:49.446Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2512.18392","pattern":"vacuum"}
~~~

### 07 · 2026-12-31T05:54:36.898Z · Web search

~~~text
{"type":"search","query":null,"queries":["boundary F theorem direct sum non elementary boundary conditions superselection vacuum degeneracy cluster decomposition boundary free energy counterexample 3d Z sphere F theorem","AdS4 F boundary RG flow conjecture symmetry degeneracy direct sum boundary conditions monotonicity boundary vacuum projector"]}
~~~

### 08 · 2026-12-31T05:54:37.004Z · Web search

~~~text
{"type":"search","query":"direct sum quantum field theories topological operators decomposition projectors cluster local discrete target boundary condition direct sum identity sectors dimension zero field theories universe","queries":null}
~~~

### 09 · 2026-12-31T05:54:38.659Z · Web search

~~~text
{"type":"search","query":"boundary F theorem conformal scalar 4d 3d boundary zeta 3 free energy gapped scalar mass Dirichlet Neumann Gaiotto hemisphere","queries":null}
~~~

### 10 · 2026-12-31T05:55:19.521Z · Web openPage

~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2512.18392"}
~~~

### 11 · 2026-12-31T05:55:20.476Z · Web search

~~~text
{"type":"search","query":null,"queries":["\"boundary F\" \"direct sum\" boundary conditions superselection vacuum degeneracy counterexample","\"conformal boundary\" \"superselection\" sum boundary conditions elementary dimension zero local operators"]}
~~~

### 12 · 2026-12-31T05:55:23.331Z · Web search

~~~text
{"type":"search","query":null,"queries":["QFT decomposition superselection universes projectors dimension zero local operators Sharpe discrete symmetry noninvertible direct sums","Z2 two form finite gauge theory in three dimensions topological partition function S3 higher gauge theory decomposition"]}
~~~

### 13 · 2026-12-31T05:55:58.912Z · Web search

~~~text
{"type":"search","query":"unitary direct sums reducible boundary conditions projector fields 0 boundary RG splitting boundary tension superpositions Chan Paton boundary conditions boundary flow projector","queries":null}
~~~

### 14 · 2026-12-31T05:55:59.386Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1403.8052","pattern":"Neumann"}
~~~

### 15 · 2026-12-31T05:56:01.348Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2108.13423","pattern":"projectors"}
~~~

### 16 · 2026-12-31T05:56:03.966Z · File input

[91508_sectors.py](../trajectory/sectors.py)

~~~python
"""Select a local counterexample with an ordinary Robin flow on both branches."""
from fractions import Fraction as Q
print("Two conformally coupled scalars on AdS4.")
print("UV label + carries Neumann/Dirichlet, label - Dirichlet/Neumann. Exchange symmetry.")
print("Local constraint on boundary cells enforces a constant sign. Sewing gives the sum of the sectors on connected S3.")
print("Give the fluctuating boundary value a positive Robin coupling, and shift the energy density only of label minus.")
print("Ratio on a sphere of radius R: Z_common(g,R) * (1 + exp(-2*pi^2*R^3*lambda)).")
print("Both scalar sectors flow to DD. Check that the shift is physical, and finite endpoint counterterms cannot renormalize the factor of two.")
assert Q(3,2)/(8*3**2)<Q(1,2)
print("Desired inequality: zeta(3)/(8*pi^2) < 1/2 < log(2)")
~~~

### 17 · 2026-12-31T05:56:12.581Z · Remote command

~~~text
python sectors.py 2>&1 | tee sectors.txt
~~~

Output

~~~text
Two conformally coupled scalars on AdS4.
UV label + carries Neumann/Dirichlet, label - Dirichlet/Neumann. Exchange symmetry.
Local constraint on boundary cells enforces a constant sign. Sewing gives the sum of the sectors on connected S3.
Give the fluctuating boundary value a positive Robin coupling, and shift the energy density only of label minus.
Ratio on a sphere of radius R: Z_common(g,R) * (1 + exp(-2*pi^2*R^3*lambda)).
Both scalar sectors flow to DD. Check that the shift is physical, and finite endpoint counterterms cannot renormalize the factor of two.
Desired inequality: zeta(3)/(8*pi^2) < 1/2 < log(2)
~~~

### 18 · 2026-12-31T05:56:49.169Z · File input

[91508_verify.py](../trajectory/verify.py)

~~~python
"""Independent checks of the direct sum and scalar normalizations."""
from itertools import product
from fractions import Fraction as Q
import mpmath as mp
mp.mp.dps=48
# Boundary of a 4-simplex and subdivisions by a path
for n in range(5,13):
    edges=[(i,j) for i in range(5) for j in range(i)]+[(i-1,i) for i in range(5,n)]
    states=[z for z in product((0,1), repeat=n) if all(z[i]==z[j] for i,j in edges)]
    assert states==[(0,)*n,(1,)*n]
print("Connected color constraints and both projector labels OK")
for n in range(1,101):
    # Hemisphere parity multiplicity difference at angular momentum n-1
    ell=n-1
    assert (ell+1)*(ell+2)*(ell+3)//6-ell*(ell+1)*(ell+2)//6 == n*(n+1)//2
    # Sum of log(n) coefficients from the n(n+1) eigenvalues
    assert n*(n+1)//2+(n-1)*n//2==n*n
print("S3 boundary spectrum multiplicity cross-check OK")
# Boundary determinant zeta, differentiated numerically
a=-mp.diff(mp.zeta,-2)/2
b=mp.zeta(3)/(8*mp.pi**2)
assert abs(a-b)<mp.mpf("1e-44")
print("Elementary difference",mp.nstr(a,20))
print("UV minus IR",mp.nstr(a-mp.log(2),20))
assert Q(3,2)/(8*3**2)<Q(1,2)
for x in [mp.mpf("1.e-4"),mp.mpf("1"),mp.mpf("10")]:
    v=2*mp.pi**2*x**3
    print("dimensionless radius",mp.nstr(x,5),"label factor",mp.nstr(1+mp.exp(-v),22))
~~~

### 19 · 2026-12-31T05:56:56.534Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Connected color constraints and both projector labels OK
S3 boundary spectrum multiplicity cross-check OK
Elementary difference 0.01522422852919663539
UV minus IR -0.67792295203074867403
dimensionless radius 0.0001 label factor 1.999999999980260791198
dimensionless radius 1.0 label factor 1.000000002675287991074
dimensionless radius 10.0 label factor 1.0
~~~

### 20 · 2026-12-31T05:56:59.851Z · Web search

~~~text
{"type":"search","query":"minimal model boundary flows c1 Graham Runkel Watts perturbations dimension zero projectors hep-th","queries":null}
~~~

### 21 · 2026-12-31T05:58:13.074Z · github.search_issues

~~~text
{"query":"\"PC-91508\" OR \"PC-091508\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 22 · 2026-12-31T05:58:39.625Z · github.search_issues

~~~text
{"query":"\"PC-91508\" OR \"PC-091508\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 23 · 2026-12-31T05:59:29.265Z · Manuscript input

[91508_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## The boundary theory and its local algebra
Take two independent conformally coupled real scalars in the same fixed bulk, with effective mass squared $-2/L^2$ each. Write $N,D$ for the two unitary conformal quantizations, of dimensions 1 and 2 respectively. In the flat conformal half-space frame these are ordinary Neumann and Dirichlet. Include the conformal improvement when transforming $N$ to other frames. Put
~~~

~~~text
## A single relevant deformation and both scaling limits
In the boundary representative with metric $h$, let $\varphi_i$ be the conformally rescaled boundary trace. Consider the trajectory obtained by adding
~~~

~~~text
## Matched endpoint subtraction
For clarity compute the elementary difference. For a conformal scalar one may use the conformal ball frame for the relative determinant. The common bulk Weyl anomaly cancels, and on a conformally flat round ball the boundary terms involving the traceless second fundamental form or bulk Weyl tensor vanish. The Euler completion has the common bulk coefficient. Equivalently one can compute the ratio by integrating the boundary trace in the bulk Gaussian integral. The Dirichlet fluctuation determinant cancels against the fixed-trace one. Regular harmonics of degree $\ell$ extend as $(r/R)^\ell$, so the conformal Dirichlet-to-Neumann operator has eigenvalues $\ell/R+1/R$ with multiplicity $(\ell+1)^2$. The extra $1/R$ is the conformal Robin curvature term. Its spectral zeta function is $R^s\zeta(s-2)$ and $\zeta(-2)=0$. Thus
~~~

~~~text
## Sign
The UV has $Z_{\rm UV}=2Z_N Z_D$, whereas $Z_{\rm IR}=Z_D^2$ in the matched prescription. In the sign convention of the question,
~~~

### 24 · 2026-12-31T06:00:15.035Z · Remote command

~~~text
python3 pack.py 91508
~~~

Output

~~~text
91508 problems/high-energy/PC-091508-reducible-boundary-flow full solution 2026-12-31T06:00:12Z
~~~
