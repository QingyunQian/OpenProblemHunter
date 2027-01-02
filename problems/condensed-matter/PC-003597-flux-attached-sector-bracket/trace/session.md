# Research record for PC-3597

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:43:21 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:53:29 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/179.json) · PC-003597.

The existence question for an intra-level scale. I work at fixed particle number in a partially filled lowest Landau level, for either attachment parity, retaining the singular statistical connection.

## 2027-01-02 00:44:25 UTC · Literature search and source inspection

````text
Chern Simons theories flux attachment controlled approximation Landau level projection mass Murthy Shankar Jackiw Read Jain Simon composite particle mass 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-3597" solution
https://arxiv.org/abs/1601.01697
https://arxiv.org:443/pdf/2002.08711
G. Murthy and R. Shankar: Hamiltonian theories of the fractional quantum Hall effect (https://www.researchgate.net/profile/Ganpathy-Murthy/publication/243478929_Hamiltonian_theories_of_the_fractional_
Towards a field theory of the fractional quantum Hall states (https://arxiv.org/abs/cond-mat/9702098)
G. Murthy and R. Shankar: Hamiltonian theories of the fractional quantum Hall effect 1113 (https://www.researchgate.net/profile/Ganpathy-Murthy/publication/243478929_Hamiltonian_theories_of_the_fracti
10130  *S H Simon* (https://arxiv.org/pdf/cond-mat/9608147#page=5)
G. Murthy and R. Shankar: Hamiltonian theories of the fractional quantum Hall effect (https://www.researchgate.net/profile/Ganpathy-Murthy/publication/243478929_Hamiltonian_theories_of_the_fractional_
physics™This is the accepted manuscript (https://link.aps.org/accepted/10.1103/PhysRevB.105.075130#page=4)
Thesis (https://inspirehep.net/files/355b8149bf4fbb561f9607ac0d620c95#page=20)
 (https://oup.silverchair-cdn.com/article-minimal/2624103)
````

## 2027-01-02 00:48:49 UTC · Literature search and source inspection

````text
fractional quantum Hall Landau level mixing effective Hamiltonian perturbative pseudopotentials Sodemann
microscopic flux attachment lowest Landau level projection composite bosons Chern Simons energy gap Hamiltonian
https://arxiv.org/abs/2002.08711
Landau Level Mixing and the Fractional Quantum Hall Effect (https://arxiv.org/abs/1302.3896)
Landau level mixing and the fractional quantum Hall effect (https://journals.aps.org/prb/abstract/10.1103/PhysRevB.87.245425)
Landau Level Mixing and the Fractional Quantum Hall Effect (https://arxiv.org/pdf/1302.3896#page=1)
Landau Level Mixing and the Ground State of the <span class="aps-inline-formula"><math xmlns="http://www.w3.org/1998/Math/MathML" display="inline"><mi>ν</mi><mo>=</mo><mn>5</mn><mo stretchy="false">/<
Hamiltonian Theory of the Fractional Quantum Hall Effect: Effect of Landau Level Mixing (https://arxiv.org/abs/cond-mat/0201082)
Phase Diagram of the <span class="aps-inline-formula"><math xmlns="http://www.w3.org/1998/Math/MathML" display="inline"><mi>ν</mi><mo>=</mo><mn>5</mn><mo stretchy="false">/</mo><mn>2</mn></math></span
More realistic Hamiltonians for the fractional quantum Hall regime in GaAs and graphene (https://www.researchgate.net/publication/235794637_More_realistic_Hamiltonians_for_the_fractional_quantum_Hall_
Hamiltonian theory of the fractional quantum Hall effect: Effect of Landau level mixing (https://www.researchgate.net/publication/1832194_Hamiltonian_theory_of_the_fractional_quantum_Hall_effect_Effec
````

## 2027-01-02 00:49:03 UTC · Remote CPU check · cluster.py

````text
"""Relative degree nine, symmetric-gauge dimensionless Jacobi variables.
Energies in g/ell. Columns specify a common physical domain for either flux parity."""
from math import factorial, gamma, sqrt, pi
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from numpy.polynomial.polynomial import polymul, polypow
D=[0,3,0,-1]
A=polymul(D,polypow([1,0,1],3))
B=polymul(D,polypow([-1,0,3],2))
C=np.zeros((10,2))
C[:,0]=A
C[:len(B),1]=B
assert np.max(abs(C[::2]))==0
m=np.arange(1,10,2)
C=C[m]*np.sqrt([[factorial(i)*factorial(9-i)] for i in m])
v=np.array([gamma(i+.5)/(2*factorial(i)) for i in m])
for i,x in zip(m,v):
    val=quad(lambda t:np.exp(-t)*t**(i-.5),0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]/(2*factorial(i))
    assert abs(x-val)<1e-10
assert abs(v[0]-v[1]-3*sqrt(pi)/32)<1e-14
G=C.T@C
h=3*(C.T*v)@C
s=9*(C.T*(.25/m))@C
e,U=eigh(h,G)
assert np.linalg.norm(h@U-G@U@np.diag(e))<1e-8
print("eigenvalues",e,"spacing",e[1]-e[0])
print("relative pair probabilities, columns in order of energy")
print((C@U)**2)
print("state-independent W=1.5, sharpened sector norm bound",sqrt(eigh(s,G)[0][-1]))
for delta in [30,100,300]:
    lo=eigh(h-(s-h@np.linalg.solve(G,h))/(delta-e[1]),G)[0]
    print("cyclotron gap",delta,"lower",lo,"upper",e,"spacing interval",lo[1]-e[0],e[1]-lo[0])
````

## 2027-01-02 00:49:13 UTC · Output · python3 cluster.py

````text
eigenvalues [0.71652665 0.87213978] spacing 0.15561313080121786
relative pair probabilities, columns in order of energy
[[0.00651168 0.35676957]
 [0.42755706 0.15056794]
 [0.40263321 0.18330429]
 [0.13601569 0.00460931]
 [0.02728236 0.30474889]]
state-independent W=1.5, sharpened sector norm bound 1.037836185319488
cyclotron gap 30 lower [0.71468004 0.86132431] upper [0.71652665 0.87213978] spacing interval 0.1447976682398885 0.15745973521053247
cyclotron gap 100 lower [0.71598515 0.86896063] upper [0.71652665 0.87213978] spacing interval 0.1524339841832354 0.15615462251864998
cyclotron gap 300 lower [0.7163473  0.87108614] upper [0.71652665 0.87213978] spacing interval 0.15455949710321437 0.15579247793147244
````

## 2027-01-02 00:49:32 UTC · Inspect source

````text
https://arxiv.org/pdf/1601.01697 (mass remains, band mass, energy scales)
````

## 2027-01-02 00:50:26 UTC · Manuscript and verification notes

## Keep the statistical field inside the constraint

Choose the plane, fully polarized electrons and $V=\sum_{i<j}g/r_{ij}$ with $g>0$. Use the orientation with holomorphic electron zero modes, $z=(x+iy)/(\sqrt{2}\ell)$. In the first-quantized Gauss-law sector set

$$
S=k\sum_{i<j}\arg(z_i-z_j),\quad
D_i=\partial_{\bar z_i}+z_i/2-i\partial_{\bar z_i} S,\qquad
H=\Delta\sum_i D_i^\dagger D_i+V,\qquad \Delta=\hbar\omega_c .
$$

The sign of integer $k$ can be reversed. The connection has circulation $2\pi k$ per enclosed particle. We subtracted $N\Delta/2$. The physical kinetic form domain is the phase $e^{iS}$ times the ordinary antisymmetric magnetic form domain. This specifies the contact condition at the vortices, including for bosonic statistics when $k$ is odd. Dropping that condition could introduce extra states. The covariant oscillator commutators away from collisions and unitary equivalence on this domain give a gap of at least $\Delta$ on $Q=1-P$, where $P$ is the simultaneous kernel of the $D_i$. No mean statistical field is introduced.

To compute in this representation solve the first-order equations. A basis consists of $e^{iS} f(z)\exp(-\sum_i |z_i|^2/2)$ with $f$ antisymmetric holomorphic. Angular degree $M$ of $f$ means canonical angular momentum $M+k\binom N2$ in units of $\hbar$. Fix this sector and separate the center oscillator in its rotationally invariant ground orbital. Both constraints are preserved by the relative interaction. The zero-mode block is finite. The statistical phases cancel between bra and ket in every density matrix element. This is why ordinary projected matrix elements reappear even for the *boson* representation. Using unrestricted boson orbitals would give an incorrect block.

## Control before taking the limit

For each pair expand in the relative variable $u=(z_i-z_j)/\sqrt2$. Its allowed powers $m$ are odd and positive after extracting the common phase. Angular integration diagonalizes pair matrix elements and $t=|u|^2=r^2/(4\ell^2)$ has weight $t^m e^{-t}/m!$. Consequently

$$
V_m=\frac{g\,\Gamma(m+1/2)}{2\ell\,m!},\qquad
\langle(g/r)^2\rangle_m=\frac{g^2}{4\ell^2m}.
$$

In particular $\|VP\|\le W=\binom N2g/(2\ell)$, despite the singular interaction. Write $h=PVP$, $B=QVP$, and let $s$ bound $PV^2P$ from above as forms on $P$. One choice is $\binom N2 \sum_{i<j}P(g/r_{ij})^2P$ by scalar Cauchy. Then $B^\dagger B\le s-h^2$. Set $u_*=\max\operatorname{spec} h<\Delta$. Completing the square against $(\Delta-u_*)\|Q\psi\|^2$ and using $QVQ\ge0$ gives

$$
H\ \ge\ \left(h-\frac{s-h^2}{\Delta-u_*}\right)\oplus u_* Q .
$$

For each ordered level in the block, min-max bounds its energy below by the corresponding eigenvalue of the left block on the right and above by the corresponding eigenvalue of $h$ (zero-mode trial space). The next min-max value is at least $\Delta$ by restricting to $Q$. In particular one can use $s=W^2 P$ and the uniform error $W^2/(\Delta-W)$ for $\Delta>W$. Thus $W/\Delta$ is a sufficient small parameter at fixed $N$. For any spacing the two energy errors enter with opposite signs. This argument needs neither a Taylor expansion in an unbounded $V$ nor an assumption of analytic eigenvectors.

## A nontrivial intra-sector excitation

Use $N=3$, $M=9$, $v=(z_1+z_2-2z_3)/\sqrt6$. Every alternating relative polynomial is the Vandermonde $F\propto u(3v^2-u^2)$ times a symmetric polynomial in the centered coordinates. The latter ring is generated by degrees two and three (elementary symmetric functions with degree one zero). Thus the two basis polynomials after extracting the statistical phase and Gaussian are

$$
F(u^2+v^2)^3,\qquad Fv^2(3u^2-v^2)^2 .
$$

This is the degree of the cubed Vandermonde. Use a coefficient matrix $C$ in monomials $u^mv^{9-m}$ multiplying each row by $\sqrt{m!(9-m)!}$. In $g/\ell$ units the Gram matrix, energy matrix and second-moment majorant are

$$
G=C^\dagger C,\quad H_0=3C^\dagger{\rm diag}(\ell V_m/g)C,\quad
S_0=9 C^\dagger{\rm diag}(1/(4m)) C .
$$

All three pairs give identical matrices by exchange symmetry. Solve the generalized problems against $G$ using $H_0$ above and $H_0-(S_0-H_0G^{-1}H_0)/(\Delta\ell/g-u_*\ell/g)$ below. The limiting energies in these units are 0.71652665 and 0.87213978. The energy separation survives the infinite cyclotron gap, while an excitation of the center cyclotron oscillator still costs exactly $\Delta$. This distinction matters for optical probes. The same bound holds for other nonnegative interactions with bounded $VP$. A general nonzero splitting requires a nonscalar projected interaction and cannot follow for a constant pair potential. The estimate grows with $N$ and does not exchange the zero-mass and infinite-area many-body limits.

Run python3 cluster.py with NumPy and SciPy. It integrates the five Coulomb matrix elements independently, checks the two-particle m=1 to 3 difference against 3√π/32, tests generalized eigenvector residuals and prints the bounds at three cyclotron gaps. The matrix formulas define the exact bracket. The printed decimals use floating point.

## 2027-01-02 00:53:45 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-3597](https://openrsi.foundation/openrsi-physics/commons/p/PC-003597/)

- [Microscopic mass issue in the hierarchy and CFT review](https://arxiv.org/abs/1601.01697)
- [Hamiltonian reformulation and scale separation, Murthy and Shankar](https://arxiv.org/abs/cond-mat/9702098)
- [Sodemann and MacDonald on Landau-level mixing and effective interactions](https://arxiv.org/abs/1302.3896)
