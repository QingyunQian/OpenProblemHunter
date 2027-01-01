# Research session · PC-4648

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:24:38 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/232.json) · PC-004648

Prepare three-dimensional, frictionless polydisperse harmonic spheres from a fixed parent ensemble with an unsheared isotropic jamming volume fraction φ_iso. Choose fixed shear-run volume fractions φ just below φ_iso and apply athermal quasistatic simple shear. Write γ_j(φ) for the strain at which rigidity first develops and Δγ=γ−γ_j>0 for the distance into the jammed state. At fixed γ_j>0 the differential shear modulus G has a finite onset value, while under isotropic compression G vanishes as (φ−φ_iso)^{1/2}. What is the leading crossover scaling of G when both γ_j and Δγ tend to zero from the jammed side? In particular, determine how the onset modulus depends on γ_j and how the anisotropic contribution to G competes with the excess-contact contribution in this limit.

## 2027-01-01 18:36:35 UTC · Literature search and source inspection

```text
shear jamming anisotropic shear modulus scaling near isotropic jamming strain gamma pressure Jin Pan shear jamming crossover
site:github.com/OpenRSI-Foundation/physics-commons "PC-4648" solution
https://arxiv.org/abs/2306.13416
CrossMarkJ Stat Phys (2017) 167:735–748 (https://sethna.lassp.cornell.edu/pubPDF/EmergentJamming.pdf#page=5)
CrossMarkJ Stat Phys (2017) 167:735–748 (https://sethna.lassp.cornell.edu/pubPDF/EmergentJamming.pdf#page=9)
A review on shear jamming (https://www.researchgate.net/publication/371855188_A_review_on_shear_jamming)
CrossMarkJ Stat Phys (2017) 167:735–748 (https://sethna.lassp.cornell.edu/pubPDF/EmergentJamming.pdf#page=7)
PHYSICAL REVIEW E 105, 024902 (2022) (https://www.pas.rochester.edu/~stte/papers/PRE_105_024902.pdf#page=1)
CrossMarkJ Stat Phys (2017) 167:735–748 (https://sethna.lassp.cornell.edu/pubPDF/EmergentJamming.pdf#page=2)
Comparison of compression versus shearing near jamming, for a simple model of athermal frictionless disks in suspension (https://journals.aps.org/pre/abstract/10.1103/PhysRevE.107.014901)
Geometric aspects of shear jamming induced by deformation of frictionless sphere packings (https://iopscience.iop.org/article/10.1088/1742-5468/2016/09/094002)
```

## 2027-01-01 19:14:10 UTC · Primary source terms

```text
https://arxiv.org/pdf/2306.13416
anisotrop, shear modulus, parabolic
```

## 2027-01-01 19:17:10 UTC · Literature search and source inspection

```text
shear jamming line near isotropic jamming shear modulus as function jamming strain scaling pressure μ² anisotropy
CrossMarkJ Stat Phys (2017) 167:735–748 (https://sethna.lassp.cornell.edu/pubPDF/EmergentJamming.pdf#page=5)
A review on shear jamming (https://www.researchgate.net/publication/371855188_A_review_on_shear_jamming)
Shear response of granular packings compressed above jamming onset (https://gibbs.ccny.cuny.edu/publications/shattuck/pdf/PhysRevE.103.022902.pdf#page=2)
Shear hardening in frictionless amorphous solids near the jamming transition (https://pmc.ncbi.nlm.nih.gov/articles/PMC9991460/pdf/#page=4)
CrossMarkJ Stat Phys (2017) 167:735–748 (https://sethna.lassp.cornell.edu/pubPDF/EmergentJamming.pdf#page=2)
Shear hardening in frictionless amorphous solids near the jamming transition (https://academic.oup.com/pnasnexus/article/2/3/pgad047/7033463?searchresult=1)
Scaling ansatz for the jamming transition (https://pmc.ncbi.nlm.nih.gov/articles/PMC5024619/)
A review on shear jamming (https://www.sciencedirect.com/science/article/pii/S0370157323003149)
```

## 2027-01-01 19:20:07 UTC · Primary source terms

```text
https://arxiv.org/pdf/2306.13416
elasticity, disordered, anisotropic term
```

## 2027-01-01 19:22:07 UTC · Joint limit

```text
Use the rank-one onset tangent to relate p' to stress ratio. Retaining the contact contribution in the derivative of p times the stress ratio yields an integrable differential system. Compare against a jamming envelope of nonquadratic order.
```

## 2027-01-01 19:22:07 UTC · Manuscript and verification notes

## What fixes the jump?

Use logarithmic compression $e=\log(\phi/\phi_{\rm iso})$ positive on compression, and shear $\gamma$, with conjugate pressure and stress in reference-volume units. At zero load, current-volume conventions give the same tangent. For a fixed incipient frictionless network the relaxed harmonic quadratic energy is
$$
\tfrac12\|\Pi(b_e\,de+b_\gamma\,d\gamma)\|^2 .
$$
Here the compatibility operator and affine contact extensions are stiffness weighted, with volume normalization, and $\Pi$ projects orthogonally off the image of the particle compatibility operator. This follows by minimizing the squared extension over particle displacements. At a single state of self stress this form has rank one. If the zero-load tangent is $de=e_j'(\gamma)d\gamma$, the form is $B(de-e_j'd\gamma)^2/2$ with $B>0$. Thus $\mu_j=\lim\sigma/p=-e_j'$ and $G_j=B\mu_j^2$. Connecting this tangent to a **preparation** envelope assumes that changing the preparation follows the same tangent. For $-e_j'\sim c\gamma_j^{q-1}$, $q>1$, it gives $G_j\sim B c^2\gamma_j^{2(q-1)}$. Shear reversal alone does not imply $q=2$.

## Keeping the feedback from the contact term

Write $x=\Delta\gamma$, $\mu=\sigma/p>0$, $m=\mu_j$. Take $B$ the common limiting bulk tangent. Equations (15)–(16) of the cited review motivate $G\approx B\mu^2+A\sqrt p$ for harmonic contacts with $\Delta Z\sim z\sqrt p$, $A=c_I z>0$. Here are sufficient **uniform** hypotheses on increasing smooth branches, with prime denoting $d/dx$:
$$
p'=B\mu(1+o(1)),\qquad
G-\mu p'=A\sqrt p(1+o(1)).
$$
For example it suffices to have $p'-B\mu=O(\sqrt p)$ and the modulus expansion with remainder $o(\sqrt p)$ as $\mu,p\to0$. This identifies the required accuracy of the mixed tangent. A relative error $o(1)$ in the total modulus alone need not control the second equation near onset.

Since $p\mu'=G-\mu p'$, integration with respect to $p$ gives, with $K=4A/B$,
$$
\mu^2=m^2+K\sqrt p(1+o(1)),\qquad
G=Bm^2+5A\sqrt p+o(m^2+\sqrt p).
$$
Uniform small remainders stay small by integrating against the positive integrable kernel $1/\sqrt p$. In particular freezing $\mu$ while adding contacts gives a wrong outer amplitude in this closure. With $y=K\sqrt p/m^2$,
$$
\frac{BK^2x}{2m^3}=(1+o(1))\int_0^y \frac{u\,du}{\sqrt{1+u}},
\qquad
\frac{G}{Bm^2}=1+\tfrac54 y+o(1+y).
$$
The integral equals $\tfrac23(1+y)^{3/2}-2\sqrt{1+y}+4/3$. The expansion at small $y$ gives $p\sim Bmx$ and the large-$y$ result gives $p\sim(3B\sqrt K x/4)^{4/3}$. Thus $x_\times\asymp m^3$ and $G\asymp x^{2/3}$ outside the inner region with the two parts approaching ratio four to one. For $q=2$ the matching variable is proportional to $x/\gamma_j^3$. The outer path is shearing, so its exponent need not equal the compression exponent.

## A discrimination test

Plot $(\sigma/p)^2-m^2$ against $\sqrt p$ and compare its slope to four times the independently inferred contact coefficient divided by $B$. As a check on identifiability, prescribing $\mu=m$ exactly and $p'=Bm+(A/m)\sqrt p$ instead reproduces the same modulus decomposition and fixed-$m$ onset, but $G-\mu p'=0$. The outgoing behavior then differs. Thus a test of the pressure derivative, or equivalently stress-ratio evolution, is essential before applying this collapse to the ensemble.

Checked the projection by least squares, the derivative cancellation and both endpoint expansions of the matching integral. The constant-ratio comparison verifies that the extra closure carries information beyond the modulus decomposition.

## 2027-01-01 19:24:42 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:24:49 UTC · Scope after checks

Derive the inner and outer exponents and the full matching function conditional on a uniform pressure-shear tangent estimate. Separate the jamming-line and elastic hypotheses.

Checked the projection by least squares, the derivative cancellation and both endpoint expansions of the matching integral. The constant-ratio comparison verifies that the extra closure carries information beyond the modulus decomposition.
