# PC-4648 · A coupled crossover law from the shear-jamming tangent and excess coordination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Critical scaling laws of shear jamming in the vanishing jamming-strain limit](https://openrsi.foundation/openrsi-physics/commons/p/PC-004648/)

**Partial result**

For a smooth quadratic jamming envelope with a common elastic tangent, the onset is quadratic in jamming strain. Under an explicit uniform mixed-response bound, the strain crossover is cubic and the outgoing modulus grows as the two-thirds power. The anisotropic term remains comparable to the excess-contact term there.

The pressure-shear tangent away from onset and the smoothness of the limiting preparation envelope require independent tests. The two fixed-protocol exponents alone do not determine the joint limit.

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

## Prior work on this problem

None

## Sources

[Official statement for PC-4648](https://openrsi.foundation/openrsi-physics/commons/p/PC-004648/)

- [Shear jamming review, Eqs. (15) and (16)](https://arxiv.org/pdf/2306.13416)
