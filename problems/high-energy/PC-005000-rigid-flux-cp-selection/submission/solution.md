# PC-5000 · An exact weak-coupling selection rule for the bare D3 colour angle in a rigid orientifold

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[CP-conserving stabilization of heavy QCD-coupled string moduli in flux landscapes](https://openrsi.foundation/openrsi-physics/commons/p/PC-005000/)

**Partial result**

For the resolved square-torus $\mathbb Z_4\times\mathbb Z_4$ orientifold with local seven-brane cancellation, even integral three-form fluxes and at least three mobile D3-branes, the no-scale minima with $g_s\le1/12$ all give $\theta_{\rm D3}=0\bmod 2\pi$. With four mobile D3-branes the cut retains two of the 32 flux classes modulo $SL(2,\mathbb Z)$ in the marked ensemble. They have $g_s=1/21$. The ensemble before conditioning includes phases away from both zero and $\pi$. No reality constraint is placed on the flux pair.

The CP-even selection variable is the gauge coupling at tree level. This computes a conditional preference in a flux ensemble. It supplies neither cosmological weighting nor a prediction of the experimentally measured angle after matter thresholds. The count uses the cohomological charge prescription stated in §1. It assumes the listed orientifold and discrete choices and makes no independent classification of torsion or K-theory constraints.

## What is selected

The selection variable is weak **gauge coupling**, which is CP even. The gauge sector is the $SU(3)$ part of three coincident mobile D3-branes at a regular bulk point, together with their orientifold images. With the [D3 normalization](https://arxiv.org/pdf/hep-th/0505164#page=12) following (2.43),
$$
 \tau=C_0+i/g_s,\qquad
 \frac{4\pi}{g_{\rm YM}^2}=\Im\tau,\qquad
 \theta_{\rm D3}=2\pi\Re\tau\pmod{2\pi}.
$$
At tree level this depends on just one bulk modulus. I give an explicit ensemble where a lower bound on the inverse coupling forces its CP-odd component to vanish modulo its period. The calculation concerns the bare gauge term before low-energy CP breaking.

## 1. Geometry and charge budget

Take the smooth crepant resolution $X$ of the product of three square elliptic curves divided by the order-16 diagonal fourth-root rotations of product one, without discrete torsion. Use the lifted simultaneous inversion for the O3/O7 involution $\iota$. For this $\mathbb Z_4\times\mathbb Z_4$ model [Table 5.1 of Lüst et al.](https://arxiv.org/pdf/hep-th/0609014#page=44) gives
$$
 h^{1,1}=90,\qquad h^{1,1}_-=0,\qquad h^{2,1}=0 .
$$
For example the divisor count is three inherited classes, $6\cdot4$ fixed-curve classes of quarter-turn pairs, $3\cdot9$ of half-turn pairs and $3\cdot12$ from the isolated age-one sectors with exponents $(1,1,2)$ and permutations. The fixed labels are inversion invariant. Work with toric local resolutions. Multiplication by $i$ on the first elliptic curve descends and lifts: it acts by local diagonal rotations and permutations of the fixed labels, for which the same local subdivision can be used. Complex conjugation also lifts by using the same real toric charts at conjugate labels. In these charts conjugation followed by diagonal rotations preserves the monomial coordinate changes. These maps commute with inversion. One can choose the Kähler metric data invariant under this finite symmetry group by averaging the metric, using the sign-reversed pullback of the Kähler form for antiholomorphic elements.

There are two independent integral three-form periods, ignoring torsion. They are real-linearly independent because the volume pairing of the holomorphic three-form with its conjugate is nonzero. Their lattice in $\mathbb C$ is stable under multiplication by $i$, by the first-factor rotation. Hence it is square: dividing by a shortest nonzero period gives a lattice containing $1,i$, and subtracting nearest Gaussian integers leaves norm at most $1/\sqrt 2$, necessarily zero. The square basis is unimodular for the free three-form pairing by Poincaré duality. All three-forms in cohomology are odd since $\iota$ negates the holomorphic three-form.

The topological Lefschetz formula now gives
$$
 \chi({\rm Fix}\,\iota)=1+90+2+90+1=184 .
$$
In fact the trace on $H^3$ is $-2$. The fixed components are disjoint smooth divisors and points, since the action on the holomorphic volume form has sign minus.

Use ordinary negative O-planes and local D7 cancellation by four branes and their images on each O7. The standard half-integral bulk $B$ choice is half the sum of the fixed divisor classes. It restricts to half the individual class on each disjoint divisor, cancelling the Freed–Witten shift by adjunction and allowing zero gauge-invariant worldvolume flux, as in [arXiv:2204.13115, (5.7)](https://arxiv.org/pdf/2204.13115). Odd bulk three-form flux restricts trivially in real cohomology on the fixed components. Even multiples of odd integral classes also remove any possible order-two restriction. Use no additional torsion flux. The even bulk sublattice is a conservative choice for quotient quantization: the antisymmetrization of an odd integral cocycle class is twice the class, giving the sign-equivariant lift that vanishes on fixed chains.

In double-cover units the D7/O7 curvature charge of a divisor $D$ is $-\chi(D)(8/24+1/6)=-\chi(D)/2$ by the same reference, (4.4). Each O3 contributes $-1/2$. Thus in units of a mobile brane plus its image the budget is $184/4=46$. In particular the budget includes resolved fixed divisors. An O3-only estimate on a singular covering torus would give a different ensemble.

## 2. Flux ensemble and stabilization

Take all NS and RR fluxes in twice the integral free lattice. Write the flux superpotential, up to a common nonzero normalization, as
$$
 W=2(A\tau+B),\qquad A=a+ib,\quad B=c+id,\qquad a,b,c,d\in\mathbb Z .
$$
Here $A$ includes the minus sign of the NS period in the superpotential. Write $N=ad-bc=\Im(\bar A B)>0$, with the pairing convention of [Denef–Douglas, §5.1](https://arxiv.org/pdf/hep-th/0404116#page=39). The doubled fluxes give $4N$ units on the cover. The quotient tadpole is therefore
$$
 N_{\rm D3}+2N=46,\qquad N_{\rm D3}\ge3,\qquad 1\le N\le21 .
$$
These conditions do not impose CP on the flux configuration.

Use the usual leading large-volume no-scale theory with $K=-\log(2\Im\tau)-2\log\mathcal V+\text{const}$. Then
$$
 D_\tau W=-\frac{2(A\bar\tau+B)}{\tau-\bar\tau},\qquad
 V_{\rm flux}=\frac{\text{positive constant}}{\mathcal V^2\,\Im\tau}
             |A\bar\tau+B|^2 .
$$
Hence at fixed volume the unique zero of this potential is a nondegenerate minimum in both real components of $\tau$. It gives
$$
 \tau=-\overline{B/A},\qquad
 \Re\tau=-\frac{ac+bd}{q},\qquad
 \Im\tau=\frac{N}{q},\qquad q=a^2+b^2 .
$$
The arithmetic minimum and flux quotient here are the standard rigid model of Denef and Douglas. The application below uses the resolved tadpole, an even flux lattice and a finite weak-coupling window.

## 3. Selecting the zero branch

Use representatives at weak coupling in the modular fundamental domain. For any accepted $N$, requiring $\Im\tau\ge12$ forces
$$
               1\le q\le21/12<2 .
$$
Thus $A$ is a Gaussian unit and $B/A$ is a Gaussian integer. Consequently **$\theta_{\rm D3}=0\bmod 2\pi$**. In particular the CP-invariant but phenomenologically different half-period value is excluded. Any cut strictly above $21/2$ works whenever it retains a vacuum. Integer axion shifts can put the solution at $\tau=iN$.

This is also a CP locus for the selected flux sector. After the axion shift $B=iN A$. The flux pair is then fixed, up to the common phase of the superpotential, by conjugation with opposite signs on the two fluxes: on the Gaussian period plane choose the reflection fixing $A$ and negating $iA$. Reflections of this square lattice are complex conjugation times a Gaussian unit, realized by the conjugation and rotation above. If the CP convention reverses which flux gets the minus sign one composes with the half-turn. Equivalently $|A\bar\tau+B|^2=|A|^2[(\Re\tau)^2+(\Im\tau-N)^2]$ after the shift. The ensemble before the cut includes the CP pair of $A=2+i$, $B=1+11i$ with $N=21$, $\Re\tau=-13/5$ and $\Im\tau=21/5$, far from either CP line modulo shifts.

For an explicit finite count, take $N_{\rm D3}=4$, with three branes in the colour stack. At $N=21$ count fluxes modulo the integral determinant-one changes of the ordered flux basis, keeping the period plane marked. This counts index-21 sublattices of $\mathbb Z[i]$. The usual triangular bases $(u,0),(v,w)$ with $uw=21$ and $0\le v<u$ give $1+3+7+21=32$ classes. The coupling cut retains the lattices containing a norm-one vector. There is one such lattice containing $1$, and another containing $i$. Their negatives yield no new lattices. More explicitly they are
$$
     \mathbb Z+21i\mathbb Z,\qquad 21\mathbb Z+i\mathbb Z.
$$
Each gives $\tau=21i$ up to shifts and $\theta_{\rm D3}=0$. The marked fraction is therefore $2/32=1/16$. If one also divides by the geometric quarter-turn, it acts without fixed lattices here. A fixed lattice would be a Gaussian ideal of norm 21, impossible since a sum of two squares divisible by 3 must be divisible by 9. Thus this further quotient halves both counts.

## 4. Control and limitations

The selected coupling $1/21$ is small. The no-scale volume is adjustable, so all resolution lengths may be taken large in string units. At fixed flux the axiodilaton mass scales as $\mathcal V^{-1}$ in Planck units, below the bulk Kaluza–Klein scale $\mathcal V^{-2/3}$ for large volume. It is fixed by flux before QCD effects. The flat Kähler directions and brane positions do not occur in the tree D3 gauge function. This mechanism does not involve a light QCD axion or presume a real superpotential constant. A CP-preserving small deformation of the potential at fixed CP-symmetric spectator data keeps the nearby isolated $\tau$ minimum on the symmetry line by local uniqueness.

The preference is conditional on a CP-even coupling selection and the specified ensemble. It is not a measure on cosmological histories. The bulk colour stack does not by itself supply chiral QCD matter. Kähler stabilization, a late CP-breaking sector, CP-odd thresholds and the infrared quark and gluino phases would have to be addressed to obtain a complete strong CP model. No bound on those contributions is inferred from this tree-level result.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005000/)

[Dine and Draper](https://arxiv.org/pdf/1506.05433), §4, for the heavy-modulus problem. [Lüst et al.](https://arxiv.org/pdf/hep-th/0609014#page=44), Table 5.1, for the resolution and orientifold Hodge data. [Crinò et al.](https://arxiv.org/pdf/2204.13115), (4.4) and (5.7), for local tadpoles and half-integral B-field cancellation. [Denef and Douglas](https://arxiv.org/pdf/hep-th/0404116#page=39), §5.1, for the square period ensemble, its F-term equation and flux counting. [Antoniadis, Guillen and Lacombe](https://arxiv.org/pdf/2404.18995), §3.1, for earlier minimum-coupling analyses in toroidal flux ensembles. [D3 probe action](https://arxiv.org/pdf/hep-th/0505164#page=12), (2.43) and following, for normalization of the gauge angle. See also [arXiv:2405.18813](https://arxiv.org/pdf/2405.18813), §3.1, for CP-symmetric flux restrictions.
