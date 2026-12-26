# Inverse-soft interpolation in the two small-minus sectors

Use the conventions of [Bern, Parra-Martinez and Roiban, Eqs. (1)–(10)](https://arxiv.org/pdf/1712.03928) for the anomalous amplitudes **before** adding an anomaly-cancelling finite counterterm. Strip their common coupling and loop factors and write

```math
M_{n,0}^{(n-r,r)}=i\,\delta^{(8)}(Q)F_n,\qquad r=0,1 .
```

Keep the same $`r`$ throughout each recursion. Start with the last two amplitudes in their Eq. (5), stripped as above, putting the single minus last when $`r=1`$. Both seeds are implemented in `check.py`. Four-point amplitudes are the CPT images of Eq. (4) and can be used directly. The nontrivial shift below starts at six points.

The construction adds a plus multiplet by a **sum** of inverse-soft insertions. The hard momenta first undergo an all-line rescaling. At each soft point one needs the leading soft factor, and at just one such point one also needs the first derivative of a specified deformed insertion. This avoids assuming any sub-subleading one-loop soft formula.

## 1. Physical input and the pole argument

A useful way to apply the one-loop duality Ward identity is to take a component *before* considering analytic structure. For any two plus labels $`a,b`$ use their top scalars $`\bar t`$, the bottom scalar $`t`$ on the minus leg if present, and positive gravitons elsewhere. This component is $`i\langle ab\rangle^4 F_n`$. Its nonzero rigid charge in scalar charge units has magnitude $`2-r`$. It uses only the metric and the disk scalar. At any generic divisor one may choose the two labels away from a specified soft leg, or so $`\langle ab\rangle`$ is nonzero.

Here is the locality consequence needed below. The one-loop amplitude of this component is a sum of trees with one local four-derivative insertion. This statement allows nonlocal **amplitudes**. Locality is needed for the insertion, and the argument does not require the conjectured all-multiplicity counterterm matrix elements.

* Use the anomalous one-loop Slavnov–Taylor identity for duality [Bossard, Howe and Stelle, Section 4.1, in particular (4.6)–(4.9)](https://arxiv.org/pdf/1304.7753). The one-loop breaking is a local functional, with an allowed local scheme variation. Restrict to the compact generator fixing the vacuum and use disk coordinates proportional to $`(\tau-i)/(\tau+i)`$, normalized at the origin. It acts by ordinary opposite phases on the scalar and its conjugate and fixes the metric.
* On these backgrounds all other classical fields may be put to zero. They have no single-field source from scalars and gravitons (in particular the graviphotons carry nontrivial internal indices). This restriction also removes their equation-of-motion terms in the linearized Ward identity. For the retained variables the transformation is linear, so the source for the transformation couples linearly, with no 1PI composite correction. Equivalently work on tree solutions, where equation-of-motion terms drop out. Disk-coordinate changes that agree linearly are harmless by field redefinition.
* In this restriction the identity says $`\mathcal D\Gamma_1=\mathcal A_{\rm loc}`$, modulo equation-of-motion terms, with $`\mathcal D`$ the rigid scalar rotation. Thus the charge-$`q`$ part for $`q\ne0`$ is $`\mathcal A_{{\rm loc},q}/(iq)`$ in the convention $`\delta t=i t`$. No claim of locality is made for the charge-zero effective action. In particular a nonlocal invariant piece cannot be converted into this charge by attaching neutral classical interactions.

One can also see why the electric-magnetic nature of the symmetry does not obstruct this application. On purely scalar and metric backgrounds the six vector Hessians are abelian Maxwell operators with axion-dilaton coupling $`\tau`$. In a first-order Gaussian integral use independent two-forms and a dual vector imposing closure. Integrating the two-forms instead replaces the coupling by $`-1/\tau`$ and produces the determinant of a **pointwise** quadratic form (the usual abelian dualization, cf. [Witten, Section 2](https://arxiv.org/pdf/hep-th/9505186)). This argument applies with variable $`\tau`$ since the independent two-forms enter algebraically. Constant axion shifts are surface terms in perturbation theory. Together with constant rescaling these transformations generate the rigid group. The regulator and measure can contribute local terms, including the anomaly. The chiral rotations of the fermionic sector likewise have local Ward breaking. This explains the use of the anomalous identity instead of postulating invariance of an electric gauge potential action under a local phase.

At one loop the connected on-shell functional is obtained by evaluating $`\Gamma_1`$ on the tree solution with the scattering data. This follows by stationarity of the classical action in the Legendre transform. That solution respects the linear rigid rotation. Consequently the above charge projection gives tree attachment to a single local vertex, including any local scheme choice in the prescribed seeds. Use the usual supersymmetric, diffeomorphism-invariant on-shell scheme. The argument can be made for the 1PI action off shell before taking the finite anomalous amplitudes on shell. The gravitational IR factor multiplying a tree vanishes here by charge. The four-derivative count is one-loop power counting in two-derivative pure supergravity, with no mass parameters. Quadratic four-derivative terms proportional to free equations can be removed by local field redefinitions.

This reasoning is important. Rationality plus the real leading soft theorem alone would not settle the recursion. In particular real collinear phase tests need not detect every complex singularity.

The following consequences now hold.

1. Propagator poles come from ordinary tree channels. At generic multiparticle factorization with both subamplitudes having at least four legs, the supersymmetric state sum needs Grassmann degree at least $`8+8-4=12`$. Degree eight therefore has zero residue. Here the charged-side insertion gives the one-loop anomalous subamplitude by the same Ward identity. The other side is classical and charge conserving, so the charge on the insertion side is exactly the total charge. Factorization can equivalently be taken directly for the component, with only scalar and graviton intermediate states, then embedded in the super state sum. In a tree expansion without two-point insertions these poles are simple. Hence only two-particle directions can give poles at generic nonsoft data.
2. A soft bottom scalar on the minus leg is bounded. The only potentially singular tree attachments have an external propagator going on shell. The ordinary scalar kinetic vertex with a graviton has a soft derivative or vanishes by transversality. A local four-derivative scalar insertion into a three-point vertex has zero on-shell value at zero scalar momentum. For scalar hard lines all contractions are then with a single null momentum. For physical gravitons the remaining momentum factors contract either with each other or with transverse polarizations and vanish as well. In using the on-shell numerator here one may project the nearly on-shell hard line onto its mass shell by an $`O(p_{\rm soft})`$ adjustment, since terms regular in the external propagator are bounded. Thus the scalar does not supply an additional pole.
3. For a positive graviton, the ordinary tree leading and subleading soft operators apply to the insertion amplitude. This uses the tree soft theorem with local interactions, for example [Laddha and Sen, Sec. 2](https://arxiv.org/pdf/1706.00759) applied to the coefficient linear in the insertion. The charge projection commutes with diffeomorphisms. Nonminimal local three-point corrections first enter at sub-subleading order. This step applies a tree result to the charged Ward insertion. Applying an unqualified loop soft theorem in four dimensions could instead encounter IR corrections.

## 2. All-line kinematics and inverse-soft factors

Let $`I`$ be the plus set and $`N=|I|=n-r`$. Choose generic distinct nonzero $`a_j`$ with $`\sum_j a_j p_j=0`$. They exist at generic $`n\ge6`$ since there are four independent constraints and the kernel contains the constant direction. Use the rescaling shift of [Cheung et al.](https://arxiv.org/pdf/1509.03309), in holomorphic normalization:

```math
h_j=1-a_j z,\quad \Lambda_j=h_j\lambda_j,\quad
 \tilde\Lambda_j=\tilde\lambda_j,\qquad z_j=1/a_j .
```

In the formulas below $`\langle ij\rangle_z=\langle\Lambda_i\Lambda_j\rangle`$. For $`s\in I`$ pick a hard reference $`u`$. In each term with $`j\ne s,u`$ delete $`s`$, keep the hard holomorphic spinors $`\Lambda`$, and change only

```math
\tilde\lambda'_j=\tilde\lambda_j+
 \frac{\langle us\rangle_z}{\langle uj\rangle_z}\tilde\lambda_s,
 \qquad
 \tilde\lambda'_u=\tilde\lambda_u+
 \frac{\langle js\rangle_z}{\langle ju\rangle_z}\tilde\lambda_s.
 \tag{1}
```

These shifts distribute the deleted momentum exactly by Schouten. Compute the insertion

```math
B_s(z)=-\sum_{j\ne s,u}
 \frac{[sj]}{\langle sj\rangle_z}
 \left(\frac{\langle uj\rangle_z}{\langle us\rangle_z}\right)^2
 F_{n-1}(\Lambda_{\ne s},\tilde\lambda'_{\ne s}) .
 \tag{2}
```

The sign is that of (8) and (10) of the seed paper. Terms with $`j`$ the minus label, when present, use exactly the same factor.

In a neighborhood of $`z_s`$,

```math
F_n(z)-B_s(z)=O(h_s^{-1}). \tag{3}
```

To check, take the component in Section 1 with $`a,b`$ hard. The $`\langle ab\rangle_z^4`$ factor is identical in each term and can be divided out. The leading coefficient of (2) is the Weinberg factor times the lower amplitude. Expanding the shifted square spinors to first order gives the subleading angular momentum operator with both reference spinors equal to $`u`$ (cf. [Cachazo and Strominger, (17)–(18)](https://arxiv.org/pdf/1404.4091), with overall soft sign chosen as above). In detail, if $`s`$ in unscaled angles denotes $`\lambda_s`$, the $`\tilde\lambda_j`$ displacement multiplies the leading coefficient by $`\langle\Lambda_u s\rangle/\langle\Lambda_u\Lambda_j\rangle`$. This gives the single reference ratio in the first derivative operator. The $`\tilde\lambda_u`$ derivative has coefficient proportional to $`\sum_{j\ne s}[sj]\langle\Lambda_u\Lambda_j\rangle=0`$. Equivalently these are the tangent shifts obtained by enforcing momentum conservation in the stripped soft theorem. The hard momenta vary with $`z`$ too, so one expands the **entire** expression (2), including hard-angle dependence. This gives both orders, $`h_s^{-3}`$ and $`h_s^{-2}`$, in holomorphic normalization. Unknown sub-subleading terms are allowed by (3).

## 3. Exact reconstruction

Define $`D(z)=\prod_{s\in I}h_s^3`$. Then

```math
G(z)=D(z)F_n(z)
```

is a polynomial of degree at most $`N`$. Indeed the rescaling keeps all two-particle directions unchanged, so the only possible finite poles are soft points. They are removed by Section 1 and (3). At infinity $`F_n`$ has degree $`-2N`$ under common holomorphic rescaling. Its mass dimension is zero after stripping $`\delta^{(8)}(Q)`$ and the coupling. Its little-group exponents are $`-4`$ on plus legs and zero on minus legs. A common holomorphic rescaling by $`z`$ is a momentum rescaling by $`z`$ times a little-group rescaling by $`\sqrt z`$. The leading scaled momenta are generic conserved data, so $`F_n(z)=O(z^{-2N})`$. This proves the bound.

For $`s\in I`$ set

```math
g_s=(DB_s)(z_s),\qquad
 Q_0(z)=\prod_{s\in I}(z-z_s),\qquad
 L(z)=\sum_{s\in I}g_s\frac{Q_0(z)}{(z-z_s)Q_0'(z_s)}.
```

Choose any $`k\in I`$. The recursion is

```math
\boxed{\quad F_n(0)=L(0)+Q_0(0)\,
 \frac{(DB_k)'(z_k)-L'(z_k)}{Q_0'(z_k)} .\quad} \tag{4}
```

All apparent soft poles in $`DB_s`$ are canceled before evaluation. Derivatives are ordinary derivatives of known lower rational functions along (1). Equation (3) makes $`G-DB_s`$ vanish to second order. Thus $`G-L`$ is a constant times $`Q_0`$ and the single derivative fixes that constant. This proves (4) by induction, including any rational term invisible to leading soft data. Multiply the result by $`i\delta^{(8)}(Q)`$ on the **original** spinors. Neither an unknown amplitude at a shifted multiplicity nor an integration constant enters the construction. Singular auxiliary choices can be avoided at generic data and other values follow by continuation.

The accompanying check uses first-order jets over a prime field. In both sectors at six points it verifies exact momentum conservation also to first order and compares two reference choices, every choice of the derivative point, and three independent rescalings at each of three samples. These are consistency tests of the seed and insertion formulas. The all-multiplicity argument uses the local one-loop Ward breaking and tree soft laws, not finite-field extrapolation.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
