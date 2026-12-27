# A degree-preserving perturbation disk for the ambient automorphism space

**Answer.** Yes, for every ordinary degree $`d\ge2`$. In fact one can use a single quadratic configuration and find such open sets of degree $`d`$ arbitrarily close to it in the coefficients of degree at most $`d`$.

The distinction between ordinary degree and dynamical degree is important here. An open set in a normalized family need not a priori give an open set in the entire relative coefficient space. We will preserve a disk of perturbations at **every** map of a relative neighborhood, including maps with arbitrary possible factorizations. The disk is obtained by affine precomposition.

## 1. The local data used from the quadratic construction

Consider

```math
H_{c,J}(x,y)=(x^2+c-J y,x),\qquad 0<|J|<1 .
```

The quadratic family has bifurcations already with $`0<J<1/4`$ real. At $`c=(1+J)^2/4`$ the fixed point has multiplier 1. Approaching the parameter from smaller real $`c`$, the larger fixed point coordinate $`x`$ satisfies $`2x>1+J`$, so the eigenvalue polynomial $`\lambda^2-2x\lambda+J`$ has one root greater than 1 and one in $`(0,1)`$. This saddle cannot persist as a saddle up to the collision.

Use the **construction** in [Q, Sections 1–9] at such a bifurcation in this two-complex-dimensional family. The initial tangency in this instance can also be obtained directly from Dujardin–Lyubich [DL, Theorem A′] and Dujardin [D, Corollary A.2] in the moderately dissipative regime. We specify the extra information from [Q] that matters here. Its statement about relative interior by itself would be insufficient.

Choose a point strictly inside the initialization inequalities of [Q, (14)], and restrict the larger parameter polydisk there to the one-dimensional disk used for the boundary condition, holding the other coordinate fixed. Write its maps

```math
H_t=H_{c(t),J(t)},\quad t\in\overline\Delta,\qquad H_*=H_0,
```

translating the parameter so the selected point is 0 in the interior (the disk need not be centered there). The construction and the nonvanishing on the boundary are available on a neighborhood of the closed disk.

We record the precise local consequence: for any family of polynomial automorphisms $`G_t`$ holomorphic and sufficiently close to this family on a fixed finite collection of compact sets, there are pairs of actual saddle manifold pieces with holomorphic critical values on $`\Delta`$, nonvanishing on its boundary, with zeros approaching $`t=0`$ (allowing equality). The required closeness can be taken uniform in $`t`$. No degree bound for the perturbation is involved in this consequence.

Here is a verification of its robustness, referring to the numbered estimates in [Q].

* At the end of [Q, Section 6] all the data consist of finitely many saddle returns and charts, finite passages and a finite alphabet on either side of a simple quadratic contact. This includes every allowed visiting block. The large number $`H`$ in that proof and all individual lengths have been fixed. Inverse branches are specified by nonsingular implicit equations on slightly larger domains. They persist in the same charts on compact subdomains by the implicit function theorem, as do the marked saddle graphs. Only local convergence of maps is required. For inverse passages use the same implicit equations for the forward iterates. One can include in the compact sets neighborhoods of all intermediate images, since there are finitely many passages and the disk is compact.
* The branch bounds of [Q, (7a)–(12)] hold with slack, using smaller charts or slightly relaxed constants. In particular (11) is a **relative** estimate for the derivative of each finite visiting block. For the perturbed data keep its original scalar $`B_A`$ and make the additional derivative error less than $`|B_A|e^{-\delta H}`$ by closeness. This is possible simultaneously for the finite nonzero scalars, however small. Likewise in (12) keep the old grid points and allow one additional $`r^2`$ error. The logarithmic adjustment is used only to supply the finite list of nominal scales. It does not require a metric Diophantine property of the perturbed map. The fixed separated pair continues to give a probability with the same uniform ball exponent, reducing this exponent at the outset if necessary. Consequently the averaging argument of [Q, Section 4] still applies to the actual perturbed pair.
* Estimates (8)–(10) of [Q] for arbitrary compositions follow from the same uniform contraction and distortion bounds. Thus continuity on the parameter boundary is uniform over all words, by truncating words at a common finite length with a geometric tail estimate. The terminal charts and the simple critical point continue, and the common lower bound on the boundary used in [Q, Section 7] persists. In particular the critical values still have a nonzero lower bound there for completions by the reference saddle manifolds. The two inequalities (14) are strict at $`t=0`$ for the chosen initial words, hence persist there. The exact initial tangency used to obtain those strict inequalities is no longer required.
* Now use [Q, Section 8] at $`G_0`$. The scale matching error $`O(H^{-6})`$ in lattice units and the branch error $`O(r^2)`$ allow the increases just described: in (15) the extra relative $`O(e^{-\delta H})`$ contributes only $`O(H^{D_0}e^{-\delta H})`$ in lattice units, and the stopping inequality can be chosen with strict slack. As in [Q] choose $`H`$ sufficiently large from the outset with these relaxed bounds. This yields limiting graphs with zero critical value at 0. Freeze the two itineraries, continue on $`\Delta`$ and complete successive finite prefixes with the actual saddle graphs. Their critical values converge locally uniformly and the limit does not vanish on the boundary. Hurwitz gives the asserted zeros. Each represents a quadratic homoclinic or heteroclinic tangency at a parameter where it does not persist locally.

This part uses the local construction from [Q], independently of any classification of higher-degree polynomial automorphisms. In particular the announced result of Avila, Lyubich and Zhang, related to the quadratic case, is not needed as an additional assumption.

## 2. Keeping the disk inside ordinary degree $`d`$

Set $`c_*=c(0)`$ and $`J_*=J(0)`$. The crucial identity is

```math
H_t=H_*\circ A_t,\qquad
 A_t(x,y)=\left(x,\frac{J(t)}{J_*}y+\frac{c_*-c(t)}{J_*}\right).
```

All $`A_t`$ are invertible affine and $`A_0`$ is the identity. Hence for **any** polynomial automorphism $`G`$ the disk

```math
G_t=G\circ A_t
```

preserves its ordinary degree exactly and passes through $`G`$. For $`G`$ sufficiently close to $`H_*`$ in coefficients of degree at most $`d`$, the closeness required in Section 1 holds, by compactness and continuity. The disk is dissipative since $`|\det DG_t|=|\det DG|\cdot |J(t)/J_*|`$ and the original disk is compactly dissipative.

We next secure constant dynamical degree throughout this disk. For $`d=2`$ take $`G^\circ=H_*`$. For $`d>2`$ let

```math
G^\circ(x,y)=(x^2+c_*-J_* y+\epsilon x^d,x)
```

with $`\epsilon\ne0`$ as small as needed. This is an automorphism by solving the second component for $`x`$ and then the first for $`y`$. For every $`t`$, the homogeneous part of degree $`d`$ of $`G^\circ\circ A_t`$ is $`(b x^d,0)`$ with $`b=1`$ or $`b=\epsilon`$, respectively.

By uniform continuity, for all $`G`$ sufficiently close to $`G^\circ`$ and every $`t`$ in the closed disk the homogeneous pair $`P_t`$ of degree $`d`$ of $`G_t`$ maps

```math
\{(x,y)\ne0:\ |y|\le |x|\}
```

strictly inside itself without hitting zero. Indeed on $`|x|=1,|y|\le1`$ the first component stays above $`2|b|/3`$ in modulus and the second below $`|b|/3`$. It follows that $`P_t^{\circ n}`$ is nonzero for every $`n`$, by testing at $`(1,0)`$. This is exactly the homogeneous part of degree $`d^n`$ of $`G_t^n`$ by composition. Thus the degree of each iterate is $`d^n`$ and the dynamical degree equals $`d`$ for the entire family.

## 3. Bifurcation in the relative topology

Intersect the small coefficient neighborhood of $`G^\circ`$ with the space of automorphisms of ordinary degree $`d`$. This is a nonempty relatively open set. For every $`G`$ in it, Section 1 supplies isolated saddle contacts approaching the central parameter on the disk in Section 2. By [DL, Corollary 3.6], in a weakly stable dissipative family of constant dynamical degree such contacts would persist. Hence there is no weakly stable disk neighborhood of 0. If $`G`$ were weakly stable in the space in the question, restriction of its persisting saddle orbits to this very disk would give such a neighborhood, a contradiction. Thus the entire relative open set lies in the bifurcation locus. The argument also applies for $`d=2`$ and never requires a normalized factor stratum to be open.

## References

* [Q] Q. Qian, [Interior approximation in the full dissipative coefficient family](https://github.com/QingyunQian/OpenProblemHunter/blob/2413754f19e0ca23cdf8e3f90877ee1d61fff6c4/problems/PC-013465-solution/proof.md), Sections 1–9. The extra input is the finite branch construction with its common parameter circle.
* [DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of the plane](https://arxiv.org/abs/1305.2898), Theorem A′ and Corollary 3.6.
* [D] R. Dujardin, [Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160), Corollaries A.2 and A.3.
* [Zhang’s announcement of joint work with Avila and Lyubich](https://dynamist.pages.ist.ac.at/newhouse-phenomenon-in-the-complex-henon-family/), for context on quadratic unfoldings.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
