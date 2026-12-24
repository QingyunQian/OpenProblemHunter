# A fixed dispersive potential closes the three-state isolation gap along a thin-torus sequence

The uniform-in-size and uniform-in-perturbation assertion as written, with no aspect ratio constraint. I use a fixed small circumference and a growing length, with constant positive envelope.

For a single periodic one-body potential of norm one and $`W=0`$, there are $`0<\epsilon_N\le C/N`$ for which $`E_4-E_3\le C'/\sqrt N`$. The unperturbed neutral gap is uniform. The example uses a published thin-torus preprint as a mathematical input. It does not decide stability on tori whose two lengths both tend to infinity.

## Geometry and perturbation

Set $`\ell_B=1`$, $`f=1`$, $`L=3N`$. Use untwisted rectangular magnetic tori of periods $`L\alpha,2\pi/\alpha`$ for one sufficiently large **fixed** $`\alpha`$. Their flux is $`L`$ quanta. The constant envelope allows these periods. In the Landau-gauge basis of [Lemm et al., equations (1.1)–(1.5)](https://arxiv.org/pdf/2612.19449), the guiding centres are $`\alpha j`$ with $`j`$ taken modulo $`L`$. The repulsive relative-derivative contact form is their fermionic first pseudopotential up to a positive factor independent of $`L`$. Indeed periodize the orbitals by summing over the indices $`j+L\mathbb Z`$. For two lifted indices $`s\pm k`$ the relative derivative at coincidence has coefficient proportional to $`k\exp(-\alpha^2 k^2)`$ times a common Gaussian centred at $`\alpha s`$ and a short-direction wave of index $`2s`$. Integration in the short direction separates different $`2s`$. Summing the translated centres $`s+L\mathbb Z`$ unfolds the squared Gaussian integral to the line, independent of $`L`$. This gives precisely the squared pair annihilators with indices reduced modulo $`L`$ in (1.5), including both integral and half-integral centres. The paper's Theorem 1.1(i) supplies the required three modes and positive neutral gap for all large sizes. The three zero modes are the periodic Laughlin states.

Use multiplication by $`-\cos(2\pi x/(3\alpha))`$ in the long coordinate. It is periodic, bounded by one in modulus and gives the nonconstant guiding-centre dispersion. Its projected many-body sum is

```math
T=-b\sum_j \cos(2\pi j/3)n_j,\qquad b=e^{-(2\pi/(3\alpha))^2/4}.
```

Indeed short-direction integration enforces equality of lifted indices and the Fourier integral of the squared Gaussian gives $`b`$. Both $`H_0`$ and $`T`$ preserve the dipole unitary $`D=\exp(2\pi i\sum_j j n_j/L)`$.

## A uniform density bias in one zero mode

We give the response argument since mere existence of a quasi-local unitary would not by itself quantify the expectation. Use the **auxiliary** path in section 2.4 of Lemm et al.,

```math
K(s)=K_{\infty,L}+sV,\qquad V=K_{\alpha,L}-K_{\infty,L},\quad 0\le s\le1.
```

We use the gap along this path from their proof of Theorem 1.1, Corollary 2.5 and equations (2.51)–(2.53). The lowest triple is separated by an absolute positive constant. Each of its three dipole labels is distinct at zero and conserved along the path, so each vector is simple within its sector. At one the subspace is the physical zero space by the positive comparison of section 1.4. The path Hamiltonian has uniformly bounded interaction strength per orbital, and $`V`$ has strength $`O(e^{-2\alpha^2})`$. These bounds also follow by expanding their sums of pair squares (the auxiliary reweighting is essential). All terms are even fermion operators of support size at most four.

For clarity, define the strength of a decomposition as the supremum over sites of the sum of operator norms of terms meeting the site. For even terms of bounded support size, $`\|[A,[K,A]]\|\le C L\,\mathrm{strength}(K)\mathrm{strength}(A)^2`$, by summing only overlapping supports twice. No diameter estimate is needed. In any dipole sector with lowest vector $`v`$ and gap at least $`g`$ to the other states of that sector, for sector-preserving self-adjoint $`A`$,

```math
\sum_{j>0}(E_j-E_0)|A_{j0}|^2=\tfrac12\langle v,[A,[K,A]]v\rangle.
```

The derivative of $`\langle T\rangle`$ along the auxiliary path is bounded by twice the geometric mean of these sums for $`T,V`$ divided by $`g^2`$, by differentiating the simple sector eigenvector. It is therefore $`O(Le^{-2\alpha^2})`$ uniformly. Start in the Tao–Thouless pattern occupying $`j=0\bmod3`$. Fix $`\alpha`$ sufficiently large so that a physical zero vector has $`\langle T\rangle\le-3bN/4`$. All subsequent constants may depend on this fixed choice. By one-site translation invariance of the unperturbed projector $`P`$, $`\operatorname{Tr}(PT)=0`$.

## A size-independent upper bound on the width

For $`0<t\le1`$ set $`H(t)=H_0+tT`$ in the $`N`$-particle sector. By the preceding trial vector $`E_1(t)\le-3bNt/4`$. A normalized lowest vector $`v`$ of definite dipole has $`\langle T\rangle_v\le-3bN/4`$ by positivity of $`H_0`$. Hence the expected occupation on the favored sublattice is at least $`5N/6`$.

For each shift $`k=1,2`$ choose a favored site $`i`$ such that $`A=c^\dagger_{i+k}c_i`$ has $`\|Av\|^2\ge2/3`$. Indeed summing $`\langle n_i(1-n_{i+k})\rangle`$ over favored sites gives at least $`5N/6-N/6`$. The two resulting vectors have different dipole labels from each other and from $`v`$. Each has Rayleigh quotient at most $`E_1+C_0`$, since $`\|[H(t),A]\|`$ is uniformly bounded by the per-orbital interaction estimate for the physical pair squares at fixed $`\alpha`$. The coefficients of the annihilators are absolutely summable uniformly after periodization, and for each relative index a given orbital occurs at only a bounded number of centres. The three trial vectors are mutually orthogonal also for the Hamiltonian form. Thus

```math
E_3(t)\le E_1(t)+C_0.
```


## Collapse of the outside gap

Fix $`c>4(C_0+1)/(3b)`$ and take $`N>c`$. Let $`g_N`$ be the minimum of $`E_4-E_3`$ on $`[0,c/N]`$. If it vanishes we are done. Otherwise the sum $`S(t)`$ of the three lowest energies is smooth even at internal crossings. The spectral projection derivative gives

```math
-S''(t)=2\sum_{i\le3<j}\frac{|T_{ji}|^2}{E_j-E_i}
\le g_N^{-2}\operatorname{Tr}\left(P(t)[T,[H(t),T]]\right)\le C_1 N/g_N^2.
```

Indeed the internal terms in the double-commutator trace cancel. Since $`S(0)=S'(0)=0`$ this gives $`S(c/N)\ge-C_1c^2/(2Ng_N^2)`$. But the width bound implies $`S(c/N)\le3(-3bc/4+C_0)<-3`$. Thus $`g_N=O(N^{-1/2})`$. The unperturbed gap excludes zero as the minimizing parameter for large $`N`$.

There is also a simpler obstruction to uniform collapse of the internal width. At $`t=\eta/N`$ with $`0<\eta\ll\gamma`$, the norm of $`tT`$ is at most $`\eta`$. Completing the square on the complementary subspace bounds the first three levels from below by the corresponding compressed eigenvalues of $`tPTP`$ minus $`2\eta^2/\gamma`$ for $`\eta<\gamma/4`$ (retain at least $`\gamma/4`$ on the complement). The largest compressed eigenvalue is nonnegative by the trace, whereas the first full level is at most $`-3b\eta/4`$. The width stays positive for a sufficiently small fixed $`\eta`$. This last test may equally be implemented at fixed coupling with potentials scaled down by $`1/N`$.

## Context and sources

The crucial input is [Lemm, Nachtergaele, Schraven, Warzel and Young](https://arxiv.org/abs/2612.19449), Theorem 1.1 and the gapped auxiliary interpolation in section 2.4. I use their thin regime, then break the one-orbital translation by a projected cosine and prove collapse of the exterior gap by a trace-curvature bound. Liu and Zhu concern the parent band problem. I do not use a planar gap as a torus estimate.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8548) · [arXiv 2612.19449](https://arxiv.org/abs/2612.19449) · [arXiv 2611.17871](https://arxiv.org/abs/2611.17871)

## Quantitative details for the fixed thin torus

All references in this section to numbered equations are to [Lemm et al.](https://arxiv.org/pdf/2612.19449). We use their path gap estimate as an external input. The choice below depends only on their uniform constants and has no size dependence.

### Contact normalization

Put $P_y=2\pi/\alpha$. Up to a common gauge, a unit orbital is the sum over $j'=j+L\mathbb Z$ of
$$(\sqrt\pi P_y)^{-1/2}e^{i\alpha j'y}e^{-(x-\alpha j')^2/2}.$$
The y integral kills different lifts, and the x translates unfold the norm. At coincidence the product of the two Gaussians for labels $s\pm k$ gives
$$e^{-(x-\alpha s)^2}e^{-\alpha^2 k^2}.$$
Applying $\partial_{x_1}-\partial_{x_2}$ gives the factor $2\alpha k$ for ordering $s+k,s-k$. The corresponding y derivative gives $2i\alpha k$. Covariant corrections cancel at equal position. Antisymmetry doubles the positive-k contribution because exchanging the two labels negates both the coefficient and the annihilator product. For the convention using the squared x-difference derivative of the pair field with no extra prefactor, the common multiplier after squaring and integrating is
$$(4\alpha)^2(\sqrt\pi P_y)^{-2} P_y\sqrt{\pi/2}.$$
A pair-counting factor or both Cartesian components only rescale it by a fixed positive number. Only equal $2s$ harmonics survive the y integral. Grouping equal centers modulo L unfolds the x integral and gives the sum of pair squares with coefficients $k e^{-\alpha^2 k^2}$ and both parities of center. Pulling out $e^{-\alpha^2}$ for integer centers and $e^{-\alpha^2/4}/2$ for half-integer centers gives exactly the coefficient sequences (1.3), and their squared ratio is $w_\alpha=e^{3\alpha^2/2}/4$. The remaining common scalar relative to (1.5) is the preceding multiplier divided by $16\alpha^2$. This proves the projection assertion in a specified normalization.

### Interaction constants

Let $q=e^{-2\alpha^2}$ and take $\alpha\ge2$. In either parity the leading coefficient of (1.3) is one. At the j-th successor, $j\ge1$, the coefficient is at most $(2j+1)q^j$ since the squared relative coordinate has increased by at least $2j$. Thus the tail sum is at most $4q$ by the geometric series. After expanding a square, the absolute sum outside its leading square is at most $8q+16q^2\le9q$. For a fixed pair of relative indices and fixed parity, at most four center translates can touch a given site. Identifications modulo L only reduce this upper bound. Equation (1.10) has weights two and four and the chemical potential cancels in the difference. Consequently the strength of $V$ is at most $216q$. The limiting pair terms have strength at most twelve, the on-site chemical term adds three, and $K(s)$ has strength at most sixteen after dropping scalar constants. For physical $H_0$ write $h=4c_\alpha\epsilon_\alpha(1+w_\alpha)(1+4q)^2$ with $c_\alpha$ the fixed conversion factor from (1.5) to our convention. This bounds its strength for every L.

### Path, response and choice of aspect parameter

Every pair term preserves the sum of orbital indices modulo L, hence commutes with the dipole. The path uses precisely the reweighted squares and perturbation (1.18). Take $\alpha_*$ and $C_{\rm gap}$ from (2.51)–(2.53), so $\sup_{L\ge12}\beta_L\le C_{\rm gap}q$. This input controls the spatially weighted perturbation, a stronger requirement than the strength estimate just derived. By Corollary 2.5 the path remains gapped through $s=1$ at $g=1/10$ when $C_{\rm gap}q\le19/20$, since $(2-g)/(2\beta_L)\ge1$. At zero the three patterns have different dipoles. Continuity of the isolated projection preserves the integer rank one in each sector. The gap to all other states in a given sector is at least g. At one, (1.10)–(1.11) identify the projection with the three physical zero modes.

For even interactions of support at most four, disjoint terms commute. Given an inner term of K, the first overlapping A terms have summed norm at most $4a$, with $a$ the strength of A. The next overlap meets a union of at most eight sites and costs at most $8a$. Two commutators cost a factor four. Summing over K gives
$$\|[A,[K,A]]\|\le128L\,\mathrm{strength}(K)a^2.$$
In parallel transport gauge, $v'=-\sum_{j>0}v_j V_{j0}/(E_j-E_0)$ within the sector. Differentiating the expectation, inserting two factors $\sqrt{E_j-E_0}$ and using the gap on the remaining inverse square gives the stated energy-weighted Cauchy bound. Each sum is half the double commutator. Since the strength of T is at most b, this yields
$$|\partial_s\langle T\rangle|\le D L b q,\qquad D=128\cdot16\cdot216/g^2.$$
One explicit fixed choice in terms of the imported constants is
$$\alpha=1+\max\{2,\alpha_*,\sqrt{\tfrac12\log(1+20 C_{\rm gap}/19+12D)}\}.$$
Then $q<1/(12D)$ and the integrated error is less than $bN/4$ as $L=3N$. The initial expectation is $-bN$, proving the trial inequality. The constants of (2.53) have not been assigned invented numerical values.

### Physical commutators

For $A=c^\dagger_{i+k}c_i$ only terms meeting the two sites contribute. Thus $\|[H(t),A]\|\le4(h+b)$ for $0\le t\le1$. The energy increment in the normalized trial is bounded by $\|[H,A]\|\|A\|/\|Av\|^2\le6(h+b)$, so one may take $C_0=6(h+b)$. Since the perturbation commutes with T, the second commutator uses only $H_0$. A rank-three projection costs at most three times the norm, giving $C_1=9\cdot128h b^2$ in the trace estimate. These bounds apply even when the lowest triple has internal crossings.
