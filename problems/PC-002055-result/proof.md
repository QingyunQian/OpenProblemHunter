# An exactly direct mobility transition with spin mixing and gapless spectrum on both sides

I construct a disordered AII transition stable within an explicit correlated family. Both insulating phases have arbitrarily low-energy states. Stability under unrestricted generic AII perturbations remains open.

At every noncritical mass there is a fractional-moment localization window and the Fermi index equals that of a clean Dirac pair. At the single critical mass even the fractional moment estimate at the Fermi energy fails. The model has finite-range hopping and can use independent onsite random blocks.

## Construction

Use the clean spin pair $`h_m(k)=\mathrm{diag}(d_m(k),\overline{d_m(-k)})`$,

```math
d_m=\sin k_x\,\sigma_x+\sin k_y\,\sigma_y+(m+2-\cos k_x-\cos k_y)\sigma_z,\quad |m|<1.
```

Time reversal exchanges the blocks with the usual relative minus sign. At every site add one Kramers pair with $`V_x=v_x I_2`$, independent bounded scalars with common bounded density positive near zero. Let $`C`$ be a bounded onsite map from the four clean orbitals to the pair, intertwining time reversal. It can be independent site disorder independent of $`V`$, with a continuous distribution of two quaternionic entries. Generic entries can mix physical spin, for example by using distinct spin rotations on the two orbitals. Put

```math
H_{m,t}=\begin{pmatrix}I&t C^\dagger\\0&I\end{pmatrix}
\begin{pmatrix}h_m&0\\0&V\end{pmatrix}
\begin{pmatrix}I&0\\t C&I\end{pmatrix},\qquad 0\le t\le1 .
```

Use $`t=1`$ for the transition. This is an ordinary Hermitian Hamiltonian, not a generalized eigenproblem. The factors are not unitary. Zero belongs to the essential spectrum by taking orthogonal site vectors in the added block with $`v_x\to0`$. Almost surely there is no kernel since the clean cone has measure zero and no $`v_x`$ vanishes.

## Localization at nonzero mass

Write $`D=tC`$, $`g=\mathrm{dist}(0,\mathrm{spec}\,h_m)>0`$. Apply the inverse triangular factors to $`H-z`$. The new upper diagonal block is $`K=h_m-z(I+D^\dagger D)`$, the off-diagonals $`zD^\dagger,zD`$. Its inverse $`K^{-1}`$ exists and has uniformly exponentially decaying entries for small $`|z|`$ by exponential conjugation: a weight $`e^{\mu d(x,x_0)}`$ truncated at finite distance changes the hopping norm by $`O(\mu)`$, so a Neumann series suffices. The lower Schur complement is

```math
S=V-z-z^2 D K^{-1}D^\dagger .
```

Condition on $`C`$. This is diagonal scalar disorder with hopping bounded by $`C_m |z|^2 e^{-\mu|x-y|}`$. Here is a direct verification of fractional moments to cover the energy dependence and rank-two sites.

For $`\Im z>0`$ the imaginary part of the entire transformed pencil is at most $`-c\Im z\, I`$ with $`c>0`$ uniform in $`t`$, since the triangular factors and inverses are bounded. Substituting the upper-block solution into the quadratic form gives the same inequality for $`S`$ and its site compressions. All these matrices are self-dual under transpose conjugated by the block symplectic matrices (transpose does not conjugate $`z`$). This property passes to the inverse, and any diagonal two-dimensional block of the inverse is scalar. Thus after eliminating all but site $`x`$, its diagonal resolvent is $`(v_x-a)^{-1} I_2`$ with $`a`$ independent of $`v_x`$. For $`0<s<1`$ its conditional $`s`$-moment is bounded by $`B_s`$ uniformly, by integrating the scalar singularity over distance one and bounding the rest by one.

For a removed set of sites use the same compressed matrix. Off diagonal, the row resolvent identity after deleting $`x`$ gives the upper bound on its expected block norm to power $`s`$ by

```math
B_s\sum_{u\ne x}\|S_{xu}\|^s\,\mathbb E\|(S^{(x)})^{-1}_{uy}\|^s,
```

where the expectation still conditions on $`C`$. Choose $`0<\nu<s\mu`$ and then $`|z|`$ small enough that the weighted row sum with $`e^{\nu|x-u|}`$ including $`B_s`$ is below one half. Iteration gives exponential decay uniformly as $`\Im z\downarrow0`$. The unexpanded remainder vanishes by the fixed-$`z`$ inverse norm bound and the geometric factor. Block inversion and the onsite factors transfer the estimate to the entire resolvent, decreasing the exponent if needed. Thus there is a genuine interval about zero of fractional-moment localization in the bulk.

## Index without a spectral gap

On the imaginary axis instead eliminate $`V-z`$ in the **original** pencil. For $`z=i\eta`$, $`Q=V(V-z)^{-1}`$ has norm at most one. The clean-block Schur complement is

```math
P=h_m-z(I+D^\dagger Q D).
```

Its inverse is bounded by $`2/g`$ for small $`|\eta|`$. The other inverse blocks are $`-P^{-1}D^\dagger Q`$, $`-QDP^{-1}`$ and $`(V-z)^{-1}+QDP^{-1}D^\dagger Q`$. Consequently the difference of the full resolvents at $`t`$ and at zero is uniformly bounded near $`\eta=0`$, even in operator norm. At infinity it is $`O(|\eta|^{-2})`$ by the resolvent identity.

The difference of the negative spectral projections is therefore a norm-convergent imaginary-axis integral of resolvent differences (integrate first symmetrically and use scalar spectral calculus). It is norm-continuous in $`t`$ by domination, and is a norm limit of finite-propagation operators, since each fixed nonreal resolvent is approximable by polynomials. The starting projection has this same property by the clean gap and onsite form. Hence all commute modulo compact operators with a unit flux phase $`U(x)=(x_1+i x_2)/|x|`$ with arbitrary unit value at the origin, by vanishing variation at infinity. The class AII mod-two Fredholm index of the compressed flux is constant along this norm path. At zero coupling the onsite sector contributes zero and the conjugate pair gives the parity of the first block Chern number, by the usual spin-conserving flux index. The degree is zero for $`m>0`$ and odd for $`m<0`$ since the south pole then has the sole regular preimage $`(0,0)`$.

## The exceptional mass

At $`m=0`$ a uniform exponential fractional moment estimate for $`z=i\eta`$ would imply a square summable solution of $`H\psi=\delta`$ for a clean-orbital point vector. Indeed the expected sum of the $`s`$-powers of column entries is bounded. Fatou along $`\eta=1/j`$ gives a subsequence of bounded column norms almost surely. Take a weak limit in $`\ell^2`$. The lower equation forces the added component to be $`-D\psi_{\rm clean}`$ by injectivity of $`V`$. Thus $`h_0\psi_{\rm clean}=\delta`$. This is impossible: the squared Fourier norm of the inverse on that constant spinor grows as $`|k|^{-2}`$ near zero. Hence exactly one mass lacks the localization estimate.

This proof survives bounded changes of the mixing distribution and scalar density within the stated family. An unrelated random perturbation in the clean block destroys the zero-energy cancellation. I do not infer diffusion or its absence under such generic changes.

## Context and sources

The AII setting is reviewed by Evers and Mirlin. I use the standard flux-index facts discussed by Katsura–Koma and Bols–Schenker–Shapiro. The construction below uses two different eliminations of the same random orbitals to control localization and index continuity. No previous Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2055) · [arXiv 0707.4378](https://arxiv.org/abs/0707.4378) · [arXiv 1508.05485](https://arxiv.org/abs/1508.05485) · [arXiv 2110.07068](https://arxiv.org/abs/2110.07068)
