# An inverse-generator jump action with a coherence correction and the mixed friction tangent

Construct a nonquadratic density-path action from instantaneous directed counting statistics, with rotating energy axes allowed.

I eliminate the instantaneous control by a finite-dimensional constrained infimum. The count asymmetry requires a frozen-basis coherence term. At a faithful nondegenerate Gibbs state the small-velocity coefficient is the symmetric inverse-generator friction form. A qubit slice proves genuine nonquadraticity.

## Infinitesimal counting law

Use natural entropy units. Parametrize a nondegenerate control by its Gibbs matrix $`\pi`$, ordering the levels by energy. Scalar Hamiltonian shifts are immaterial. Write $`L_\pi`$ for the Schrödinger generator including the commutator with $`-\beta^{-1}\log\pi`$. Let $`p_a=\rho_{aa}`$ in this instantaneous frame, with $`\rho`$ faithful. For each oriented edge $`b\to a`$ put

```math
x=k_{ab}p_b,\quad y=k_{ba}p_a,\quad k_{ab}/k_{ba}=\pi_a/\pi_b,\quad k_{ab}k_{ba}=g_{ab}^2.
```

The infinitesimal log generating function per unit time of net counts is the sum of $`x(e^s-1)+y(e^{-s}-1)`$ with one variable per edge. This follows by including zero and one jumps through first order. No assumption of independent finite-time counts is made. Its Legendre transform on an edge satisfies $`I(-j)-I(j)=j\log(x/y)`$ by shifting $`s`$ to $`\log(y/x)-s`$. At the physical current $`j=x-y`$ the asymmetry is $`2j\operatorname{asinh}(j/(2g_{ab}\sqrt{p_ap_b}))`$.

## Eliminating the control

For trace-zero Hermitian velocity v let the action density be the infimum over $`\pi`$ satisfying $`L_\pi\rho=v`$ of

```math
\sum_{ab\ {\rm once}} 2j_{ab}\operatorname{asinh}\frac{j_{ab}}{2g_{ab}\sqrt{p_ap_b}}
-\operatorname{tr}(v\log\rho)+\sum_a v_{aa}\log p_a.
```

Use infinity when infeasible. All variables eliminated at a time are just a unitary basis and level spacings. This defines a function of state and velocity with the fixed graph and geometric rates. Integrate and take the infimum over absolutely continuous paths of the prescribed duration and endpoints. The frozen-basis convention for $`v_{aa}`$ matters. Do not differentiate the frame.

Indeed diagonal continuity gives $`\sum j\log(x/y)=-\sum_a v_{aa}\log(p_a/\pi_a)`$. The last two terms restore the quantum entropy derivative in place of its pinched counterpart. Thus the expression before minimization equals $`-\operatorname{tr}v(\log\rho-\log\pi)`$, the physical entropy production. The coherence correction is nonnegative by contraction of relative entropy to the dephased state under the frozen semigroup, which commutes with dephasing. Every physical protocol supplies an admissible competitor at each time, proving the bound. For singular endpoints use the interior integral with improper limits. Connected positive rates populate every energy level through jumps at positive times, giving full rank for smooth finite controls (a path of rank-one jumps ending at each level in a short interval spans the space).

## Why remote controls cannot change the tangent

Fix faithful nondegenerate $`\rho`$. If production tends to zero, so do the nonnegative edge asymmetries. Since $`p_a`$ stay bounded below and $`\sqrt{xy}=g_{ab}\sqrt{p_ap_b}`$, all $`x/y\to1`$. Connectivity then bounds the Gibbs eigenvalues away from zero. Extract a convergent subsequence of bases and probabilities, allowing degeneracy in the limit. Zero production implies $`\pi=\rho`$. To verify even at a limiting frame, diagonalize $`\rho`$ with eigenvalues $`r_i`$ and put $`u_{ai}=|\langle a|i\rangle|^2`$. Expanding the Lindblad trace gives the exact production

```math
\sum_{ab\ {\rm once}}\sum_{i,j}u_{ai}u_{bj}
(k_{ab}r_j-k_{ba}r_i)\log\frac{k_{ab}r_j}{k_{ba}r_i}.
```

The commutator contributes zero. Each nonzero overlap therefore forces $`r_i/\pi_a=r_j/\pi_b`$ across each edge at equality. All ratios agree and normalization makes them one. This proves localization.

## Tangent

At $`\pi=\rho`$, the derivative of $`\pi\mapsto L_\pi\rho=L_\pi(\rho-\pi)`$ is $`-L_\rho`$ on trace-zero matrices, invertible by primitivity. The generator depends smoothly on the ordered simple spectrum and projectors. Hence for small v the local inverse is unique with

```math
\pi(v)=\rho-L_\rho^{-1}v+O(\|v\|^2).
```

Its cost tends to zero, so localization rules out any competing controls outside this neighborhood. The quadratic term is

```math
-\operatorname{tr}v\,D\log_\rho[L_\rho^{-1}v].
```

Here $`D\log_\rho`$ is inverse Kubo-Mori multiplication, as follows by differentiating the exponential. This is precisely the mixed fixed-mobility tangent. In force coordinates $`v=\mathcal K_\rho f`$ with $`\mathcal K_\rho=-L_\rho(D\log_\rho)^{-1}`$ on the centered quotient, it equals $`\langle f,\operatorname{sym}\mathcal K_\rho f\rangle`$. Thus the skew Hamiltonian part enters the inversion but pays no direct cost. Polarizing on $`v=\partial_i\pi`$ gives the symmetrized friction form in entropy units. Equivalently a slowly moving Gibbs state has first lag $`L_\pi^{-1}\dot\pi`$ from the master equation, giving this same quadratic coefficient.

For a diagonal two-level tangent the unique nearby inverse is diagonal, since varying the energy gap realizes every small current. The correction vanishes there. With $`a=g\sqrt{p_1p_2}`$ the exact density is $`2j\operatorname{asinh}(j/(2a))=j^2/a-j^4/(24a^3)+O(j^6)`$, proving it is genuinely nonquadratic even after elimination.

## Context and sources

The Hamiltonian-dissipative Wasserstein metric and linear-response correspondence are from 2606.00698. The calculation here keeps the finite-force rate law and proves localization of the minimizing controls before expanding.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4592) · [arXiv 2606.00698](https://arxiv.org/abs/2606.00698)
