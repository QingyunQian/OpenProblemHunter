# Sharp Gaussian reduction for multimode quadrature entropies by conditional entropy drift

The determinant conjecture for arbitrary nonsingular commutator matrix and all states with finite unit-bin Shannon entropy in each measured coordinate. This includes every finite-energy state and allows infinite second moments. No commutation partition is required.

In this class the exact infimum equals the symplectic pure-Gaussian infimum, which implies the proposed determinant bound. The proof treats general frames by a coercive regularization, including nonattainment of the Gaussian optimization.

## Statement

The span of the measured forms is symplectic by nonsingularity, so choose a symplectic basis there, extend it, implement the coordinate change by a metaplectic unitary and discard unused modes. In these $`r=m/2`$ modes write the forms as $`u_j^T R`$, row matrix $`U`$, with $`[R_a,R_b]=iJ_{ab}`$ for standard symplectic $`J`$. Write $`h_0=\frac12\log(\pi e)`$. I obtain

```math
\sum_j h(u_j^T R)\ \ge\ m h_0+
 \inf_{S\in{\rm Sp}(2r,\mathbb R)}\sum_j\log |S^Tu_j|.
```

The right side is approached by transformed vacua. Hadamard bounds the sum of logs from below by $`\log|\det U|`$ and $`C=UJU^T/2`$, proving the claimed consequence.

## Balanced frames

Suppose a finite positive measure $`\mu`$ of unit directions has $`M=\int vv^T d\mu(v)`$ commuting with $`J`$. I first show that the integral of the marginal entropies is at least $`\mu(1)h_0`$ on finite total-number superpositions.

Use Lian's normalized diffusion with independent circular complex Brownian noises for **all** annihilators. On the subspace of total number at most $`K`$, write $`a_b`$ for the restricted lowering operators, $`N=\sum a_b^* a_b`$, $`\alpha_b=\langle a_b\rangle`$. Evolve

```math
d\psi=\left(-N/2+\sum_b\bar\alpha_b a_b-\tfrac12\sum_b|\alpha_b|^2\right)\psi\,dt+
 \sum_b(a_b-\alpha_b)\psi\,dZ_b,
 \quad dZ_b d\bar Z_c=\delta_{bc}dt,\quad dZ_b dZ_c=0 .
```

The norm is preserved by Itô's rule, giving a global finite-dimensional solution by smoothness on the sphere. Its projector drift is $`\sum a_b\rho a_b^*-\{N,\rho\}/2`$, the ordinary loss generator even without truncation on these inputs. Thus $`\mathbb E\langle N\rangle_t=e^{-t}\langle N\rangle_0`$.

By a passive mode change take a given quadrature to $`Q=x`$ in the first mode, with conjugate $`P`$ corresponding up to sign to $`Jv`$. This unitary mixing preserves the total cutoff and rotates the complex noises unitarily. Write $`p(x)=\int|\psi(x,y)|^2dy`$ and $`m_b(x)=\int\bar\psi(x,y)(a_b-\alpha_b)\psi(x,y)dy`$. The marginal drift is $`\frac12(xp)'+\frac14p''`$ by substituting $`a_1=(x+\partial_x)/\sqrt2`$ in the loss generator (other modes trace out), and its noise is $`2\operatorname{Re}\sum m_b\,dZ_b`$. Consequently the expected entropy drift is the expectation of

```math
-\tfrac12+I(p)/4-\int\sum_b |m_b|^2/p\,dx,\qquad I(p)=\int (p')^2/p.
```

For justification use $`-(p+\delta)\log(p+\delta)+\delta\log\delta`$ and integrate the drift by parts before taking $`\delta\downarrow0`$. The transport term is $`\frac12\int xp'p/(p+\delta)`$, and the two quadratic denominators become $`p+\delta`$. The ratios are dominated by $`4\int|\partial_x\psi|^2dy`$ and $`\int|(a_b-\alpha_b)\psi|^2dy`$ respectively. Polynomial times Gaussian envelopes are uniform at fixed cutoff over normalized states and rotations. The regularized stochastic integrals have zero expectation on finite time intervals, and the regularized entropies converge by the same envelopes with a fractional power. This proves the integrated expectation identity even at nodes.

The key marginal estimate uses only

```math
\operatorname{Re}m_1=((x-\langle Q\rangle)p+p'/2)/\sqrt2 .
```

Its squared integral with weight $`1/p`$ equals $`(\operatorname{Var}Q-1+I/4)/2`$. Hence the drift is at most $`I/8-\operatorname{Var}Q/2`$, bounded by $`(\operatorname{Var}P-\operatorname{Var}Q)/2`$ by Cauchy-Schwarz applied to the derivative after removing the mean momentum phase. This accounts for entanglement with the other modes without requiring the reduced mode to be pure.

Integration in $`v`$ cancels the variance difference since $`JMJ^T=M`$. Thus expected integrated entropy cannot increase. The energy decay forces convergence to the vacuum ray in probability. At fixed cutoff entropy is bounded and continuous uniformly in the direction by the Gaussian envelopes, giving the assertion. Concavity extends it to mixtures at fixed cutoff.

It also holds for finite-energy states by normalized number truncation. Trace norm convergence gives $`L^1`$ convergence of every marginal. Uniform energy bounds control second moments and the suprema of densities by the one-dimensional Sobolev bound applied to the square root (the derivative bound follows from Cauchy-Schwarz, also for mixtures). This gives entropy convergence uniformly in the required dominated-convergence sense. Indeed on tails bound $`-p\log p`$ above by $`|x|p+e^{-1-|x|}`$ and below by $`-p\log^+\|p\|_\infty`$.

## Balancing without a compactness assumption on optimizers

Add to the original list a mass $`\epsilon>0`$ uniformly distributed on the unit sphere, with uniform probability $`\sigma`$. Minimize

```math
F_\epsilon(S)=\sum_j\log|S^Tu_j|+\epsilon\int\log|S^Tv|d\sigma(v).
```

The integral is bounded below by $`\log\|S\|+\int\log|v_1|d\sigma`$, with finite constant, by the top singular direction. Hadamard bounds the first term below. Thus the minimum is attained on the closed symplectic group. At a minimizer, push all directions forward by $`S^T`$ and normalize each separately, retaining weights. Vary $`S`$ on the right by $`\exp(tH)`$ for symmetric $`H`$ anticommuting with $`J`$. Differentiation gives $`\operatorname{tr}HM=0`$ for the new frame. Taking $`H=(M-JMJ^T)/2`$ gives balance.

Apply the balanced inequality to the inversely transformed state (still of finite energy for fixed $`S`$) and restore the lengths. The original entropy sum plus $`\epsilon`$ times its spherical-average counterpart is at least $`(m+\epsilon)h_0+\min F_\epsilon`$. The spherical entropy average is finite by the preceding uniform estimates. The extra log integral is bounded below uniformly since $`\|S\|\ge1`$. Let $`\epsilon`$ decrease to zero to prove the statement at finite energy.

## Removing the energy condition

Assume only that each $`X=u_j^TR`$ has $`H(\lfloor X\rfloor)<\infty`$. Apply the result to $`\rho_t=e^{-tN}\rho e^{-tN}/Z_t`$, $`Z_t\to1`$. After passive rotation and scaling the density $`p_t`$ of $`X`$ satisfies

```math
p_t\le e^{rt} Z_t^{-1}\,(p*G_{t|u_j|^2}),
```

where $`G_s`$ is the centered normal density of variance $`s`$. Indeed $`N=(-\Delta+|x|^2-r)/2`$ and the heat kernel with the nonnegative potential is dominated by the free one by the product formula. Apply to absolute wavefunctions, square by Jensen, integrate out other positions and mix. Also $`p_t\to p`$ in $`L^1`$.

The bin entropies of $`p_t`$ have uniformly negligible tails as $`t\downarrow0`$. To see this, for the convolution write the output bin as $`k+l`$ where $`k=\lfloor X\rfloor`$ and $`l`$ is its change. The joint masses are bounded by $`p_k b_l`$ with $`p_k`$ the input bin probabilities and $`b_l`$ a fixed summable Gaussian-tail sequence (use the noise tail beyond $`|l|-1`$). Thus the output bin masses including the bounded prefactor are dominated by a summable sequence with finite entropy after normalization, by subadditivity for addition of independent integers. On sufficiently small masses $`-x\log x`$ is increasing. This proves the tail claim.

On a unit bin, differential entropy contribution is at most minus bin mass times log bin mass by Jensen. On finite unions of bins the entropy integral is upper semicontinuous by $`L^1`$ convergence and Fatou. Therefore $`\limsup h(p_t)\le h(p)`$ even allowing $`-\infty`$, and the sum bound passes to the original state. In particular the assumption holds with any positive absolute moment for each measured coordinate, or finite logarithmic moment by comparison with a summable power law on the integers.

## Context and sources

P. Lian's single-mode sharp inequality supplies the stochastic method. I extend the drift argument by retaining a single conditional noise coefficient for each marginal, then balancing a multimode frame by symplectic variation. The single-mode work including arXiv 2612.16528 concerns other inequalities than the nonsingular multimode determinant case. No earlier Commons submission was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15366) · [arXiv 1809.01052](https://arxiv.org/abs/1809.01052) · [arXiv 1711.04566](https://arxiv.org/abs/1711.04566) · [Source 3](https://hexagonmath.org/pdf/2612.01035v1) · [arXiv 2612.16528](https://arxiv.org/abs/2612.16528)


## Revision of 25 December 2026

The supplement gives an exact nonnegative drift remainder, a descent direction for balancing and an infinite-log-moment family within the proven class.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
