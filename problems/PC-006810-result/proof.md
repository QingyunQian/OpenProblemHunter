# Sharp local information regions for multipass imaging with a damage budget at each pixel

Independent single electrons, coherent unitary controls, elastic phase masks with independent loss, unobserved inelastic channels, local unbiased contrasts at a calibrated point. Both with and without a lossless reference.

With coherent storage and an empty reference path the sharp simultaneous information supremum is diagonal with entries $`4d_j\eta_j/(1-\eta_j)^2`$. Without bypass I give convergent finite optimizations with an explicit tail error. Uniform multipass has a separate explicit matrix frontier. All comparisons charge the same per-pixel damage.

## Information convention and upper bound

Use $`0<\eta_j<1`$, $`d_j>0`$, a fixed finite pixel set, $`C\mathbf1=0`$ for the contrast matrix and positive weight $`W`$. The pixel transmission is $`z_j=\sqrt{\eta_j}e^{i\phi_j}`$. Only the surviving electron and a no-detection flag are available. Counts and settings may be randomized and recorded. Work locally with the phases compensated to zero. For any Fisher matrix $`F`$ the weighted cost is bounded below by

```math
R(F)=\operatorname{tr}(WCF^+C^T)
```

when rows of $`C`$ belong to the range, and infinity otherwise. This local bound is achieved at the working point by adding $`CF^+`$ times the score to the nominal contrasts. This follows from zero score mean and the derivative of that mean with the score function held fixed. Thus one can compare designs without a large-count approximation.

In direction $`x`$, dilate each pixel encounter into survival and loss in a fresh orthogonal mode. Give the lost amplitude the additional phase rate $`-x_j\eta_j/(1-\eta_j)`$, leaving the survival phase rate $`x_j`$. For this isometry $`V`$, $`V^*\dot V=0`$ and $`\dot V^*\dot V`$ on the incident modes is diagonal with entries $`x_j^2\eta_j/(1-\eta_j)`$, zero on bypasses and old loss records. The squared derivative norm of the purified output is the sum of these incident expectations, by recursion. Any classical Fisher information is bounded by four times this norm by Cauchy-Schwarz on each outcome. Conditional scores of successive electrons are orthogonal, including adaptive decisions. Summation (or finite stopping followed by square-integrable convergence) and charging $`1-\eta_j`$ per unit incident probability give

```math
F\preceq D=\operatorname{diag}(4d_j\eta_j/(1-\eta_j)^2).
```


## Attaining all entries with a bypass

Interrogate each pixel separately. Write $`r=\sqrt{\eta_j}`$, $`z=z_j`$, $`s=\sqrt{1-r^2}`$. Feed a loop with a normalized train of $`m`$ equal coherent amplitudes $`a_l=1/\sqrt m`$ from a single electron. The remaining time bins and a reference are stored losslessly. From returning amplitude $`b_l`$ with $`b_1=0`$ take output $`y_l=r a_l-s b_l`$ and send $`s a_l+r b_l`$ through the pixel to give $`b_{l+1}`$. This is a unitary splitter followed by the specimen. Release the final return as an extra output. In the uniform output mode the amplitude converges with its derivative to

```math
y=(r-z)/(1-rz),\qquad y(0)=0,\quad y'(0)=-ir/(1-r^2).
```

Indeed the error is a Cesaro average of a geometric transient of ratio $`rz`$, also summable after differentiation. The total surviving signal probability at zero is $`O(1/m)`$ by the same transient estimate. Put a fixed fraction $`0<p<1`$ of input probability in this signal train and the remainder in a reference. Mix the uniform output with the reference in phase quadrature on a balanced splitter. At zero the two probabilities tend to $`(1-p)/2`$ and derivatives to $`\pm\sqrt{p(1-p)}r/(1-r^2)`$. Their information tends to $`4p\eta_j/(1-\eta_j)^2`$ at damage tending to $`p`$. Randomize the number of probes independently of the unknown phases to spend exactly each budget in expectation. This proves sharpness of $`R(D)`$ as an infimum. A common unknown phase in the vector is already a nuisance in this risk.

## Uniform comparison and the no-bypass version

Take $`J`$ pixels. For uniform illumination and $`k`$ identical passes with no mixing, damage is $`b_j(k)=(1-\eta_j^k)/J`$. Put $`w_j=\eta_j^k/J`$. The attainable Fisher matrix is

```math
F_k=4k^2(\operatorname{diag}w-ww^T/\sum_j w_j).
```

Survival has phase-independent probability. Project the normalized surviving state's derivatives off its common phase. Their Gram matrix is real, and four times it times survival gives the display. To attain it, form a real orthonormal frame by Gram-Schmidt on the state and these projected derivatives, then rotate by a real orthogonal matrix giving every used output nonzero state overlap. Squared amplitudes then give the stated Fisher matrix. Minimize $`R(\sum n_kF_k)`$ over $`n_k\ge0`$ with $`\sum n_k b_j(k)\le d_j`$ for the best recorded uniform mixture. This is convex by the Schur complement. For equal $`\eta,d`$, the information on the contrast space relative to $`D`$ is at best

```math
\max_{k\ge1}\frac{k^2\eta^{k-1}(1-\eta)^2}{1-\eta^k}
```

since the matrices are proportional there. This tends as $`\eta\uparrow1`$ to $`\max_{x>0}x^2/(e^x-1)`$ by $`x=-k\log\eta`$ and vanishing tails.

When **every** path must see the specimen each pass, use the following sharper constructive answer in that same restricted model. A setting is a unit vector and arbitrary inter-pass unitaries on the $`J`$ pixels and an exit POVM, with one chosen pass count. For counts up to $`K`$ form the conic hull of pairs

```math
\left(\left((1-\eta_j)\sum_{l=1}^k|a_{lj}|^2\right)_j,\ \sum_y \nabla p_y\nabla p_y^T/p_y\right).
```

Here $`a_l`$ is the unnormalized incident amplitude propagated by alternating unitaries and the mask, $`p_y`$ the terminal POVM probabilities on the surviving vector plus a separate outcome of probability one minus its squared norm. Drop identically unused outcomes and take closures of regular settings. The cone gives exactly the closure for independent electrons by conditional Fisher addition and randomized counts. Minimize the same $`R`$ under the vector budgets. This is finite-dimensional even with unrestricted outcome count. A POVM is a positive mixture of trace-one effects. Preserve the identity resolution and information by conic Caratheodory using at most $`J^2+J(J+1)/2+1`$ effects since each contribution scales linearly with effect weight. Apply the same argument to settings with dimension $`J+J(J+1)/2`$. With algebraic inputs the resulting polynomial and rational infima can for example be bracketed by real quantifier elimination. Continuous choices are covered by closing finite mixtures.

Here is a tail certificate. Write $`r_*=\max_j\eta_j<1`$. At $`k`$ passes the elastic norm is at most $`r_*^{k/2}`$ and every unit-direction derivative norm at most $`kr_*^{k/2}`$ by the product rule. Cauchy-Schwarz bounds the survival-outcome Fisher contribution by four times the squared derivative norm, and the loss flag adds at most that times $`r_*^k/(1-r_*^k)`$. Expected probe count is at most $`\sum d_j/(1-r_*)`$ by the first encounter. Discarding longer settings thus costs in operator norm at most

```math
e_K=\frac{4\sum d_j}{1-r_*}\sup_{k>K}\frac{k^2 r_*^k}{1-r_*^k}\longrightarrow0.
```

Optimizing with $`e_K I`$ added gives a lower bracket on risk and the ordinary truncation an upper bracket. Their gap vanishes. Indeed the matrices lie in a bounded set and the closed limiting feasible set is compact, so lower semicontinuity of the Schur-complement cost gives the lower limit. For the upper limit mix in arbitrarily little feasible one-pass uniform information, strictly positive on the contrast space, before approximation. All no-bypass matrices kill the common phase. This also supplies a comparison algorithm using exactly the same controls allowed for both general and uniform probes.

## Context and sources

The dose question and the scalar nonentangled limit are from 2201.09183 and 2203.10137. The new steps here include the contrast risk with vector budgets, a truncation certificate for the all-paths-through-specimen convention, and a comparison using that same risk. No earlier answer was found on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6810) · [arXiv 2201.09183](https://arxiv.org/abs/2201.09183) · [arXiv 2203.10137](https://arxiv.org/abs/2203.10137)
