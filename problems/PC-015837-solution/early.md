# A controlled interval of spreading

Here is an analytic check on the interpretation of the computation. It concerns the initial expansion, before the nonlinear region and the long-time transport studied in [the main answer](proof.md). Background on logarithmic time scales includes [Bouclet & De Bièvre](https://arxiv.org/abs/math-ph/0409069) and [How do wave packets spread?](https://arxiv.org/abs/1112.4056). We need only the local linear instability. Global hyperbolicity or mixing is unnecessary.

Fix $`-.1<k<.3`$ and fixed $`b>0`$. Let $`z=(x,y,p_1,p_2)`$ in the centered chart, $`D=\operatorname{diag}(1,-1)`$ and let $`M`$ be one tangent step at the origin,

```math
q'=q+Dp,\qquad p'=p-Aq',\qquad
 A=\begin{pmatrix}k-.1&-.1\\-.1&0\end{pmatrix}.
```

Write $`\rho>1`$ for its spectral radius, $`s=(4\pi N)^{-1/2}`$, $`w_t=s\rho^t`$, and $`\Pi z=q`$. Use the centered packet of the main answer, even $`N`$, and any of the spatial grid offsets. On the covering space let $`Z`$ be the zero-mean classical Gaussian of that answer, before wrapping.

**Claim.** Throughout

```math
0\le t\le(1/4-\epsilon)\log N/\log\rho,\qquad 0<\epsilon<1/4,
```

the classical and the quantum position laws, each divided in scale by $`w_t`$, are within $`o(1)`$ of the law of $`\Pi M^t Z/w_t`$ in bounded Lipschitz distance. The eigenvalues of this comparison covariance lie between strictly positive finite constants, uniformly in $`t,N`$. In particular if $`t`$ also tends to infinity in this interval, the mass in **any fixed multiple of the original position width** tends to zero in either description. Yet the probability of a hit in the fixed exterior by time $`t`$ tends to zero even with measurement at every step.

Constants in this result may depend on $`k,b`$. The bound is sufficient and no sharp break time is claimed. It does not give a long-time theorem by exchanging limits in $`N`$ and $`t`$.

## Linear and classical estimates

Eliminating momentum gives $`q_{j+1}+q_{j-1}=(2I-DA)q_j`$. The eigenvalues of $`DA`$ are

```math
\mu_\pm=\tfrac12(k-.1\pm i\sqrt{.04-(k-.1)^2}).
```

The four simple multipliers solve $`\lambda+1/\lambda=2-\mu_\pm`$. The unstable real plane projects isomorphically onto the position plane. Indeed, the real and imaginary parts of the position eigenvector for the growing complex solution are independent, or the real matrix $`DA`$ would have a real eigenvector with nonreal eigenvalue. On that plane $`M`$ is similar to a rotation times $`\rho`$. Thus $`\|\Pi M^t\|\le C\rho^t`$ and both nonzero singular values are at least $`c\rho^t`$, by restriction to the unstable plane. The fixed covariance of $`Z/s`$ is positive definite, proving the comparison statement.

The lift of the true step is $`F(z)=Mz+O(|z|^3)`$ near zero. If $`|z|\rho^t`$ is sufficiently small, iteration gives, simultaneously for $`0\le j\le t`$,

```math
|F^j(z)|\le 2C|z|\rho^j,\qquad
 |F^j(z)-M^jz|\le C'|z|^3\rho^{3j}.
```

To see this, insert the first bound for earlier steps in the variation-of-constants sum. The sum of $`\rho^{j-1-i}\rho^{3i}`$ for $`i<j`$ is bounded by a constant times $`\rho^{3j}`$. A small enough cutoff on $`|z|\rho^t`$ then closes induction, keeping the entire orbit inside the central chart and away from the exit. For the random $`Z`$ the excluded mass is $`O(\exp(-c/w_t^2))`$, and the expected scaled displacement on the retained set is $`O(w_t^2)`$.

## Quantum estimate including the grid

Let $`f_0`$ be the normalized unperiodized wave function on the plane and set

```math
(P_N f)_j=N^{-1}\sum_{r\in\mathbb Z^2}
 f((j+\theta)/N-(1/2,1/2)+r).
```

Let $`f_i`$ evolve by the free step followed by the quadratic kick with potential $`V(0)+q^TAq/2`$ on the plane. Its Wigner function is carried by $`M`$. This follows, for example, by taking the Fourier transform in the separation in $`f(q+u/2)\overline{f(q-u/2)}`$. The difference of the two quadratic potentials is $`u^TAq`$, giving translation by $`-Aq`$ in momentum. In the momentum description the kinetic term similarly translates position by $`Dp`$. Direct Gaussian integration gives initial covariance that of $`Z`$. Hence $`|f_i|^2`$ is exactly the Gaussian density of $`\Pi M^i Z`$, with pointwise bound $`C w_i^{-2}\exp(-c|q|^2/w_i^2)`$. A position kick leaves that density unchanged.

The plane free step intertwines exactly with the discrete one under $`P_N`$. In Fourier frequencies $`\ell\in\mathbb Z^2`$ the multiplier is $`\exp[-i\pi(\ell_1^2-\ell_2^2)/N]`$, unchanged under $`\ell\mapsto\ell+Nr`$ for even $`N`$. Poisson summation groups precisely these aliases, including all grid-origin phases. The true periodic kick also commutes with sampling and summation.

The projected Gaussian has squared norm $`1+O(e^{-c/w_i^2} + e^{-c N^2w_i^2})`$. Indeed, different translated copies in the squared sum overlap only in Gaussian tails. The diagonal sum is a rectangular-rule Gaussian sum on the whole lattice with mesh $`1/N`$, whose nonzero reciprocal terms give the second error by Poisson summation. Dropping the exponentially small tails, replacing each cell's mass by its midpoint density times its area costs $`O((Nw_i)^{-1})`$ in summed absolute error. This follows by bounding the gradient by $`C w_i^{-3}\exp(-c|q|^2/w_i^2)`$ on cells, with adjusted constants. Moving each such cell's mass to its grid point costs the same order in scaled Lipschitz tests. All estimates hold for translated grids.

For a kick at step $`i`$, the difference between the true and quadratic phase multipliers is bounded by $`C N|q|^4`$ by the cosine remainder. Applied before periodization to the freely advanced Gaussian, the projected error has norm at most $`C Nw_i^4`$. Explicitly the squared lattice norm for the central copy is bounded by

```math
\frac{C}{N^2}\sum_j N^2|q_j|^8 w_i^{-2} e^{-c|q_j|^2/w_i^2}
 \le C' N^2w_i^8 .
```

Here $`q_j`$ runs in the central cell, $`Nw_i\gtrsim\sqrt N`$, and the translated-copy norms sum to an exponentially small correction by the same envelope. Telescoping with the exact unitary therefore gives

```math
\|\psi_t-P_N f_t\|_2\le C\sum_{i=1}^t Nw_i^4+Ce^{-cN}
 \le C'\rho^{4t}/N+Ce^{-cN}.
```

This tends to zero and controls any bounded position observable. The bounded Lipschitz assertion follows. For a shrinking ball in scaled coordinates, first majorize by a Lipschitz cutoff of fixed small radius, then send that radius to zero using the uniform covariance bounds.

Finally, with $`P_E`$ the exit projector and $`Q_E=I-P_E`$, compare $`(Q_E U)^t\psi_0`$ and $`U^t\psi_0`$ by telescoping. The norm difference is at most

```math
\sum_{i=1}^t\|P_E\psi_i\|\le C\rho^{4t}/N+C(t+1)e^{-c/w_t^2}=o(1).
```

The survival norm thus tends to one. Together the estimates separate initial spreading, exit and interference at much later times.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
