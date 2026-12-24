# A coherent counter with uniform diamond guarantees and a channel-only memory lower bound

Partial result covering only photon-count feedback where a count-indexed table sets the drive amplitude $`u_j`$ on one fixed Hamiltonian $`G`$ with specified ports. Every periodic drive table of period $`M`$ is implemented with dimension $`M`$, and every bounded count table admits a Poisson-tail dimension upper bound. A separate sampled Hankel lower bound certifies dimension at least $`\sqrt M/2`$ on explicit qubit examples for all stationary finite Markov controllers, but only for errors below the instance-dependent threshold $`\sigma_{\min}(H)/M`$, which is not evaluated. The upper bound (dimension $`M`$) and lower bound (dimension at least $`\sqrt M/2`$) do not match.

A counter of dimension $`M`$ has uniform diamond error at most twice a Poisson upper tail at $`M`$. Exact dimension $`M`$ suffices for period $`M`$. A sampled Hankel test certifies dimension at least $`\sqrt M/2`$ for small enough error on explicit qubit examples.

## Class of filters and ports

Take an $`n`$-level plant with fixed Hamiltonian $`H`$, monitored coupling $`L`$ with $`\|L\|^2\le\lambda`$, return port coupling $`iG`$ with $`G`$ Hermitian of bounded norm, and arbitrary further fixed unobserved Lindblad noise. Both ports have identity scattering. All input fields are vacuum. The classical filter counts detected photons at the first port. At count $`j`$ its drive Hamiltonian is $`u_j G`$, $`|u_j|\le B`$, in addition to the fixed generator including both vacuum dissipators. Thus the drive can change after each click without latency. No limitation on the bounded table as a function of count is needed.

Use an initially uncorrelated controller in $`|0\rangle`$ on $`M`$ states, zero internal Hamiltonian, with cyclic shift $`S`$ as unitary scattering for the outgoing count field and zero coupling on that line. On a separate line directed back into the return port use identity scattering and diagonal coupling

```math
F=-\tfrac12\sum_{j=0}^{M-1}u_j |j\rangle\langle j|.
```

This specifies scattering norm one and coupling norm at most $`B/2`$. There is no scattering between the two lines. The two cascades have a well-defined zero-delay joint generator with no algebraic field cycle.

The count cascade gives jump $`L\otimes S`$. The return cascade gives jump $`iG+F`$ with tensor identities understood and Hamiltonian correction $`\operatorname{Im}((-iG)F)=-GF`$. On a diagonal controller block with value $`f`$ the dissipator of $`iG+f`$ is $`\mathcal D[G]+if[G,\cdot]`$. The total additional drive is therefore $`-2fG`$, including the cascade Hamiltonian. Diagonal blocks remain diagonal. With $`\mathcal L_0`$ the fixed plant generator including $`\mathcal D[L]`$, they satisfy

```math
\dot\rho_j=\mathcal L_0(\rho_j)-iu_j[G,\rho_j]-L\rho_j L^\dagger+L\rho_{j-1}L^\dagger
```

with cyclic labels. These are exactly the unnormalized counting equations with a periodic table, also with a passive reference. Tracing the controller sums the blocks. No observation of the coherent implementation is necessary.

## Uniform approximation

For arbitrary tables the common trajectories with fewer than $`M`$ clicks have identical quantum operations. The remaining two CP subchannels have total output trace at most $`\Pr(\operatorname{Poisson}(\lambda T)\ge M)`$ each on every input state with reference, by the intensity bound and thinning a rate-$`\lambda`$ candidate process. The triangle inequality gives

```math
\sup_{0\le t\le T}\|\mathcal E_t-\widetilde{\mathcal E}_t\|_\diamond
 \le 2\Pr(\operatorname{Poisson}(\lambda T)\ge M).
```

Indeed channel distinguishability permits optimization over states with reference. Take the first positive $`M`$ meeting the required tolerance, or the exact period if smaller. For $`M>\lambda T`$ the simpler bound $`2(e\lambda T/M)^M`$ also suffices when small.

## A dimension witness using only the target channels

Allow any stationary Markovian joint generator on plant and auxiliary dimension $`d`$, with arbitrary fixed independent auxiliary initial state. Choose $`\|X\|_1,\|Y\|_\infty\le1`$, and build

```math
H_{ij}=\operatorname{Tr}[Y\mathcal E_{(i+j)h}(X)],\quad 0\le i,j<K,\quad (2K-2)h\le T .
```

The simulator matrix factors through the $`(nd)^2`$-dimensional joint operator space by splitting its semigroup at $`jh`$. Its spectral-norm error is at most $`K\epsilon`$ by entrywise diamond control. Hence $`d\ge\sqrt{\#\{\sigma_i(H)>K\epsilon\}}/n`$ by singular-value perturbation.

For a nonvacuous family take $`n=2`$, $`L=\sqrt\lambda Z`$, $`G=Z/2`$, zero other terms, and distinct real bounded drives on a period $`M`$. The evolution of the 01 matrix unit in count blocks has generator

```math
A=(-\lambda-1/2)I-i\operatorname{diag}(u_j)-\lambda S ,
```

where now $`S`$ shifts the column of block coefficients. Use that matrix unit as $`X`$ and its adjoint as $`Y`$. The output is $`\mathbf1^T e^{tA}e_0`$. The columns $`A^j e_0`$, $`j<M`$, are independent by their last new coefficient $`(-\lambda)^j`$. The rows $`\mathbf1^T A^i`$ are independent for sufficiently small positive $`\lambda`$, since at zero rate their determinant is Vandermonde. Equivalently for any fixed positive rate the top homogeneous part in the drives is Vandermonde, so generic bounded choices work. For $`K=M`$ and sufficiently small positive $`h`$, both sampled factors are invertible. Indeed replace successive powers of $`e^{hA}`$ by powers of $`(e^{hA}-I)/h`$ using invertible triangular operations, then take the limit. The stated lower bound follows for $`\epsilon<\sigma_{\min}(H)/M`$. This tolerance can depend on the instance.

## Context and sources

The quantum-control problems motivate the comparison. I use the SLH cascade rule of Gough and James for the field construction. The memory estimates compare full channels including ancilla inputs. No earlier Commons submission was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1425) · [arXiv 1304.0819](https://arxiv.org/abs/1304.0819) · [arXiv 0707.0048](https://arxiv.org/abs/0707.0048) · [arXiv 1611.00375](https://arxiv.org/abs/1611.00375)
