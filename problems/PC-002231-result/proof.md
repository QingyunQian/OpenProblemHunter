# Three conserved expectations reconstruct both split-gas correlations in a two-rapidity benchmark

Develop and test a few-parameter stationary ensemble on a specified coherent-splitting family (partial result). Scope: an exact $`N=2`$ reconstruction for one interaction strength and preparations within two chosen relative modes, plus a larger-$`N`$ symmetry argument that takes the exact stationary state of a fixed seed as an offline input.

For $`N=2`$ in this two-mode family, two population measurements and one nonlocal exchange observable give zero analytical error on both correlation functions $`G(x)`$ and $`I(x)=\tfrac18[\sum_m w_m e^{-2i\pi m x}+(1-w_0)]`$. Discarding inversion coherences loses the strictly positive constant offset $`(1-w_0)/8`$. Keeping $`(1-w_0)/8`$ exact via the directly measured $`w_0=2v`$ gives a uniform tail bound on truncation. Deriving the stationary state from a few conserved expectations and evaluating correlations across general particle numbers and preparations for $`N>2`$ remains open.

## Continuum experiment

Use a ring of length two, kinetic energy $`-\sum_i\partial_i^2/2`$ and pair repulsion $`2\delta(x_i-x_j)`$ within each gas after splitting. With two atoms at zero total momentum use the first two even interacting relative modes

```math
\varphi_j(r)=c_j\cos[k_j(1-|r|)],\qquad k_j\tan k_j=1,\quad j\pi<k_j<(j+1/2)\pi,
```

where $`-1\le r\le1`$, $`c_j^{-2}=1+\sin(2k_j)/(2k_j)`$. Indeed the relative kinetic term is $`-\partial_r^2`$ and the derivative jump equals twice the value at zero. The Fourier overlaps with $`e^{i\pi m r}/\sqrt2`$ are

```math
F_{jm}=\frac{\sqrt2\,c_j k_j\sin k_j}{k_j^2-\pi^2m^2}.
```

Prepare any density matrix on these two incoming modes, with diagonal $`p,1-p`$ and off-diagonal $`z`$. Split every creation operator coherently as $`(a^\dagger+b^\dagger)/\sqrt2`$. No incoming parameters are provided to the predictor.

## Three constants of motion

Use the same-arm sector projector on mode zero summed over both arms, the cross-arm projector on both particles at zero momentum, and the arm-exchange operator restricted to one particle in each arm (zero outside). Denote the measured expectations by $`u,v,s`$. Each commutes with the post-split Hamiltonian. Then

```math
p=2u,\quad D_m=pF_{0m}^2+(1-p)F_{1m}^2,\qquad
w_m=D_m+(2v-D_0)\frac{F_{0m}F_{1m}}{F_{00}F_{10}}.
```

The denominator is nonzero. Both $`D`$ and $`w`$ sum to one by orthonormality. The last input saturates $`s=1/2`$ for this family, forcing the cross block into the symmetric exchange subspace. It can be treated as a symmetry certificate rather than an unknown fit parameter.

## Independent time average and predictions

Number sector weights are $`1/4,1/2,1/4`$. The two requested correlations conserve both arm populations. In each same-arm sector the interacting energies differ, so their conditional stationary distribution is $`p,1-p`$. In the cross sector the relative motion is free. The initial momentum diagonal equals $`D_m+2\operatorname{Re}(z)F_{0m}F_{1m}`$, hence equals $`w_m`$ by the measured zero component. Free dephasing retains exactly the pairs $`m,-m`$ including their mutual coherences. Since exchange is saturated, use the normalized symmetric pair superposition with probability $`2w_m`$ for $`m>0`$ and the zero mode with probability $`w_0`$. Together these rules define a positive stationary ensemble.

Writing $`G(x)=\langle a^\dagger(x)a(0)\rangle`$ and $`I(x)=\langle a^\dagger(x)b^\dagger(0)b(x)a(0)\rangle`$, direct contraction in the cross-arm sector (full-ensemble weight $`w_0/2`$ on $`|0_a,0_b\rangle`$ and $`w_m`$ on the symmetric pair state $`|\psi_m^+\rangle = \tfrac{1}{\sqrt2}(a_m^\dagger b_{-m}^\dagger + a_{-m}^\dagger b_m^\dagger)|\mathrm{vac}\rangle`$ for $`m>0`$) gives

```math
G(x)=\tfrac14\sum_{m\in\mathbb Z}(D_m+w_m)e^{-i\pi m x},\qquad
I(x)=\tfrac18\left[\sum_{m\in\mathbb Z}w_m e^{-2i\pi m x}+(1-w_0)\right].
```

Explicitly, on each diagonal basis state $`|m_a,-m_b\rangle`$ ($`m\in\mathbb Z`$) the operator gives $`\tfrac14 e^{-2i\pi m x}`$, so the **momentum populations** $`w_m`$ alone (an incoherent momentum mixture without $`m,-m`$ coherence) supply the harmonics $`I_{\mathrm{inc}}(x)=\tfrac18\sum_{m\in\mathbb Z}w_m e^{-2i\pi m x}`$. On the off-diagonal coherence $`|-m_a,m_b\rangle\langle m_a,-m_b|`$ ($`m>0`$), the spatial phases cancel ($`\langle -m_a,m_b|a^\dagger(x)b^\dagger(0)b(x)a(0)|m_a,-m_b\rangle = \tfrac14`$), so the **inversion coherences between $`m`$ and $`-m`$** supply the $`x`$-independent offset $`\sum_{m>0}\tfrac14 w_m = (1-w_0)/8`$. Both exact time average and the proposed stationary ensemble yield the same expression, so both correlation errors are zero. Losing exchange coherence lowers $`I(x)`$ uniformly by $`(1-w_0)/8`$ (reducing its spatial average from $`1/8`$ to $`w_0/8`$), which is strictly positive since no nonzero linear combination of the two interacting cosines is constant.

For $`|m|\ge 3`$ both overlaps are bounded by $`2/m^2`$ from the displayed formula, so $`w_m\le8/m^4`$ and $`D_m\le4/m^4`$. Truncating the harmonic sums to $`|m|\le M`$ ($`M\ge2`$) gives uniform error at most $`2/M^3`$ for $`G(x)`$. For $`I(x)`$, because $`w_0=2v`$ is directly measured, keeping the constant term $`(1-w_0)/8`$ **exact** in the truncated predictor $`I_M(x)=\tfrac18[\sum_{|m|\le M}w_m e^{-2i\pi m x}+(1-w_0)]`$ yields uniform truncation error at most $`2/(3M^3)`$ (whereas truncating the underlying ensemble itself to $`|m|\le M`$ would also truncate $`1-w_0=2\sum_{m>0}w_m`$ and double the uniform bound to $`4/(3M^3)`$).

## A second benchmark for any N from 2 through 8, or larger

Take a fixed inversion-even zero-total-momentum N-body seed, for example a uniform condensate, and split it with the same rule. Let $`\sigma_N`$ be its exact stationary response, computed once by energy projection. Allow incoming states that mix or coherently superpose boosts of this seed by $`\pm\pi`$ per particle. These boosts $`U_\pm`$ commute with splitting and add the same $`N\pi^2/2`$ to each post-split energy on the zero-momentum subspace by Galilean invariance. They send it into orthogonal total momentum sectors.

Use the three conserved observables sign of total momentum Z, spatial inversion P and $`-i ZP`$ (zero for the last on zero momentum). On the two boosted copies of an even seed these are exactly the Pauli matrices Z, X, Y. Reconstruct their two-dimensional density matrix $`r`$ by Pauli inversion and predict $`\sum_{ij}r_{ij}U_i\sigma_N U_j^\dagger`$. Inserting the two equal energy shifts into the exact dephasing sum proves equality block by block, including cross terms. Hence both correlation errors are zero for every N in this second family as well. Here the price is an offline stationary state $`\sigma_N`$ for one specified seed. This $`N>2`$ construction does **not** derive $`\sigma_N`$ from the few conserved expectations or evaluate the explicit spatial correlations across general particle numbers and preparations; solving that general $`N>2`$ problem remains open.

## Context and sources

The entanglement-prethermalization mechanism discussed in 1712.08790 motivates keeping reversed rapidities in a degenerate block. The construction uses a restricted preparation family to infer its infinitely many cross-arm Fourier weights from one additional population and reconstruct their coherence from exchange symmetry.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2231) · [arXiv 1712.08790](https://arxiv.org/abs/1712.08790)
