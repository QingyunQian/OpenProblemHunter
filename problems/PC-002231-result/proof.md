# Three conserved expectations reconstruct both split-gas correlations in a two-rapidity benchmark

Develop and test a few-parameter stationary ensemble on a specified coherent-splitting family. The continuum calculation treats two particles with arbitrary complex mixing, with a separate symmetry-family extension to larger N.

Two population measurements and one nonlocal exchange observable give zero analytical error on both correlation functions in the benchmark. Discarding inversion coherences instead loses a strictly positive Fourier component. A uniform tail bound quantifies truncation.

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

Writing $`G(x)=\langle a^\dagger(x)a(0)\rangle`$ and $`I(x)=\langle a^\dagger(x)b^\dagger(0)b(x)a(0)\rangle`$, direct contraction gives

```math
G(x)=\tfrac14\sum_{m\in\mathbb Z}(D_m+w_m)e^{-i\pi m x},\qquad I(x)=\tfrac18\sum_{m\in\mathbb Z}w_m e^{-2i\pi m x}.
```

For I, the matrix element between opposite relative momenta in the cross sector supplies the harmonic, whereas an incoherent momentum mixture retains only a constant $`1/8`$. Thus both errors are exactly zero for the proposed ensemble. Losing exchange coherence changes I by $`(1-w_0)/8`$ in its spatial average, strictly positive since no nonzero linear combination of the two interacting cosines is constant. For $`|m|\ge 3`$ both overlaps are bounded by $`2/m^2`$ from the displayed formula. Thus $`w_m\le8/m^4`$, $`D_m\le4/m^4`$. Truncation to $`|m|\le M`$, $`M\ge2`$, gives uniform errors at most $`2/M^3`$ and $`2/(3M^3)`$ respectively.

## A second benchmark for any N from 2 through 8, or larger

Take a fixed inversion-even zero-total-momentum N-body seed, for example a uniform condensate, and split it with the same rule. Let $`\sigma_N`$ be its exact stationary response, computed once by energy projection. Allow incoming states that mix or coherently superpose boosts of this seed by $`\pm\pi`$ per particle. These boosts $`U_\pm`$ commute with splitting and add the same $`N\pi^2/2`$ to each post-split energy on the zero-momentum subspace by Galilean invariance. They send it into orthogonal total momentum sectors.

Use the three conserved observables sign of total momentum Z, spatial inversion P and $`-i ZP`$ (zero for the last on zero momentum). On the two boosted copies of an even seed these are exactly the Pauli matrices Z, X, Y. Reconstruct their two-dimensional density matrix $`r`$ by Pauli inversion and predict $`\sum_{ij}r_{ij}U_i\sigma_N U_j^\dagger`$. Inserting the two equal energy shifts into the exact dephasing sum proves equality block by block, including cross terms. Hence both correlation errors are zero for every N in this second family as well. Here the price is an offline response function for one specified seed. No additional state-dependent information is needed.

## Context and sources

The entanglement-prethermalization mechanism discussed in 1712.08790 motivates keeping reversed rapidities in a degenerate block. The construction uses a restricted preparation family to infer its infinitely many cross-arm Fourier weights from one additional population and reconstruct their coherence from exchange symmetry.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2231) · [arXiv 1712.08790](https://arxiv.org/abs/1712.08790)
