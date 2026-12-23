# An exact multimode region and an excess-port bound for entanglement of purification

[PC-90630](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90630)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For a finite-energy Gaussian input split passively with vacuum, let K be its transfer to B. If K* K is at most I/2, both purification optima equal S(B), even for correlated inputs and unequal splitting ratios. Outside this region the gap is at most the entropy of an explicit discarded port. Arbitrary mixed Gaussian marginals remain open.

## Argument

We use bits. We first give a sufficient condition on an arbitrary finite-mode Gaussian marginal. Purify it to ABE by a finite Gaussian purification (thermal-mode purification and undoing the normal-mode change). Suppose that BE admits a two-copy extension on B, i.e. a state of $B_1 B_2 E$ with both $B_i E$ marginals equal to BE. In particular it suffices to produce the second B by a channel on A in the chosen purification.

Any competing purification results from an isometry on the support of E into the new purifying factors $A'B'$ by the Schmidt decomposition. Apply that isometry to the extension and discard $A'$. Weak monotonicity gives
$$
2[S(BB')-S(B)]=S(B'|B_1)+S(B'|B_2)\ge0 .
$$
Indeed, purify the extension after discarding and use strong subadditivity to condition on the remaining purifier as well as $B_2$ in the second term, obtaining the negative of the first term. An infinite objective is harmless. Otherwise $S(B')$ is finite by the entropy triangle inequality and finite $S(B)$, so all these entropies are finite. Assigning the original E to Alice attains the bound with a Gaussian purification. The same proof applies to products with a common choice of side. The extension criterion is a direct use of standard entropy inequalities. We focus on its channel consequences.

## Independent port ratios with correlated signal

Send an arbitrary jointly Gaussian signal and independent vacuum modes through a passive unitary, retaining all outputs in A and B. If H and K are the signal blocks going to A and B then $H^*H+K^*K=I$. For $K^*K\le I/2$ the map $Hv\mapsto Kv$ is a well-defined contraction, extended by zero on the orthogonal complement. Implement it with vacuum by singular value decomposition and beam splitters. This simulates the B channel on A including correlations with E. Indeed the coefficient on the signal is K and the vacuum contribution to the Weyl characteristic function at argument u is determined by $\|u\|^2-\|K^*u\|^2$ alone. Applying the map on A while keeping the first B gives the required extension.

More generally diagonalize the signal basis to have squared singular values $t_j$ for K. Orthogonality of the columns of H and of K separately gives local output bases of independent splitters with these ratios, allowing zero columns and vacuum padding. Keep from B only $B_0$ with effective ratios $s_j=\min(t_j,1-t_j)$ by local attenuation $s_j/t_j$ (zero for a zero port). Call the discarded port F. Now $B_0$ can be simulated from A even with F included in the reference. Thus
$$
 S(B_0)\le E_P(A:B)\le E_P^G(A:B)\le S(B),\qquad
 S(B)-S(B_0)\le S(F)\le\sum_j g((2t_j-1)_+ N_j).
$$
For the first inequality, place F with Bob's ancillary system in every original purification after the local splitting. For the last two use the entropy triangle inequality, subadditivity and maximal entropy at fixed photon number. Here $g(x)=(1+x)\log_2(1+x)-x\log_2 x$ by continuity, and $N_j$ are input means in the diagonalizing basis. One can also interchange A and B and take the stronger bounds. The entropy bound is continuous at the boundary and charges only excessive transmission.

For example one split thermal mode of mean N has exact value $g(\min(t,1-t)N)$ at every split including unequal ones, although the input mixedness can be arbitrarily large. Products of such modes with the same smaller side also have additive values. There is no assumption of a Gaussian competitor in the lower bound. See [Windt et al.](https://arxiv.org/abs/2009.11884) for the general optimization and [the original definition](https://arxiv.org/abs/quant-ph/0202044). The ancillary-count question [#5307](https://github.com/OpenRSI-Foundation/physics-commons/issues/5307) is distinct.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
