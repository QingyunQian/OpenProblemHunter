# A free endpoint forces the whole chain

Here is a counterexample using the **local** model of Langlett et al., Eq. (3), Fig. 2(b) of [Rainbow Scars](https://arxiv.org/pdf/2107.03416). The model and its rainbow scars are theirs. The point here is an obstruction valid even after completing the scar list arbitrarily.

Take an open chain of $2N$ spins. In Pauli units use the Hamiltonian
$$H=\sum_{i=1}^{2N-1}(8X_iX_{i+1}+6Y_iY_{i+1})+5\sum_{i=1}^{2N-2} Z_i Z_{i+1} Z_{i+2}.$$
This is the figure's spin Hamiltonian times 160. Number mirror pairs from the middle by $j=1,\ldots,N$. Use the product $B$ of Bell states $(|01\rangle+s_j|10\rangle)/\sqrt2$, $s_j=(-1)^{j-1}$. Both $XX$ and $YY$ on each pair have eigenvalue $s_j$, and $ZZ$ has eigenvalue $-1$. Thus every off-center bond acting on $B$ cancels its mirror by transfer of the two Pauli factors to their partners with sign $s_js_{j+1}$. Each triple cancels its distinct mirror with sign $(-1)^3$, even for triples crossing the center. The middle bond gives $HB=14B$. Reversing all signs gives energy $-14$.

Both have infinite-temperature energy density (the Hamiltonian is traceless) but the central $ZZ$ has expectation $-1$ instead of zero. For example, in a window $|E|\le N^{3/4}$ the excluded fraction is $O(N^{-1/2})$ by Pauli orthogonality and the trace second moment, so the window average of this bounded observable also tends to zero. The local violation is exact. I use “otherwise thermalizing” in the usual scar-model sense of the thermal background in Fig. 2(b). The figure is finite-size evidence. I do not use the nonlocal random ensemble of Fig. 2(a) or claim a proof of strong ETH for other eigenvectors.

## Completion-independent obstruction

Let $S$ be **any proper invariant subspace** containing $B$, including the complete designated scar span. Write $K_R(S)$ for the intersection in the question. Take $R\le N$. Every allowed interval containing site 1 lies entirely in the left half. Its reduction in $B$ is maximally mixed since all mirror partners lie outside. The normalized projector on $S$ dominates $|B\rangle\langle B|/\dim S$, so its reduction also has full rank there. Nothing constrains site 1. All remaining interval support conditions act away from that site. Hence the orthogonal projector on $K_R(S)$ is $I_1\otimes Q$ (expand any candidate vector in the site-1 basis).

If $K_R(S)=S$, this projector $P$ commutes with $H$ by Hermiticity. Suppose inductively $P=I_{[1,k]}\otimes Q_k$ with $k<2N$. In $[H,P]=0$ take the Pauli coefficient $X_k$ on the prefix, with identity on all earlier sites. Only the bond across the cut contributes, giving $8[X_{k+1},Q_k]=0$. The $Y_k$ coefficient gives $6[Y_{k+1},Q_k]=0$. Triple terms cannot enter either coefficient. Since $X,Y$ generate the whole one-site matrix algebra, $Q_k=I_{k+1}\otimes Q_{k+1}$. Iteration makes $P$ a scalar, necessarily identity because $B\in S$. This contradicts properness.

Therefore $K_R(S)\supsetneq S$ for every $R\le L/2$. No assumption that just the two displayed eigenstates exhaust the nonthermal spectrum enters the proof. Even a hypothetical extensive enlargement to another proper spectral span fails. Algebraically the conclusion is independent of thermal diagnostics, provided one designates the rainbow scar and leaves any thermal complement at all. The range here is measured in physical chain order. Folding the chain changes locality.

The accompanying integer test checks the two eigenvectors by full basis action and verifies distinct left-half labels for the Schmidt expansion. The all-size claim follows from the argument above.
