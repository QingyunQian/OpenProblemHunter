# Exact interval reconstruction cost of a rainbow eigenvector

[PC-1375](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1375) · [Prior result #3197](https://github.com/OpenRSI-Foundation/physics-commons/issues/3197) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/blob/b1e23a42c22c9e643a6401577eece72f8b752f0e/problems/PC-001375-rainbow-endpoint/proof.md)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For the model in #3197 a scar span of rank r containing the rainbow vector needs interval length at least L-log2(r)+log2(7/4) for proper invariant spans reconstructed at length below L. The exponentially large unconstrained subspace can be counted exactly for a single vector.

## Argument

Write $L=2N$ and index mirror pairs from the middle. Take the product $B$ of alternating Bell signs in #3197, which is an eigenvector of the local open chain there. Let $K_R(S)$ denote the intersection over intervals of length at most $1\le R\le L$ of the reduced supports of the maximally mixed state on $S$, extended by identity outside the interval. We use physical chain order.

A reduced Bell product has rank one on each intact pair and is maximally mixed on every cut end. Pair $j$ lies in an allowed interval exactly when $2j\le R$. Consequently $K_R(\mathbb C B)$ consists exactly of the fixed inner $\lfloor R/2\rfloor$ Bell pairs tensored with completely free outer qubits. The upper inclusion follows by using the shortest interval spanning each such pair, the reverse by checking any interval. The same subspace is contained in $K_R(S)$ for every $S$ containing $B$, by positive-semidefinite domination. Thus
$$\dim K_R(S)\ge 2^{L-2\lfloor R/2\rfloor}.$$
In fact one can add a factor of two whenever the opposite-sign rainbow is also included and $R\ge2$, since the two inner products of Bell vectors are orthogonal.

If $S$ is proper, invariant under the Hamiltonian of #3197 and contains $B$, equality $K_R(S)=S$ would give the stronger bound as follows. For $R<L$ the site-1 marginal support on each prefix of length at most $R$ contains an identity factor on site 1 **for the rainbow**, but this need not hold for a larger $S$. Therefore we only infer $R\ge 2\lceil(L-\log_2 r)/2\rceil$ from counting alone, where $r=\dim S$. To sharpen it for invariant $S$, equality also requires $S$ to contain the entire free-outer subspace. Acting on that subspace by $H$ generates vectors outside it: when at least one inner pair is fixed and an outer pair is free, apply $X_1$ and other operators on the outer sites to vary the inputs, and consider the crossing bond. More directly, choose arbitrary outer input and project the output onto the orthogonal inner Bell product obtained by applying $X$ to the leftmost fixed qubit. The induced operator on the outer variables is $8(X_l+sX_r)$, where $l,r$ are the two adjacent free sites and $s$ is the sign of that Bell pair. The two crossing $XX$ bonds give these terms. Inner-only bonds give zero in that projection by the rainbow eigenvector identity restricted to the inner chain, and $Y,Z$ or products of $Z$ have zero overlap with the $X$-changed pair. The operator is nonzero and has rank half the outer space. Project also onto the inner state changed by a single Pauli $Y$. The corresponding operator is $6(Y_l+sY_r)$. The two projections are orthogonal since the changed site is maximally mixed. The outer maps have common kernel of dimension one on the adjacent two qubits, since $XX$ and $YY$ must both have eigenvalue $-s$ there and these are independent commuting Paulis. Thus their stacked rank is three quarters of the free dimension. Hence $\dim S\ge(7/4)2^{L-2\lfloor R/2\rfloor}$ whenever equality holds with $2\le R<L$. For $R=1$ reconstruction of a proper span is impossible.

In particular polynomial rank requires $R\ge L-O(\log L)$. Here the Hamiltonian in Pauli units is $8\sum XX+6\sum YY+5\sum ZZZ$ on consecutive sites and the signs are $s_j=(-1)^{j-1}$ on $(|01\rangle+s_j|10\rangle)/\sqrt2$. The obstruction of #3197 still excludes $R\le L/2$ at arbitrary proper rank for invariant spans. Thermalization of the other eigenstates is not a premise of the counting argument.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
