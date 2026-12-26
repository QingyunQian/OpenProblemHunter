# A polynomial list of directions suffices for a gap-dependent entropy promise

Let $n$ be the number of qubits, $\ell$ the number on the specified entropy side $A$, $d=2^\ell$, and $L\ge1$ any polynomially bounded integer. Put $K=\min(d,2^L-1)$ and require that $K$ be polynomially bounded. Define
$$
 B(t)=t+\min(1,t/L)\log_2(d-K)
$$
when $K<d$, and $B(t)=t$ otherwise. Assume the nontrivial range $0\le t<s$, and the usual energy gap and polynomial norm bounds.

**Theorem.** If $s-B(t)$ is at least inverse polynomial, the low-entropy low-energy problem is in QMA(2). The family with this additional promise is QMA(2)-complete for $k\ge5$, already with a constant NO entropy threshold and inverse-polynomial YES entropy. This is a sufficient regime, leaving the general additive-gap question open.

For example one may set $L=\lceil C\log_2(n+1)\rceil$ with any fixed $C>0$. This covers all instances with $s=\Omega(n)$ and $t=O(\log n)$ for appropriate fixed constants and sufficiently large $C$, since $\ell\le n$. It also covers all entropy gaps on a logarithmic-size measured register by using a complete frame.

## Certificate and gap

For any $K$ orthonormal vectors $u_i$ on $A$ let $p_i=\langle u_i|\rho_A|u_i\rangle$ and $q=1-\sum p_i$. Put
$$
 U=H(p_1,\ldots,p_K,q)+q\log_2(d-K).
$$
Omit the last term at $K=d$. Completing the basis and dephasing can only increase entropy, and distributing the last mass uniformly maximizes the resulting Shannon entropy. Thus $U\ge S(\rho_A)$ for **every** frame, with no claim from the prover about ordering, eigenvectors or degeneracies.

For the top $K$ eigenvectors the unlisted eigenvalues are at most $1/(K+1)$ when $K<d$. Thus $qL\le S(\rho_A)$, and aggregating the unlisted symbols can only lower their Shannon contribution. This proves $U\le B(t)$ for a YES witness. It avoids the need to estimate entropy to small additive error throughout the spectrum.

## Polynomially many independent messages

Use QMA(poly) and then [Harrow and Montanaro, Theorem 9](https://arxiv.org/abs/1001.0017). The following details specify why untrusted copies cannot defeat the frame test. Put $h=\min(1,s-B(t),b-a)$, and $C_H=\max(1,\sum_i\|h_i\|)$, or any polynomial upper bound. Use inverse-polynomial $\delta$ so small that
$$
 1000 (K+1)^2(\ell+1)(C_H+1)\sqrt{\delta}<h .
$$

The proof contains one reference each for the joint pure state and for each frame vector, plus separate copies for the tests below. All registers here are supplied by separate provers. For optimal acceptance the messages can be taken pure by multilinearity. Use one of three branches with equal probability.

1. Pick a nonreference copy uniformly and SWAP-test against its reference, accepting on the symmetric outcome.
2. Pick a distinct reference frame pair uniformly and accept on the **antisymmetric** outcome (accept with probability $1/2$ if there is no pair). The maximum is $1/2$ and the loss for overlap $z$ is $|z|^2/2$.
3. Use the copies alone to estimate energy on the joint register to $h/10$, and each $p_i$ by SWAP on $A$ and a frame copy to $\delta$. Use fresh disjoint messages on each repetition. The expected SWAP value is the desired overlap probability. Local term sampling, or Pauli expansion at fixed locality, has polynomial range. Use sufficiently many repetitions to make the total failure probability $\zeta$ small as specified below. Replace the measured vector of probabilities by a nearest vector in $\ell_1$ satisfying nonnegativity and sum at most one (sum one for a full frame). This is a polynomial-size linear program. Accept for energy and $U$ below the midpoints of the promised intervals $[a,b]$ and $[B(t),s]$, with arithmetic accuracy $h/100$.

Here is an explicit robustness argument. If a copy is at phase-aligned vector distance more than $\delta^2$ from its reference, branch 1 loses at least $\delta^4/(4N_c)$ from its upper bound, where $N_c$ is the number of copies. If any frame pair has overlap greater than $\delta$, branch 2 loses at least $\delta^2/(2K^2)$. Otherwise the frame matrix $F$ satisfies $\|F^*F-I\|\le K\delta$ and $F(F^*F)^{-1/2}$ gives an orthonormal frame at operator distance at most $2K\delta$, by singular values. For each SWAP test the expectation differs from the ideal reference and corrected frame value by at most $4\delta^2+4K\delta$. The energy bias is at most $2C_H\delta^2$. Concentration applies to independent bounded variables even when their means differ. Except with probability $\zeta$, the total $\ell_1$ error of the measured first $K$ probabilities is at most $9K^2\delta$. Nearest-point correction at most doubles that bound, and adjoining the tail doubles it at most once more. The implied full probability vector with uniform tail has the same resulting distance. At total variation $v\le18K^2\delta$, coupling the common mass gives entropy error at most $h_2(v)+v\ell\le 3\sqrt v+v\ell<h/10$. Hence on NO, branch 3 rejects with probability at least $1-\zeta$ in this remaining case.

On YES the first two branches reach both ceilings and the third accepts except with probability $\zeta$. We can take $\zeta$ smaller than one tenth of both inverse-polynomial losses above. To remove any circularity, increase the confidence exponent $j$ for $\zeta=2^{-j}$ until the inequalities hold. Hoeffding repetitions cost only linear growth in $j$ for fixed precisions. This gives an inverse-polynomial acceptance gap below the ceiling $5/6$. The product-test theorem now applies. No postselection or entanglement between the copy registers has been assumed.

## Matching hardness inside the sufficient regime

Here are details to control the qubit count even if clock overhead is large. Start from a two-message verifier with exponentially small errors and $T$ gates, padded to dominate the workspace. Take $T$ large. Use a unary history with amplitude 1 at time zero and $\alpha=T^{-5}$ at every later time. Assign the first message to $A$ and everything else to $B$. Use the legal clock penalty for 01, input-bit penalties at zero and rejection at $T$. The propagation energy on legal amplitudes is
$$
 \frac{\|v_1-\alpha U_1v_0\|^2}{1+\alpha^2}
 +\frac12\sum_{j=2}^T\|v_j-U_jv_{j-1}\|^2 .
$$
These are projectors on the weighted difference between patterns 100 and 110 with fixed end bits 1 and 0 and at most two gate qubits. They preserve the legal clock subspace and are positive elsewhere. Take $b=\alpha^2/(10^3T)$, $a=b/10$, $s=1/4$, $t=T^{-3}$. The honest history has energy at most $\alpha^2$ times the verifier error, below $a$. Its squared product overlap is at least $1/(1+T\alpha^2)$, so its marginal entropy is at most $h_2(T^{-9})+T^{-9}\ell<t$. Since $\ell\le T$, $s-B(t)$ is bounded below by a positive constant, already for $L=1$.

For a pure vector of energy below $b$, illegal mass and bad initial ancilla mass are each bounded by $b$. Telescoping the propagation equations bounds every later amplitude's distance from $\alpha U_j\cdots U_1v_0$ by $\sqrt{2Tb}<0.045\alpha$. Thus mass away from time zero is at most $b+T(1.045\alpha)^2<0.018$. Rejection at $T$ implies that the accepting component of the evolution of $v_0$ has norm above $0.91$. If entropy were below $1/4$, the largest Schmidt probability would exceed $2^{-1/4}$ by the min-entropy bound. There would be a product at vector distance at most $\sqrt{2-2\cdot2^{-1/8}}<0.41$. Projecting this product onto legal zero time and correct ancillas yields a subnormalized product of the two original messages within $0.41+\sqrt b$ of $v_0$. Its normalized version violates verifier soundness. Finally a mixed low-energy, low-entropy counterexample would imply a pure one. Minimize the concave marginal entropy over states with the same energy. Its minimum occurs at an extreme point, necessarily pure since on rank at least two there is a nonzero supported Hermitian variation preserving trace and energy in both signs. This accounts for the mixed-state NO quantifier. Negligible rounding of gate entries is absorbed by the strict margins.

This hardness argument uses a weighted initial clock as in the companion near-product analysis PC-13549. It is included to place hardness within the new sufficient condition. The general hardness of LELES itself was already proved in [section 6 of the source paper](https://arxiv.org/abs/2510.06796).
