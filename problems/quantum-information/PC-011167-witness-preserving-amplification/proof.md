# A single-register amplification theorem for weak quantum PCP

**PC-011167 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

Write $H=m^{-1}\sum_{i=1}^m h_i$ with $0\le h_i\le I$ arbitrary, each on at most $k$ qubits of a common $n$-qubit register. Let $0\le a<b\le1$, $\Delta=b-a$. We use succinct term descriptions by polynomial-size arithmetic formulas on local effects, or, for efficiently measurable effects, by quantum measurement circuits. There is a deterministic transformation with these properties:

* The output is an average of $O((m+b/\Delta^2)^2)$ positive contractions on **the same $n$ qubits**, each on at most $O(k b/\Delta^2)$ qubits.
* If $E_0(H)\le a$, the same ground state has output energy at most $1/3$. If $E_0(H)\ge b$, **every** state has output energy at least $2/3$.
* The classical construction takes time polynomial in $n,m,1/\Delta$ and the input description length. No commuting-layer, bounded-degree, projectivity or small YES-energy assumption is required. With $a\le c b$ for fixed $c<1$, the locality bound improves to $O(k/b)$.

In particular, for circuit-described positive contractions the QMA-hardness question with polylogarithmic locality and an inverse-polylogarithmic gap is equivalent to the one with polylogarithmic locality and a constant gap. The implication to constant gap is the result here. This does **not** produce the starting weak PCP from a general QMA verifier. Beginning with an inverse-polynomial gap can incur polynomial locality.

## An operator tail estimate

Let $X$ be a real-valued measurement with finite outcome set in $[0,1]$, realized by an isometry $V$ and a diagonal observable, also written $X$, on the larger space. Suppose
$$
M=V^\dagger XV,\qquad V^\dagger X^2 V-M^2\le \nu M.
$$
Let $P$ be the outcome projector for values at most $c$. If $M\ge dI$ with $d>c\ge0$, then
$$
\|V^\dagger P V\|\le \frac{\nu d}{\nu d+(d-c)^2}. \tag{1}
$$

To prove this take a unit top eigenvector $v$ of $V^\dagger P V$ with eigenvalue $\lambda$ and put $x=\langle v,Mv\rangle$. The residual $D=XV-VM$ satisfies $V^\dagger D=0$ and $D^\dagger D\le\nu M$. Then
$$
\lambda(x-c)\le
\langle P Vv,V Mv-XVv\rangle
\le\sqrt{\lambda-\lambda^2}\sqrt{\nu x}.
$$
The first inequality uses $PX\le cP$. In the second, only the part of $PVv$ perpendicular to $\operatorname{ran}V$ contributes, and its squared norm is $\lambda-\lambda^2$. For $\lambda>0$ square and divide. The function $(x-c)^2/x$ increases for $x>c$, proving (1). The zero case is immediate. The choice of eigenvector of the **tail effect** is important, since the scalar variance in a general state would also include its variance in $M$.

For the other direction, on an eigenvector of $M$ of eigenvalue $x<c$, the probability of an outcome greater than $c$ is at most $\nu x/(\nu x+(c-x)^2)$. Indeed the scalar variance is at most $\nu x$. Apply Cauchy–Schwarz to the covariance of the outcome and its upper-tail indicator, whose mean is that probability.

## Construction by two levels of sampling

Choose $t$ the smallest power of two at least $32b/\Delta^2$. Find a prime $p$ between $\max(m,t)$ and twice that number, by search and trial division. Form a table of size $p$ repeating the full list of terms $\lfloor p/m\rfloor$ times, filling unused entries with zero. Its mean is $M=sH$ with $s=m\lfloor p/m\rfloor/p\ge1/2$.

For each pair $\omega=(u,v)\in\mathbb F_p^2$ let
$$
Y_\omega=\frac1t\sum_{j=0}^{t-1} h^{\rm table}_{uj+v}.
$$
The $t$ table indices are pairwise independent and uniform when $\omega$ is uniform. With $\mathbb E$ denoting this average,
$$
\mathbb E Y_\omega=M,\qquad
\mathbb E Y_\omega^2
=\frac1t\mathbb E_i (h_i^{\rm table})^2+
(1-1/t)M^2
\le M^2+M/t.
$$
This uses ordered products. Matrix multiplication distributes over the independent sums even for noncommuting terms.

At fixed $\omega$ use the polynomial measurement
$$
G_{\omega,j}=\binom tj Y_\omega^j(I-Y_\omega)^{t-j},
\qquad j=0,\ldots,t.
$$
It is positive and sums to $I$ by scalar functional calculus. Set $c=s(a+b)/2$. The output term is $g_\omega=\sum_{j/t>c}G_{\omega,j}$, and the output Hamiltonian is $p^{-2}\sum_\omega g_\omega$. The support of $g_\omega$ is within the union of the sampled supports.

The combined measurement reports $X=j/t$ with effects $p^{-2}G_{\omega,j}$. An explicit dilation maps $\psi$ to the direct sum of $p^{-1}\sqrt{G_{\omega,j}}\psi$. The binomial first moment is $M$ and its second moment is
$$
(1-1/t)\mathbb E Y_\omega^2+M/t\le M^2+2M/t.
$$
Apply (1) with $\nu=2/t$ and $d=sb$. In NO the low-tail probability is at most
$$
\frac1{1+t s\Delta^2/(8b)}\le\frac13.
$$
In YES the ground eigenvalue of $M$ is $x\le sa$, so $c-x\ge s\Delta/2$ and $\nu x\le2sb/t$. The upper-tail estimate gives the same $1/3$ bound for the output energy. If $x=0$, the output energy is exactly zero.

## Efficient descriptions and measurement

Arithmetic formulas for $g_\omega$ are polynomial size even if all displayed powers are expanded as repeated matrix multiplications, leaving sums as sums. For circuit-described effects one can implement the measurement by the in-place two-projection method of [Marriott and Watrous](https://arxiv.org/abs/cs/0506068). The details matter since independently measuring input effects on the same disturbed state would not justify a binomial law.

Include fresh work qubits in the measuring apparatus. Let $P$ project onto their initial zero state. Purify the uniform choice among the $t$ sampled positions, perform the corresponding input test coherently, and pull the acceptance projection back through this circuit to obtain $Q$. Then $PQP$ on the initial subspace represents $Y_\omega$. Alternate the projective measurements $Q,P,Q,P,\ldots$ for $t$ steps, counting agreements of consecutive bits with initial bit one.

Indeed if $u\in\operatorname{ran}P$ is an eigenvector of $PQP$ of eigenvalue $y\in(0,1)$, the span of $u$ and $(Qu-yu)/\sqrt{y(1-y)}$ is invariant for both projections. On this plane they are rank-one and the squared overlap of their ranges is $y$. At every step the probability of agreement conditional on the past is $y$. The endpoint eigenvalues give deterministic bits of agreement. The planes for an orthonormal eigenbasis are mutually orthogonal, so the count has precisely the effects $G_{\omega,j}$ also on superpositions. The apparatus introduces no additional witness qubits.

The circuit size is polynomial in $t$ and the input test sizes, using controlled circuits and their inverses. This statement uses coherent descriptions with ancillas, as obtained by purifying ordinary polynomial-size testers. If compiling to a gate set requires approximation, choose operator-norm error of each implemented output effect below $1/24$ by inverse-polynomial precision per gate and telescoping. The resulting thresholds can be relaxed to $3/8$ and $5/8$. The guarantee uses succinct local descriptions. It does not require printing a dense $2^{kt}$-by-$2^{kt}$ array.
