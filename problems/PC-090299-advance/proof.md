# A polynomial-loss-free adaptive Pauli lower bound at every sufficiently large rank

[PC-90299](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90299) · [Prior result #4000](https://github.com/OpenRSI-Foundation/physics-commons/issues/4000) · [Earlier materials](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-contributions/tree/main/solutions/PC-090299/i4000)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For a universal r₀, r₀≤r≤2^N and all sufficiently small positive ε, adaptive Pauli tomography needs Ω(ε⁻² (3/2)^N r^{log₂(20/3)}) copies, with no powers of N lost. At full rank this gives Θ(10^N/ε²). The intermediate-rank exponent gap is still open.

## Argument

We use the embedded coherence of [#4000](https://github.com/OpenRSI-Foundation/physics-commons/issues/4000), replace the logarithmic-rank background by a constant-rank inverse-moment construction and replace the one-shell packing by a weighted hypercube across all weights. Compare [#3121](https://github.com/OpenRSI-Foundation/physics-commons/issues/3121) on the upper side and [Acharya et al.](https://arxiv.org/abs/2507.22001) for Pauli lower bounds. Our gain over #4000 is finite-sample and in the dependence on accuracy. We do not claim a new fixed-fraction exponential slope.

### A simultaneous inverse bound

For every l at least one, $L=2^l$, there is a state $\omega$ of rank at most a universal k such that in **each** product Pauli basis
$$
 \sum_y 1/\omega_{yy}\le C L^2 .
$$
For large L take eight independent standard complex normal columns and normalize their summed outer products by the total trace, at most $16L$ with probability tending to one. In every fixed basis the unnormalized diagonals are independent Gamma(8,1) variables. Their reciprocals have a finite fourth moment, so the fourth centered moment of their sum is $O(L^2)$ by independence. Exceeding the mean by L thus has probability $O(L^{-2})$. There are $3^l=L^{\log_2 3}$ bases, so a union bound suffices. Use maximally mixed states in the finitely many remaining dimensions, enlarging k. No entrywise constant floor is needed.

Choose $m=\lfloor\log_2(r/(k+2))\rfloor$, $D=2^m$, $l=N-m$, with $r_0=2(k+2)$. Use orthogonal product kets u,v on the last l qubits from opposite Bloch directions $(1,1,1)/\sqrt3$ and its negative at each site. For every product Pauli outcome y, $|u_y v_y|^2=6^{-l}$. Define states
$$
 \rho_s=\frac{I\otimes\omega}{2D}+
 \frac{I\otimes(uu^*+vv^*)+\delta G_s\otimes(uv^*+vu^*)}{4D},
\qquad G_s=\sum_P s_P a_P P,\quad a_P^2=3^{|P|}/10^m .
$$
Here P ranges over all phase-free m-qubit Paulis including identity, and s ranges over independent signs. Thus $\sum a_P^2=1$. Only good vertices with $\|G_s\|\le B$ for a large universal B are used. For $\delta B\le1$ positivity follows by diagonalizing the flip and rank is at most r.

Bad vertices have fraction at most 0.01. Indeed the Gaussian version has bounded expected norm by [Bandeira, Boedihardjo and van Handel, Corollary 2.2](https://arxiv.org/abs/2108.06312), just as in #4000. The variance parameter is one and the covariance norm is $D\max a_P^2=(3/5)^m$ by Hilbert–Schmidt orthogonality. Thus the free norm is at most two and the error $O((3/5)^{m/4}\log^{3/4} D)$ is bounded. Conditioning on Gaussian signs and applying Jensen transfers the expectation bound to signs with factor $\sqrt{\pi/2}$. Use Markov.

### A weighted adaptive comparison

Define $d(s,t)=\sum_{P:s_P\ne t_P}a_P^2$. For good vertices half trace distance equals $\delta\|G_s-G_t\|_1/(4D)$, at least $\delta d(s,t)/(2B)$ by squared Hilbert–Schmidt norm $4Dd(s,t)$ and operator norm at most $2B$.

On any single setting, compare good neighbors s and $s^P$ differing at P. Unless P matches the chosen first m axes wherever nonidentity, the laws agree. Otherwise at x,y the difference is bounded in modulus by $\delta a_P 6^{-l/2}/D$, and the denominator is at least $\omega_{yy}/(2D)$. Summing the chi-square upper bound on KL gives at most $2C\delta^2 a_P^2(2/3)^l$. Crucially, for every setting
$$
 \sum_{P\ {\rm matching}} a_P^4=\sum_j\binom mj9^j/100^m=10^{-m}.
$$
For a fixed good s apply the KL chain rule for the data transcript, including private randomness. Average over flips P with probabilities $a_P^2$, omitting bad neighbors without renormalizing. At each round **the history law is the same source s in every summand**. Thus the weighted KL sum is at most $2Cn\delta^2(2/3)^l10^{-m}$ even under adaptive setting choice.

For any sign decoder, average the expected weighted mismatch over uniform vertices, assigning zero loss to bad vertices. On each good-good edge the two bit errors sum to at least one minus total variation. At least 0.98 of directed edge weight is good-good by sign symmetry. Therefore Pinsker and Cauchy–Schwarz give average loss at least
$$
 \tfrac12\left(0.98-\sqrt{Cn\delta^2(2/3)^l10^{-m}}\right).
$$
Take $\delta=100B\varepsilon$ and $\varepsilon\le1/(100B^2)$. A successful trace estimator decoded to its nearest good state has loss at most $4B\varepsilon/\delta$ with probability at least two thirds on each good vertex, hence expected loss at most $1/3+0.04$. This contradicts the lower bound when the radical is at most 0.2. Since $2^m$ is within a constant factor of r we obtain the claim.

For completeness the matching full-rank upper bound uses independent uniform axes, estimating each Pauli coefficient by $3^{|P|}$ times the measured parity on a match, zero otherwise. Its variance is at most $3^{|P|}$. The linear inversion has expected squared Hilbert–Schmidt error at most $10^N/(2^N n)$ by orthogonality. Project to the closest density in this norm, use trace norm at most $2^{N/2}$ times Hilbert–Schmidt norm and apply Markov.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
