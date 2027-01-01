# PC-91687 · A deterministic polynomial sector cutoff at the field cap with sparse longitudinal defects

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can local fields alone make ground-energy estimation QMA-complete on a uniform antiferromagnetic Heisenberg chain?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091687/)

**Partial result**

Put d_j=4+h_j^z and let b be the Euclidean norm of all transverse field entries together. Under the radius-four cap, sum d_j=O(1/n) and b=O(n^(-2-η)) for any fixed η>0 suffice for deterministic polynomial-time energy estimation at every fixed inverse-polynomial accuracy. At b=O(n^-2) a factorial sector tail gives a quasipolynomial bound.

The unrestricted cap-four QMA-hardness question remains open. The aggregate bounds constrain the inputs and do not cover arbitrary directions or all perturbations in a near-saturation ball.

## Repulsive sectors

Subtract the diagonal energy of the all-up state, so the true ground energy $E$ is nonpositive. Write $k$ for the number of down spins. Change sign on alternating sites to make hops negative. At $h^z=-4$ the sector Hamiltonian is the exterior-power **sum** of the one-body tridiagonal matrix with diagonal 4, endpoint additions 2, and off-diagonal $-2$, plus $4\sum n_jn_{j+1}$. Indeed each unlike bond lowers diagonal energy by two, and moving a particle to an adjacent hole crosses no other particle. For $n=1$ both endpoint additions apply. At the actual longitudinal fields subtract $2\sum d_j n_j$. The cap gives $d_j\ge0$.

Let $T$ be the one-body matrix without endpoint additions. For a normalized vector with zero boundary values telescoping squares and Cauchy–Schwarz give
$$
\|x\|_\infty^2\le2\|\nabla x\|_2=\sqrt{2\langle T\rangle}.
$$
If $\sum d_j\le A/n$, the defect costs at most $\langle T\rangle/2+4A^2/n^2$ by completing the square. This form inequality lifts to the particle sum. The sine eigenvalues $4-4\cos(\pi j/(n+1))\ge8j^2/(n+1)^2$ and repulsion imply a sector lower bound
$$
H_{kk}\ge n^{-2}\left(k^3/3-4A^2 k\right).
$$
In particular an individual inward defect may be of order $1/n$, with no sitewise $1/n^2$ assumption.

## A recursive tail bound

Let $b^2=\sum_j[(h_j^x)^2+(h_j^y)^2]\le B^2 n^{-4-2\eta}$, allowing $\eta=0$. The off-diagonal block $k\to k+1$ has norm at most $b\sqrt{k+1}$. For each output set apply Cauchy–Schwarz to its $k+1$ terms as a sum, then sum squared weighted inputs over possible additions. There are no longer jumps. On the subspace of sectors $\ge m$ absorb every cross term by $2xy\le x^2+y^2$. For $m\ge m_0(A,B)$ the restricted Hamiltonian is bounded below by $m^3/(6n^2)$, choosing $m_0$ so $4A^2 k+2B\sqrt{k+1}\le k^3/6$ thereafter.

Project a normalized ground vector onto that tail with norm $t_m$. Invert the restricted Hamiltonian minus $E$ there. Only the boundary block enters the inhomogeneous term, so
$$
t_m\le 6B n^{-\eta}m^{-5/2} t_{m-1}.
$$
No gap between successive low eigenvalues is used. If $E_{<m}$ is the minimum below the cutoff, the projected ground state and its eigen-equation yield
$$
0\le E_{<m}-E\le b\sqrt m\, t_m/\sqrt{1-t_m^2}
$$
when $t_m<1$. For positive fixed $\eta$, taking $m=m_0+O(1+q/\eta)$ suffices for error below $n^{-q}/4$ for all sufficiently large $n$. For $\eta=0$, the product of the $m^{-5/2}$ factors permits $m=O_q(1+\log n/\log\log n)$. Cutoffs beyond $n$ just retain the full space.

The truncated dimension is at most $(n+1)^m$. Matrix entries remain Gaussian rationals of polynomial bit size, and comparison at a rational midpoint can use exact Hermitian inertia via realification and rational elimination (or principal minors for positive definiteness). This gives the two time bounds including the chosen accuracy for a promised gap at least $n^{-q}$. The noncollinear subclass is nonempty, for example longitudinal offsets $1/n^2$ and transverse components of magnitude at most $n^{-3}$ in varying directions obey the cap for large $n$.

## Prior work on this problem

None

## Sources

[Official statement for PC-91687](https://openrsi.foundation/openrsi-physics/commons/p/PC-091687/)

- [arXiv 2612.40049](https://arxiv.org/abs/2612.40049)
- [arXiv 2612.45598](https://arxiv.org/abs/2612.45598)
