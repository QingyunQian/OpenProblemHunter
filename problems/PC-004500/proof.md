# Strict third-moment acceleration on every cycle for six local dimensions

Consider the random-edge rule at $k=3$. For each $d=3,4,5,6,7,8$, respectively, set
\[
 r=10^{-6}(3000,1000,300,100,60,35)_d
\]
in the order given. There exists one fixed oriented two-site unitary depending only on $d$ such that for **every** $n\ge3$
\[
  1-\rho_u(n)\ \ge\ (1+r/2)(1-\rho_{\rm Haar}(n)).
\]
Here the radius excludes the global invariant space. There is no extra random choice of inverse or swap. This extends the random-edge example in the question beyond qubits. I give the finite certificate first and then the uniform chain argument, including the local noninvariant sectors.

## The gates and the local inequality

Each [gate record](gates.json) contains $d$, numerator and denominator of $r$, an integer scale $L$ and integer arrays $A,B$. The gate is exactly the unitary polar factor $U=V(V^*V)^{-1/2}$ for $V=(A+iB)/L$, with rows and columns in lexicographic two-site order. No precision convention for floating angles is required.

In Hilbert-Schmidt operator space let $R$ be the product of the two single-site third-moment Haar projectors, $P$ the two-site Haar projector and $Q=R-P$. The independently dressed moment is $M=R\,\mathrm{Ad}_{U^{\otimes3}}R$. I certify
\[
 M=P-rQ+E,\quad E=QEQ,\qquad \|E\|< r/2 .
\]
Indeed $P$ is fixed on both sides by each unitary. The following details specify how to verify the norm, including the Gram correction.

1. The six permutation operators at each site are independent by acting on a tuple of three distinct indices. They span the invariant space by Schur-Weyl duality. Their Gram matrix is $G_0(s,t)=d^{\#\mathrm{cycles}(s^{-1}t)}$. Its eigenvalues are $d(d+1)(d+2), d(d-1)(d-2), d(d^2-1)$ with multiplicities 1,1,4 by the trivial, sign and standard sectors. Put $G=G_0\otimes G_0$. The equal-permutation columns $W=G[:,0,7,14,21,28,35]$ (selecting those six columns) give the matrix of inner products of $P$ as $P_b=W(G_{\rm eq})^{-1}W^t$ where $G_{\rm eq}$ is the corresponding principal minor.
2. Compute $T_{st,uv}=\operatorname{Tr}[(P_s\otimes P_t)^\dagger V^{\otimes3}(P_u\otimes P_v)(V^\dagger)^{\otimes3}]$ in regrouped copy order. The verifier contracts three copies of the integer array with three conjugates, pairing their four legs by the four permutations. Using permutations as coordinate reorderings or their inverses just relabels the entire basis. Exchanging the two sides conjugates the scalar, harmless for distance to a real target. Independent relabeling of the three identical copies on each side reduces 1296 contractions to 49. All repeated indices occur exactly twice. Tensor products and sums use arbitrary-precision Gaussian integer arithmetic.
3. Let $D=\|T-[(1+r)P_b-rG]\|_F^2$. The orthonormal matrix has an inverse Gram square root on each side. Hence its error is bounded by $\sqrt D/[d(d-1)(d-2)]^2$. [The certificate](verify.py) checks the square against $(r/3)^2$ using rational arithmetic.
4. An integer square-root bound gives $\delta\ge\|V^\dagger V-I\|_F$ with $\delta<10^{-8}$. Every singular value is within $\delta$ of one, so $V$ is invertible and $\|U-V\|\le\delta$. Telescoping the six tensor factors after vectorization costs at most $6\delta(1+\delta)^5<7\delta<r/6$. Compression cannot increase it. Together these yield the asserted estimate.

## The chain

Write $g=1-\rho_{\rm Haar}$. The random Haar update is positive semidefinite. Its fixed vectors are the simultaneous edge invariants, exactly the global Haar space because two-site unitaries on a connected chain generate the full unitary group (swaps route arbitrary two-site gates). Thus $g>0$.

We need a small explicit upper bound on $g$. Take the normalized copy-swap at one site and identity elsewhere at moment two, adjoining the identity on the third replica. Global Haar projection is just the second-moment twirl tensored with that identity. The overlaps with normalized global identity and global swap are $1/d$ and $d^{1-n}$, their mutual overlap is $d^{-n}$. The squared norm left after projection off them is
\[
 (1-d^{-2})(1-d^{-2(n-1)})/(1-d^{-2n}).
\]
Only the two adjacent edges contribute to the loss, each $1-2/(d^2+1)$ by the same two-vector projection on that edge. The resulting Rayleigh bound gives
\[
 g\le {2\over n}\frac{d^2}{d^2+1}
 \frac{1-d^{-2n}}{1-d^{-2(n-1)}}\le {2\over n}\left(1-\frac{d^2}{(d^2+1)^2}\right).
\]
The last factor takes its largest value over chain lengths at $n=3$. For all six records $(1+r/2)g\le2/n$.

Each one-site invariant projector commutes with every update. In a joint sector with at least one inactive site its two incident updates vanish and every other update is contractive. The radius is at most $1-2/n$. On the all-active sector take any unit eigenvector orthogonal to the global invariants. With $t=n^{-1}\sum_e\langle Q_e\rangle$ we have $g\le t\le1$. Its eigenvalue satisfies
\[
 |\lambda|\le|1-(1+r)t|+(r/2)t.
\]
This follows from $E_e=Q_eE_e Q_e$ and needs no normality. For nonnegative interior of the absolute value this is at most $1-(1+r/2)g$. Otherwise it is at most $3r/2<1/3\le1-(1+r/2)g$. This completes the proof.

The numerical search used a skew-Hermitian Cayley parametrization and minimized the squared Frobenius distance after local orthonormalization. Its convergence is immaterial to verification. The argument does not extend the single-edge order through tensor products of disjoint edge updates, and makes no claim for brick walls, other dimensions or higher moments.
