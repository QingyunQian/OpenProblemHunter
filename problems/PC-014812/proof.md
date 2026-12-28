# A finite-copy Schmidt-rank-two bound for the partially transposed Choi state of the four-dimensional channel

[Zhen Wu, *A Generalized PPT Criterion for Zero Quantum Capacity*, Theorem 3, Eq. (10)](https://arxiv.org/pdf/2612.32229v1#page=8) proves $Q(\mathcal M_p)=0$ for **every fixed** $0<p\le 1/12000$. This settles the unassisted capacity question for the full stated interval. The distinct finite-copy question here is when every partially transposed Choi power through $N$ copies is nonnegative on all Schmidt-rank-at-most-two vectors across the reference–output cut. We give a sufficient interval for this test. No new zero-capacity theorem is claimed.

For even n, substituting the earlier 2^(−n) in place of b_n in Section 2 already suffices for a logarithmic horizon. The odd case follows also by appending one product vector orthogonal to the maximally entangled ray, leaving the tested expectation unchanged, and using the next even bound. Repeating the two-copy block below improves the even margin by (3/2)^(n/2).

[Dür, Cirac, Lewenstein and Bruß, Sec. III.3](https://arxiv.org/pdf/quant-ph/9910022) give the d = 3 case. [Watrous, proof of Lemma 2](https://arxiv.org/pdf/quant-ph/0312123) states (1−2/d)^n for d ≥ 3 and even n and uses spectral perturbation. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9556#issuecomment-8110648446).

The following strengthens the finite-copy conclusion of [arXiv:2612.02372](https://arxiv.org/abs/2612.02372), Supplement S7. I use its states, its sharp two-copy bound (Theorem S12), and its channel interpretation. The changes are a block inequality without squaring the preceding margin and a spectral perturbation estimate without a telescoping factor.

## 1. Supermultiplicativity

Let $K_d=I-\Phi_d$ with $\Phi_d$ the normalized maximally entangled projector. Write $m_n(d,r)$ for the minimum of $K_d^{\otimes n}$ in unit vectors of Schmidt rank at most $r$ across the global Alice–Bob cut. Then
\[
 m_{u+v}(d,r)\ge m_u(d,r)m_v(d,r).
\]
Indeed $K_d$ is a separable **effect** up to normalization. Twirl the product $|0\rangle|1\rangle$ under $U\otimes\bar U$. Its overlap with $\Phi_d$ stays zero, so the isotropic twirl is $K_d/(d^2-1)$ by the scalar and traceless decomposition of matrix conjugation. Thus $K_d^{\otimes u}$ is a positive sum of rank-one product effects across the two labs. Contract a test vector on the first $u$ places against each product bra. Each resulting unnormalized vector on the remaining copies has Schmidt rank at most $r$, so the expectation there is at least $m_v$ times its squared norm. These norms with their weights sum to the expectation of $K_d^{\otimes u}\otimes I$. The reduced state on the first block has Schmidt number at most $r$ (trace the remainder in a product basis). This gives the second factor. The argument never applies the entangling projection as a Kraus operator.

At $d=4,r=2$ use $m_1=1/2$ and $m_2=3/8$. Consequently
\[
 m_n\ge b_n=(3/8)^{\lfloor n/2\rfloor}(1/2)^{n\bmod 2}.
\]
The exponential rate $\lim m_n^{1/n}$ exists by superadditivity of the logarithm and is between $\sqrt{3/8}$ and $3/4$, the latter by the product witness in Theorem S12. More generally any improved finite-block margin can be repeated. This does not assume Conjecture S1.

## 2. Keep the negative eigenspaces orthogonal

Set $A=1/180000$, $R=1/4$, $z=p/29$, $K=K_4$, $\Phi=\Phi_4$. The explicit partial transpose in Lemma S8 reads
\[
 \xi_p^\Gamma=T-z\Phi,\qquad
 T=(1-a-p)\sigma+(A+2p/29)K,\qquad AK\preceq T\preceq RK .
\]
Indeed $\sigma\Phi=0$ and $\|\sigma\|=(\sqrt2-1)/2<0.21$, giving the upper bound throughout $0\le p\le a=1/12000$. The factors have orthogonal supports. On the all-$K$ sector the tensor power is bounded below by $A^n$ times identity there. On its complement a negative eigenvalue requires an odd number $j$ of $\Phi$ factors and has magnitude at most $z^j R^{n-j}\le z R^{n-1}$. Hence on Schmidt-rank-two unit vectors
\[
 \langle(\xi_p^\Gamma)^{\otimes n}\rangle
 \ \ge\ A^n b_n-z R^{n-1}(1-b_n).
\]
There is no factor counting the subsets of positions. The same single number bounds the operator norm of the entire negative part.

For every $N\ge1$, **all** parameters in
\[
 0<p\le \min\!\left\{a,\,
 29 A(A/R)^{N-1}\frac{b_N}{1-b_N}\right\}
\]
therefore give nonnegative expectations for every $n\le N$, since the threshold decreases with $n$. In particular the one-use conclusion holds throughout the requested mixing interval. The sufficient threshold is of order $(\sqrt{3/8}/45000)^N$. Thus at small $p$ one certifies at least
\[
 \frac{\log(1/p)}{\log(45000/\sqrt{3/8})}-O(1)
\]
uses. The logarithmic order already follows from the earlier base as explained above. The improved coefficient is a sufficient guarantee only.

## 3. Why this rules out positive coherent information on the block

For any purified block input the reference-output state $\omega$ is obtained from the normalized Choi power by a filter on the reference (including its normalization). Partial transpose on Bob leaves this filtering relation intact. The Schmidt-rank-two inequality passes to the filtered state by pulling a test vector back. Equivalently it holds for the partial transpose on the reference by full conjugation.

The reduction map on the reference satisfies
\[
 (\mathrm{Tr}X)I-X=\sum_{i<j} L_{ij}X^T L_{ij}^\dagger,\qquad
 L_{ij}=|i\rangle\langle j|-|j\rangle\langle i|.
\]
Each pulled-back vector through $L_{ij}^\dagger\otimes I$ has Schmidt rank at most two. Thus $I_{\rm ref}\otimes\omega_B-\omega\succeq0$. Operator monotonicity of log on the support (or regularization) gives $S(\omega)\ge S(\omega_B)$. This excludes positive coherent information for **every** block input, with zero attained by a pure input.

The sufficient interval for the rank-two test shrinks to zero. The implication above runs from finite-copy block positivity to the absence of positive coherent information on those blocks. It gives no converse implication from zero capacity to block positivity. The fixed-$p$ capacity conclusion on the full interval is already Theorem 3 of Wu, cited above.
