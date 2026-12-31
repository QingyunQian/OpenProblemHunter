# PC-8724 · Exact unassisted capacity for independent X and Z errors through 2.8 percent on each axis

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unassisted quantum capacity of the equal-rate XZ Pauli channel](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/)

**Partial result**

For every 0 < p ≤ 7/250 the unassisted capacity is exactly 1 − 2 h₂(p) bits per use. More generally, for unequal independent error probabilities pₓ,p_z ≤ 7/250 the exact answer is 1 − h₂(pₓ) − h₂(p_z). The coherent information is additive on arbitrary finite products of channels from the rectangle. The proof uses a directional quadratic comparison and a rational inequality on a two-dimensional simplex.

Appendix A of Bhalerao et al. [1] proves the hashing rate at total Pauli error at most 0.0444 and in a region near dephasing. The new independent-error rectangle reaches total error 0.055216 at its corner. The proof uses their weighted criterion with a new two-variable rational certificate. The earlier #3258 and #3299 concern high-noise constructions and a one-use calculation. Ahmed et al. [4] determine the positivity threshold.

All entropies in this solution use bits. Write $C_{x,z}$ for the channel with independent $X$ and $Z$ errors of respective probabilities $x,z$. Its Pauli law is
$$
 q_I=(1-x)(1-z),\quad q_X=x(1-z),\quad q_Z=(1-x)z,\quad q_Y=xz .
$$
The probability of a simultaneous flip matters throughout.

**Theorem.** For $0\le x,z\le7/250$,
$$
 \boxed{Q(C_{x,z})=1-h_2(x)-h_2(z)} .
$$
In particular $Q(C_p)=1-2h_2(p)$ in the question for $0<p\le0.028$. More strongly, on any finite product of channels from this rectangle, even with different error probabilities at different sites, the maximum coherent information equals the sum of the displayed single-site rates.

Ahmed et al. [4] established positivity up to the known antidegradable boundary for the equal-rate family. We address the rate itself. The single-use optimization and constructions in [2] do not supply an all-block converse in this interval. The universal criterion of [1, Theorem 2] applies when single-use coherent information is at least $1-1/48$ bits for a qubit input. The value above at the endpoint is far below that cutoff. The closest previous result is **Appendix A of [1]**, which already supplies the unequal-Pauli quadratic criterion and proves the exact rate whenever the total Pauli error is at most $.0444$, as well as under a separate near-dephasing condition. On the equal-rate line the first range ends at $1-\sqrt{1-.0444}$. At our corner $x=z=.028$ the total error is $2(.028)-(.028)^2=.055216$, and the sum of even the two smallest nonidentity probabilities is $.028>1/1100$, excluding the second condition as well. The thermal-channel result [5] at bath population $1/2$ corresponds to equal rates with $4p(1-p)\le1/16$ after a change of axes. The new step is a uniform choice of two weights and a quadratic simplex certificate for the entire independent-error rectangle. We include the tensor and transfer arguments for clarity.

## 1. The two quadratic forms

For nonnegative weights $a=(a_X,a_Z,a_Y)$ define on one qubit
$$
 F_a(T)=(\operatorname{Tr}T)^2+\sum_{i=X,Z,Y}a_i(\operatorname{Tr}P_i T)^2
$$
where $P_i$ are the corresponding Pauli matrices. For a product of such forms use the sum of squared Pauli-string traces with the product of the single-site weights, assigning weight one to identity. Denote this form by $F_{\otimes a}$. Write $V|u\rangle=\sum_j\sqrt{q_j}P_j|u\rangle|j\rangle$ and $E$ for the corresponding complementary channel. Use $\gamma=\operatorname{diag}q$ on its support.

As in [1, (A6)–(A7)], for Hermitian $T$,
$$
 \|\gamma^{-1/4} E(T)\gamma^{-1/4}\|_{\rm HS}^2=F_a(T),\qquad
 a_i=\sum_j\sqrt{q_j q_{j+i}}, \tag{1}
$$
where Pauli labels add modulo phase. This follows by taking squared moduli of the matrix entries, since $P_{j+i} P_j$ is $P_i$ up to a unit phase. The product form holds on arbitrary Hermitian inputs to a string of channels by the same entrywise calculation. Independence gives
$$
 a_X=2\sqrt{x(1-x)},\qquad
 a_Z=2\sqrt{z(1-z)},\qquad a_Y=a_X a_Z .
$$
The three Bloch multipliers of the receiver in the same order are
$$
 s_X=1-2z,\quad s_Z=1-2x,\quad s_Y=s_X s_Z .
$$
For our entire rectangle
$$
 (a_X,a_Z,a_Y)\le(.33,.33,.109),\qquad
 (s_X,s_Z,s_Y)\ge(.944,.944,.891136).
$$
All decimals are exact rationals. For example $4(.028)(.972)=.108864<.33^2$. In particular the sum of the three weights is below one.

We will compare with the receiver weights
$$
 b_X=b_Z=.425,\qquad b_Y=.15.
$$
They sum to one. Using one common value $1/3$ instead would waste weight on the double-flip direction.

## 2. Local comparison on every positive extension

For any $\omega\succeq0$ on receiver and environment, write $\nu=V^*\omega V$, $\beta=\operatorname{Tr}_E\omega$. We show
$$
 F_a(\nu)\le F_b(\beta). \tag{2}
$$
If $\nu=0$ this is immediate. Otherwise rescale both sides to $\operatorname{Tr}\nu=1$ and write $r_i=\operatorname{Tr}P_i\nu$, so $\sum r_i^2\le1$. Define
$$
 t_X=t_Z=.33,\quad t_Y=.12,\qquad M=I+\sum_i t_i r_i P_i .
$$
This is positive definite. The compression inequality of [1, Lemma 8] gives
$$
 \operatorname{Tr}\beta M
 \ge \operatorname{Tr}\nu\,[V^*(M^{-1}\otimes I)V]^{-1}
 =\frac{(1-\sum_i t_i^2 r_i^2)(1+\sum_i s_i t_i r_i^2)}
 {1-\sum_i s_i^2 t_i^2 r_i^2}. \tag{3}
$$
Indeed $T^{-1/2}V(V^*T^{-1}V)^{-1}V^*T^{-1/2}$ is a projection for $T=M\otimes I$. The equality uses the qubit inverse formula twice and $V^*(P_i\otimes I)V=s_iP_i$. By weighted Cauchy–Schwarz,
$$
 (\operatorname{Tr}\beta M)^2\le
 F_b(\beta)\left(1+\sum_i t_i^2r_i^2/b_i\right).
$$

Put $y_1=r_X^2+r_Z^2$, $y_2=r_Y^2$ and $y_0=1-y_1-y_2$. Use the following pairs
$$
 d=(.1089,.0144),\qquad v=(.3115,.1068),\qquad c=(.2932,.1025),
 \quad w_i=v_i^2\quad(i=1,2).
$$
Here $d$ holds $t_i^2$ by group, $v$ bounds $s_i t_i$ from below and $c$ bounds $(a_i+t_i^2/b_i)/2$ from above. Thus (3) is at least
$$
 \frac{(1-d\cdot y)(1+v\cdot y)}{1-w\cdot y},
$$
where dot products use the last two coordinates. The geometric mean of $F_a(\nu)$ and $1+\sum_i t_i^2r_i^2/b_i$ is at most their arithmetic mean, hence at most $1+c\cdot y$. Consequently it suffices to check
$$
 (1-d\cdot y)(1+v\cdot y)-(1-w\cdot y)(1+c\cdot y)\ge0 . \tag{4}
$$
For a short rational check set $f_i=v_i-d_i+w_i-c_i$. Homogenize using $y_0+y_1+y_2=1$. The coefficients of $y_0y_i$ are $f_i$, those of $y_i^2$ are $f_i+w_ic_i-d_iv_i$, and the coefficient of $y_1 y_2$ is
$$
 f_1+f_2+w_1 c_2+w_2 c_1-d_1 v_2-d_2 v_1.
$$
They are all positive. Indeed $f_1=.00643225$, $f_2=.00130624$, the two diagonal coefficients exceed $.0008$ each, and the cross coefficient exceeds $.004$. There is no $y_0^2$ term. This proves (4) and hence (2) without any assumption that the normalized compression is aligned with a principal axis.

## 3. Every block length

If nonnegative weights $a_i$ sum to at most one, $F_a$ is a positive combination of squared traces against positive operators. Explicitly let $P_{i,\pm}=(I\pm P_i)/2$. Then
$$
 F_a(T)=(1-\sum_i a_i)(\operatorname{Tr}T)^2+
 2\sum_i a_i\sum_{\pm}(\operatorname{Tr} P_{i,\pm} T)^2 .
$$
This holds as well for $b$. On a joint site, the positive tests become $V P V^*$ for the compressed side and $P\otimes I$ for the receiver, with the same substitutions for the identity test.

Apply the conditioning argument of [1, Lemma 7]. In a product of the quadratic forms replace the compressed form by the receiver form one site at a time. Expand every other site in its positive tests. For each choice, the remaining one-site operator is the partial trace of the positive joint input against the product of those tests, hence is itself positive. The product-form inequality at that step is therefore (2) applied to these positive conditional operators and summed with nonnegative coefficients. This proves for all joint $\omega\succeq0$ on $m$ sites, with $V,E,\gamma$ now denoting products,
$$
 \|\gamma^{-1/4} E(V^*\omega V)\gamma^{-1/4}\|_{\rm HS}^2
 \le F_{\otimes b}(\omega_{B^m})\le 2^m\operatorname{Tr}\omega_{B^m}^2 . \tag{5}
$$
The last inequality follows by increasing all Pauli weights to one and using orthogonality. The expansion of the product form is valid also for correlated inputs, as it is an equality of quadratic forms on each site's real Hermitian space, or directly by cancellation of sign cross terms.

## 4. Transfer to the operational capacity

For clarity the following specialization of [1, Lemma 6] suffices. Fix an arbitrary joint input $\rho$ to $m$ sites and write $B,E_\rho$ for its outputs. Repeat this whole block $N$ times. Project the receiver part of $(V\rho V^*)^{\otimes N}$ onto a typical spectral subspace of $B^{\otimes N}$ where the eigenvalues are at most $2^{-N(S(B)-\epsilon)}$. The projection succeeds with probability $1-o(1)$ by the law of large numbers on the nonzero spectrum. Call the unnormalized projected joint operator $\omega$. It differs from the original joint state by $o(1)$ in trace norm by gentle measurement, and $\operatorname{Tr}\omega_{B^{mN}}^2\le2^{-N(S(B)-\epsilon)}$.

Compress $\omega$ back by $V^{\otimes N}$, apply the product complementary channel and normalize. The resulting state $\theta$ has trace distance $o(1)$ from $E_\rho^{\otimes N}$ before or after normalization in the sense that the pre-normalization operator already has trace $1-o(1)$ and differs by $o(1)$ in trace norm. By (5) and the order-two sandwiched Rényi bound on relative entropy [1, (38)],
$$
 D(\theta\|\gamma^{\otimes N})\le N(m-S(B)+\epsilon)+o(1).
$$
Replacing $\theta$ on the left by $E_\rho^{\otimes N}$ costs $o(N)$ by entropy continuity in dimension at most $4^{mN}$ and $\|\log_2\gamma^{\otimes N}\|_{\rm op}=O(N)$ on its support for the fixed block. Divide by $N$, then send $\epsilon$ to zero. Since the complementary output has the product Pauli law on its diagonal for every input, the result reads
$$
 \sum_{i=1}^m H(q_i)-S(E_\rho)
 =D(E_\rho\|\gamma)\le m-S(B).
$$
Thus $I_c(\rho)\le \sum_i(1-H(q_i))$. The product maximally mixed input attains this since its receiver is uniform and the complementary output is diagonal. Independence within each error law gives $H(q_i)=h_2(x_i)+h_2(z_i)$. Taking identical sites and using the regularized coding theorem [3] proves the stated capacity formula. The argument leaves larger error rates open where the quadratic comparison has not been established.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/)

[1] Bhalerao, Lami, Leditzky, Leung, Mele, Smith and Tomamichel, [Single-letter quantum capacity of low-noise channels](https://arxiv.org/pdf/2612.22841), Theorems 1 and 2, §IV including Lemmas 6–9 and equations (36)–(40), (54)–(65), and especially Appendix A, equations (A1)–(A12), Lemma 18.

[2] [PC-8724](https://openrsi.foundation/openrsi-physics/commons/p/PC-008724/), Xiao Huang, [#3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258), and Xinglang Zhang and Zhiqing Cui, [review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299).

[3] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for the regularized coherent-information formula.

[4] Ahmed et al., [Quantum capacity of qubit channels in Gaussian-land](https://arxiv.org/pdf/2612.35474), for the positive-capacity threshold of the independent XZ family.

[5] [#3647, general Pauli problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647), [#4332, one-use optimization](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) and Xiao Huang, [#4014, thermal attenuators](https://github.com/OpenRSI-Foundation/physics-commons/issues/4014), for related regimes.

## Prior work on this problem

[Xiao Huang #3258](https://github.com/OpenRSI-Foundation/physics-commons/issues/3258) gives high-error constructions. [Review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299) includes the one-use optimization. [Bhalerao et al., Appendix A](https://arxiv.org/pdf/2612.22841) supply the weighted comparison and two sufficient regions. This certificate extends the exact all-block rate beyond both regions for independent X and Z errors.
