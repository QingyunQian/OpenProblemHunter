# A stronger feedback converse by integrating the two-sign information metric

For [PC-90191](https://github.com/OpenRSI-Foundation/physics-commons/issues/1996) take $5/9\le p<2/3$, $t=1-p$, $k=1-3p/2$. Define

$$
\lambda=\frac{t^2(3-2k^2)}{p(1-k^2)^2},\quad w=9\lambda/10,\quad
E(c)=h_2((1+\sqrt{1-c^2})/2).
$$

Then the feedback capacity is at most

$$
B_w=\max_{0\le r\le1}\{1-h_2((1+tr)/2)+wE(k\sqrt{1-r^2})\}.
$$

This extends the strict improvement over the formation bound to $5/9\le p<4/7$ and strictly sharpens [#2407](https://github.com/OpenRSI-Foundation/physics-commons/issues/2407) throughout its range. In particular $k^2\ln(B_w-C)\to-20\ln2/27$ as $p\uparrow2/3$ instead of $-2\ln2/3$ there. This is a bound on the possible gain, not a proof of positive gain or its absence.

## Comparison lemma

We retain the input-dependent six-Kraus decomposition and adaptive amortization of [Zhang and Cui](https://github.com/DelicateNorman/pc-90191/blob/9b741ee725e4255de046ff29a5f2b6470d708761/submission/proof.md), themselves building on [Wilde](https://arxiv.org/pdf/2610.04831). The new step concerns their Eqs. (6)–(7). It uses the variation along the entire segment from product to correlated state.

Let $r$ be the transmitted qubit's Bloch length, $c=r/\sqrt3$ its expectation on each of the three chosen Pauli axes. Write $\tau$ for the receiver marginal on its support. As in #2407 the input path is $\rho_Q\otimes\tau+sX$, $X=\frac12\sum P_i\otimes X_i$, $0\le s\le1$. Set

$$
H_A(T)=\int_0^1\langle T,J_v(A)^{-1}T\rangle\,dv,\qquad
J_v(A)=(1-v)L_A+vR_A
$$

with left/right multiplications and Hilbert–Schmidt pairing. For each output path, twice the mutual information in nats is the mean of the entropy Hessian in its path direction under density $2(1-s)$. This follows by integrating twice from the product endpoint with fixed marginals.

For the quantum output $B$ with memory $R$, the joint state on this path dominates $[p+(1-s)t(1-r)]I/2\otimes\tau$. Using operator inverse order and orthogonality as in (6) of #2407 gives

$$
2 I(B:R)\le \frac{t^2}p[1-2t(1-r)/3]\sum_i H_\tau(X_i).
$$

Indeed $p/(p+x)\le1-x$ for $0\le x\le1-p$.

For the Kraus label $Z$, the two blocks per axis are $u_\pm(\tau\pm\eta_\pm D_i(s))/3$ with $D_i(s)=c\tau+sX_i$, $u_++u_-=1$, $u_+\eta_+=u_-\eta_-$. From the explicit decomposition in §1 there,

$$
1/\eta_\pm=(\delta\pm k^2c)/(1-k^2),\qquad \delta=\sqrt{1-k^2+k^2c^2}.
$$

Fix $v,i$. Whiten the positive superoperators by $J_v(\tau)^{-1/2}$ on both sides. The two whitened denominators become $I\pm\eta_\pm(cI+sT)$ with $T=J_v(\tau)^{-1/2}J_v(X_i)J_v(\tau)^{-1/2}$. They now commute. In the spectral variable $z$ of $T$, the sign sum of inverse factors including direction weights, before the factor $1/3$, is exactly

$$
\sum_\pm\frac{u_\pm\eta_\pm^2}{1\pm\eta_\pm(c+sz)}
=\frac{1}{\delta^2/(1-k^2)^2-[c/(1-k^2)+sz]^2}.
$$

All denominators are positive by the strict unsharpness of both effects. Jensen on reciprocal and $\mathbb E s=1/3,\ \mathbb E s^2=1/6$ show the mean is at least

$$
\frac{(1-k^2)^2}{\delta^2-c^2/3},
$$

since $\min_z\mathbb E(A+sz)^2=A^2/3$. Pair against the whitened direction and integrate over $v$. This proves

$$
2I(Z:R)\ge\frac{(1-k^2)^2}{3(\delta^2-c^2/3)}\sum_i H_\tau(X_i).
$$

The coefficient comparing $I(B:R)$ to $I(Z:R)$ divided by $\lambda$ is thus at most

$$
[1-2t(1-r)/3]\frac{1-k^2+(k^2/3-1/9)r^2}{1-2k^2/3}
\le\frac{7+2r}{9}(1-r^2/9)<9/10.
$$

The middle inequality uses $t\ge1/3$ and comparison of the two affine expressions in $r^2$ at zero and one. For the strict cubic inequality, on each interval $[j/1000,(j+1)/1000]$ use the right endpoint in the increasing factor and the left in the decreasing factor. The supplied script checks all 1000 rational inequalities.

## Adaptive implication

The Kraus construction in #2407 §1 is algebraic for the extended range too ($0<k\le1/6$). It yields conditional qubit entropy $E(k\sqrt{1-r^2})$ in each branch. On pure conditional inputs the entanglement of formation increment is bounded by this entropy minus $I(Z:R)$ by subadditivity. Weighting by $w$ cancels the $I(B:R)$ contribution to the message-information increment. This is precisely the hypothesis needed for the mixed-input refinement and transcript argument of #2407 §3: take an optimal input decomposition, append its classical label to the message, and the increment can only rise by convexity and data processing. Thus Fano yields the claimed bound with vanishing error.

The weight decreases with $p$ and at $5/9$ equals $30528/30625<1$. The entropy singularity near $r=1$ gives $B_w>C$ for each positive weight, hence strict improvement on increasing the comparison weight from $w$ to either $\lambda$ or one (the latter two give larger bounds). The endpoint formula follows by the stationary expansion of #2407 §4 with $w\to9/20$.

Run **python3 -IB check.py** for the finite inequality certificate, weight endpoints and scalar identity regressions.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
