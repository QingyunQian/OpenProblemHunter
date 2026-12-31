# PC-8723 · A quantitative low-noise private rate and growing block-length obstruction for the qubit depolarizing channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unassisted private classical capacity of the qubit depolarizing channel](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/)

**Partial result**

Write L = ln(1/p) in the total Pauli error convention. The excess of private capacity over the hashing rate is at least exp(−(3/2 + o(1)) ln L / p). Every block length up to c L / ln L, c < 1/4, captures only a vanishing fraction of this excess, uniformly over all input ensembles. For blocks of length asymptotic to α L / ln L with any fixed α > 0, the negative logarithm of the excess is of order ln L / p, with explicit constants.

Bhalerao et al. [1] proved exact low-noise quantum capacity, identified the relation to the complementary channel and ruled out every fixed block length. Here a Dicke vector, binary record and a varying local eigenbasis give a bound on the rate itself and a quantitative divergent block-length requirement.

Write $D_p$ for the qubit depolarizing channel with error law $\pi=(1-p,p/3,p/3,p/3)$. We work in nats. Divide rates by $\ln2$ for bits, which does not affect the scaled logarithmic limits below. Let
$$
 L=\ln(1/p),\qquad H_0=\ln2-H(\pi),\qquad
 J_k=\frac{P^{(1)}(D_p^{\otimes k})}{k}-H_0,\qquad
 J=P(D_p)-H_0 ,
$$
where $P^{(1)}$ maximizes the difference between the receiver and environment Holevo informations over all finite ensembles. The private coding theorem [2] gives $J=\sup_k J_k$ in the unassisted setting of the question. In the low-noise region considered here $H_0=Q(D_p)$ by [1, Theorem 1].

**Theorem.** As $p\downarrow0$,
$$
 \limsup \frac{-p\ln J}{\ln L}\le\frac32,\qquad
 \max_{1\le k\le cL/\ln L}\frac{J_k}{J}\longrightarrow0
 \quad(0<c<1/4). \tag{1}
$$
Also, if $k\sim\alpha L/\ln L$ for any fixed $\alpha>0$, then
$$
 \frac{3}{8\alpha}\le
 \liminf \frac{-p\ln J_k}{\ln L}
 \le \limsup\frac{-p\ln J_k}{\ln L}
 \le 6+\frac9\alpha . \tag{2}
$$
In particular for every $\eta>0$ at sufficiently small total error the following is a private-capacity lower bound in **bits per use**,
$$
 1-h_2(p)-p\log_2 3+
 \frac{1}{\ln 2}\exp\left[-(3/2+\eta)\frac{\ln\ln(1/p)}p\right].
$$
The correction is small but is larger in exponential order than what any fixed-length optimization can attain. The proof gives quantitative rates without an assertion about a sharp constant.

Bhalerao et al. [1] already proved the vanishing fraction for every fixed cutoff. We use their complement reduction, environment projection and rare-state method. The new ingredients are a uniform bound with a sitewise overlap estimate, and a different growing family with controlled normalization. The larger register has a specified excitation count. A binary record can then be cleared at cost polynomial in $1/p$ per record bit while the environment discrimination probability is linear in the excitation count times $p$.

## 1. The upper bound for growing blocks

Denote the complementary channel by $E_p$. In the range $0<p\le0.0444$, [1, Theorem 1 and (159)–(162)] gives
$$
 kJ_k=\max_\rho I_c(\rho,E_p^{\otimes k}). \tag{3}
$$
Indeed the maximum coherent information for $D_p^{\otimes k}$ is $kH_0$, attained at the maximally mixed input. Private information is the coherent information of the average less the average coherent information. The complementary coherent information is its negative. Twirling a complementary optimizer by all Pauli strings reaches both extrema simultaneously, since the twirl averages to the maximally mixed state and each Pauli rotates both outputs unitarily.

Take $1\le k\le L$. For a state with positive complementary coherent information, write a spectral ensemble $\{\lambda_i,u_i\}$ with $\lambda_1=1-x$ the largest weight. Its Holevo informations satisfy $I_c(\rho,E_p^{\otimes k})=\chi_E-\chi_B$. As in [1, (163)],
$$
 x\le S(\rho)\le S(B)< S(E)\le k H(\pi)=O(kp L).
$$
The receiver is a mixture of unitaries and the environment has diagonal $\pi^{\otimes k}$. Testing for the complement of $u_1$ at the receiver has mean success at most $x+kp$ and success on each $i>1$ at least $1-kp$. By the binary relative entropy bound and data processing,
$$
 \chi_B\ge x[(1-kp)\ln(1/(x+kp))-\ln 2]\ge (1-o(1))xL \tag{4}
$$
uniformly throughout the given range.

For the environment take the purifications
$$
 w_i=\sum_s\sqrt{\pi_s}\,V_i P_s u_i\otimes |s\rangle ,
$$
where $s$ indexes Pauli strings $P_s$, $\pi_s$ is their product probability and $V_i$ is a unitary with $V_i u_i=u_1$, $V_1=I$. These rotations do not affect the environment. We can arrange
$$
 |\langle w_1,w_i\rangle|^2\ge1-\delta,\qquad
 \delta=\tfrac83 k p+O(k^2p^2). \tag{5}
$$
To see this average each $V_i$, $i>1$, with the same map negated on $u_i^\perp$. Then the mean rotated operator is $|u_1\rangle\langle u_i|$. The mean real overlap is
$$
 \sum_s \pi_s\langle u_1,P_s u_1\rangle\langle u_i,P_s u_i\rangle.
$$
The no-error term is $(1-p)^k$. For each fixed site the three weight-one terms, divided by their common probability, sum to a dot product of Bloch vectors and hence at least $-1$. Higher weights cost at most $\binom k2p^2$ by a union bound. Thus some choice gives real overlap at least $1-\tfrac43 kp-\binom k2p^2$. This proves (5), for instance with $\delta=\tfrac83kp+k^2p^2$.

The mixture of these purifications has a largest eigenvalue at least $1-\delta x$ and rank at most $2^k$. As in [1, (164)–(165)] the Holevo bound after discarding the receiver gives
$$
 \chi_E\le h(\delta x)+\delta x k\ln2
 \le \delta x \ln(1/x)+o(xL),
$$
where $h$ denotes binary entropy in nats. The remainder is uniform since $\delta=O(kp)$ and $\ln(1/\delta)=O(L)$. Subtract (4) and maximize $x[\delta\ln(1/x)-(1-o(1))L]$ over positive $x$. We have
$$
 J_k\le O(p)\exp\left[-(3/8-o(1))\frac{L}{kp}\right],
 \qquad 1\le k\le L. \tag{6}
$$
This gives the first inequality of (2).

## 2. A growing family

We describe the two states used in the private ensemble. For positive integers $r\le n$, use a data register of $n$ qubits and a record register. Let $D_{n,r}$ be the normalized equal superposition of all words of Hamming weight $r$. Write $S=|0\rangle\langle1|$, $R=|1\rangle\langle1|$ and
$$
 T=S+\lambda R,\qquad 0<\lambda\le1 .
$$
The one-site eigenvectors $|0\rangle$ and $v=|0\rangle+\lambda|1\rangle$ have eigenvalues $0,\lambda$. Expand the $r$ ones in each word via $|1\rangle=(v-|0\rangle)/\lambda$. Grouping terms by the number $j$ of $v$ factors produces
$$
 D_{n,r}=\sum_{j=0}^r v_j,\qquad
 \left(\sum_{i=1}^n T_i\right)v_j=j\lambda v_j,\qquad
 C^2=\sum_j\|v_j\|^2\le\binom nr (9/\lambda^2)^r . \tag{7}
$$
Indeed the sum of the norms before grouping is at most $\sqrt{\binom nr}((1+\|v\|)/\lambda)^r$. The $v_j$ need not be orthogonal.

For a binary record use $h=\lceil\log_2(r+1)\rceil$ qubits, $m=n+h$ total, and put
$$
 \psi=C^{-1}\sum_{j=0}^r |j\rangle v_j,\qquad
 \xi=|0^h\rangle D_{n,r}.
$$
They are unit and orthogonal since $v_0$ has no excitation. Use the operators
$$
 F=\sum_{i=1}^n T_i-\lambda\sum_{a=0}^{h-1} 2^a R_a^{\rm rec},
 \qquad K=|0^h\rangle\sum_{j=0}^r\langle j|\otimes I .
$$
The data and record indices refer to disjoint registers. Then
$$
 F\psi=0,\qquad \|F\xi\|^2=r(n-r+1)+\lambda^2r^2,\qquad K\psi=\xi/C . \tag{8}
$$
The collective lowering operator sends $D_{n,r}$ to $\sqrt{r(n-r+1)}D_{n,r-1}$ by counting preimages.

For an operator $G=\sum_s g_s P_s$ on all $m$ qubits let $\zeta_G=\sum_s |g_s|^2/\pi_s$. Projecting the environment onto the normalized vector with coefficients $\overline{g_s}/\sqrt{\pi_s\zeta_G}$ implements $G/\sqrt{\zeta_G}$ at the receiver [1, (173)–(174)]. Thus on $\psi$ the $F$ outcome has probability zero and on $\xi$ probability $a=\|F\xi\|^2/\zeta_F$. The $K$ outcome, considered separately, shows that the receiver state $\beta_\psi$ dominates $|\xi\rangle\langle\xi|/(C^2\zeta_K)$.

For the ensemble with probabilities $1-u,u$ on $\psi,\xi$ respectively, keeping the $F$ outcome in the measured mutual information gives $\chi_E\ge ua\ln(1/u)$. The identity for Holevo information relative to a fixed reference gives $\chi_B\le uD(\beta_\xi\|\beta_\psi)$. The following estimate keeps track of the block-length dependence,
$$
 D(\beta_\xi\|\beta_\psi)
 \le \ln(C^2\zeta_K)+m^2p\ln(3/(2p))=:B . \tag{9}
$$
Indeed $\beta_\psi\succeq(2p/3)^m I$ by the term replacing all sites with maximally mixed states. On the no-error component of $\beta_\xi$ use $-\langle\xi|\ln\beta_\psi|\xi\rangle\le\ln(C^2\zeta_K)$ by operator monotonicity, adding $\varepsilon I$ before taking the logarithm and then taking the limit. All remaining components have weight at most $mp$ and cost at most $m\ln(3/(2p))$. Dropping the subtracted entropy gives (9).

By (3), or directly by Pauli twirling the mixture,
$$
 J_m\ge \frac{u}{m}\,[a\ln(1/u)-B]. \tag{10}
$$
The environment projections are estimates on the information of a fixed channel. They impose no assistance or extra operations in the coding problem.

## 3. Quantitative capacity bound

Choose
$$
 r=\lceil L\ln L\rceil,\qquad n=r^2,\qquad \lambda=1/\ln r .
$$
All block lengths are polynomially bounded in $L$. For the binary record we have
$$
 \zeta_F=
 \frac{\lambda^2(n-(2^h-1))^2}{4(1-p)^m}
 +\frac{3}{p(1-p)^{m-1}}
 \left[\frac n2+\frac{\lambda^2}{4}
          \left(n+\sum_{a=0}^{h-1}4^a\right)\right]
 =(3/2+o(1))\,n/p .
$$
This uses $S=(X+iY)/2$, $R=(I-Z)/2$, $4^h=O(r^2)$ and $mp=o(1)$. From (8), $a=(2/3+o(1))rp$.

The record operator $K$ is supported on $h$ qubits and its squared Pauli coefficients sum to $(r+1)/2^h\le1$ by normalized Hilbert–Schmidt orthogonality. Thus $\zeta_K\le(3/p)^h(1-p)^{-n}$. In particular $\ln\zeta_K=O(L\ln r)=o(r\ln L)$. By (7) and $\binom nr\le(en/r)^r$,
$$
 \ln C^2\le r\ln(9 e r\ln^2r)=(1+o(1))r\ln L
$$
as an upper estimate. The last term of (9) is $o(1)$, so $B\le(1+o(1))r\ln L$. For fixed $\eta>0$ choose
$$
 u=\exp[-(3/2+\eta)\ln L/p].
$$
Then (10) gives $J_m\ge (u/m)(2\eta/3+o(1))r\ln L$. Since $\ln m=O(\ln L)$, this proves the first assertion of (1). Combining with (6), $3/(8c)>3/2$ proves the second assertion uniformly.

## 4. Shorter records at the transition scale of (2)

To get a lower bound for $k\sim\alpha L/\ln L$ change the construction to a one-excitation record as in [1, (170)]. Take $r=\lfloor(k-1)/3\rfloor$, $n=2r$, $m=3r+1$, $\lambda=1/(r\ln r)$. Use record vectors $|e_j\rangle$ with a single one at position $j=0,\ldots,r$, the all-zero record for $\xi$, and
$$
 F=\sum_i T_i-\lambda\sum_{j=0}^r j R_j^{\rm rec},
 \qquad K=\sum_{j=0}^r S_j^{\rm rec}.
$$
Equations (7)–(10) still hold. Only single-site Pauli terms and the identity occur in $F$, giving $\zeta_F=(3+o(1))r/p$ since $\lambda^2\sum_{j=0}^r j^2=o(r)$. Thus $a=(1/3+o(1))rp$. Now $\zeta_K=3(r+1)/(2p(1-p)^{m-1})$, so $\ln\zeta_K=(1+o(1))L$. Meanwhile (7) gives $\ln C^2\le(2+o(1))r\ln L$. Hence
$$
 B\le (2+3/\alpha+o(1))r\ln L.
$$
Taking $u=\exp[-(6+9/\alpha+\eta)\ln L/p]$ makes the bracket in (10) at least $(\eta/3+o(1))r\ln L$. Padding the mixture by pure inputs at any unused sites gives $kJ_k\ge mJ_m$ by (3), since pure states contribute zero complementary coherent information. This proves the last part of (2). The estimates do not compute the exact regularized rate or locate the high-noise positivity threshold.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/)

[1] Bhalerao, Lami, Leditzky, Leung, Mele, Smith and Tomamichel, [Single-letter quantum capacity of low-noise channels](https://arxiv.org/pdf/2612.22841), Theorem 1, Proposition 4 and §VII, especially (159)–(180).

[2] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for coding with the full complement.

[3] [PC-8723](https://openrsi.foundation/openrsi-physics/commons/p/PC-008723/) and [challenge #8269](https://github.com/OpenRSI-Foundation/physics-commons/issues/8269) for the total Pauli error convention and the separate positive-capacity threshold issue.

## Prior work on this problem

No earlier solution to this question found. [#8269](https://github.com/OpenRSI-Foundation/physics-commons/issues/8269) concerns the separate positivity threshold. [Bhalerao et al.](https://arxiv.org/pdf/2612.22841) establish the fixed-length obstruction. The present bounds quantify both the low-noise excess and the growing lengths that fail to capture it.
