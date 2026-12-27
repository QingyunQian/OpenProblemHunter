# An exponential strong converse for thermal loss at high transmissivity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result for PC-008898

Use base-two logarithms. Let $\Phi_{\eta,N}$ be the thermal attenuator, with $0<\eta<1$ and $N>0$. Write

$$
d=\frac{1-\eta}{\eta},\qquad
a_N=(\sqrt{N+1}-\sqrt N)^2,\qquad
g(N)=(N+1)\log_2(N+1)-N\log_2 N.
$$

**Theorem.** Suppose

$$
d+(4+6N)d^2\le a_N. \tag{1}
$$

Then

$$
Q^\dagger(\eta,N)=Q(\eta,N)=q,\qquad
q=\log_2\frac{\eta}{1-\eta}-g(N).
$$

At every fixed rate strictly above $q$, the entanglement-generation fidelity decays exponentially, uniformly over arbitrary joint encoders and decoders without an energy constraint.

Condition (1) is exactly $\eta\ge\eta_{\rm SL}(N)$ in [Mele, Catalano, Fanizza, Giovannetti and Lami, v4, Theorem 1, Eqs. (7)–(8)](https://arxiv.org/pdf/2607.27449v4). Their theorem supplies the ordinary capacity. We use their Lemma S16 to obtain a **one-block fidelity bound**. The main step is to control the cross terms between infinitely many spectral intervals by reversing their order when necessary. This avoids a factor depending on the number of intervals and requires no concentration assumption on either output of the code.

This is a partial resolution. The final section also improves the strong-converse upper bound at some parameters outside (1). Equality throughout the intermediate noisy regime remains open here.

## The quadratic comparison used in the proof

Throughout the proof $B,C,F$ denote the full blocks of $n$ modes each. Let $J$ denote the $n$-fold Stinespring isometry obtained from the thermal beam splitter with a number-basis purification of the bath. The receiver gets $B$, and the environment is $E=CF$, with $C$ the other beam-splitter output and $F$ the untouched purifier. Let

$$
P=JJ^\dagger,\qquad
\tau=\sum_{m\ge0}\frac{N^m}{(N+1)^{m+1}}|m\rangle\langle m|,\qquad
\Sigma=I_C\otimes\tau^{\otimes n},\qquad
r=\log_2\frac{\eta}{1-\eta}.
$$

For **every** positive trace-class $\omega$ on $BE$ and every finite-rank effect $A$ on $E$, the comparison we need is

$$
\left(\operatorname{Tr}[(I_B\otimes A)P\omega P]\right)^2
 \le 2^{nr}\operatorname{Tr}(\omega_B^2)\operatorname{Tr}(A\Sigma).
\tag{2}
$$

This is [Mele et al., v4, Supplement VII.2 and VII.4, Eq. (S180) and Lemma S16, Eq. (S196)](https://arxiv.org/pdf/2607.27449v4). Indeed their complementary channel on $J^\dagger\omega J$ gives $\operatorname{Tr}_B(P\omega P)$. In their one-mode notation $W=d(2N+1)I_2$, $D=d\Omega$ with $\Omega$ the standard symplectic matrix, and $t_1=1/(2N+1)\in(0,1)$. Taking $s=d>0$ makes (S174) exactly (1), as in their proof of Theorem 1 following Theorem S12. Their factor $|\det D|^{-n/2}$ is $2^{nr}$. In particular (2) allows $\omega$ whose support extends outside the range of $J$.

## A one-block estimate

Use the squared fidelity convention, so $f$ denotes the overlap with the maximally entangled target of rank $M$. For any $\epsilon>0$ and $K>0$, set

$$
G=I_C\otimes {\bf1}_{[0,\,2^{-n(g(N)-\epsilon)}]}(\tau^{\otimes n}),
\qquad
u=\|(I-G)\xi\|^2,\qquad
L=\frac{2^{1+n(q+\epsilon)}}{K},
$$

where $\xi$ is a pure encoded state after applying the isometry, including the rank-$M$ reference $R$. Identities on omitted factors are implicit. We prove

$$
\sqrt f\ \le\ \sqrt{\frac{2K}{M}}
 +\left(\sqrt{C_0}\,L^{1/8}+\sqrt{u}\right)^{1/2},
\qquad
C_0=\frac{1+2^{-1/4}}{1-2^{-1/4}}.
\tag{3}
$$

The purifier marginal is always $\tau^{\otimes n}$, so $u$ is independent of the code. Every normal mixed encoded state on the reference and input is a countable convex combination of pure states. For a fixed decoder the overlap is linear in that state, and the pure-state proof below imposes no constraint on the reference marginal. Thus (3) also bounds all mixed encodings.

### Splitting the vector and testing the decoder

Let $\rho_B,\rho_E$ be the marginals of $\xi$. For $j=0,1,\ldots$ define

$$
E_j={\bf1}_{(2^{-j-1},\,2^{-j}]}(\rho_E),\qquad
B_j={\bf1}_{[0,\,2^{-j}/K]}(\rho_B),\qquad
z_j=B_jE_j\xi.
$$

Write $q_j=\|E_j\xi\|^2$, $p_j=\|z_j\|^2$, $z=\sum_j z_j$, $p=\|z\|^2$ and $y=\xi-z$. The $E_j$ are mutually orthogonal, exhaust the support of $\rho_E$, and have rank at most $2^{j+1}q_j$. Thus $\sum q_j=1$, $\sum p_j=p\le1$, and $\langle\xi,z\rangle=p$.

Let $\mathcal D$ be the decoder, $\Phi_M$ the normalized maximally entangled projector and $T=(\operatorname{id}_R\otimes\mathcal D^*)(\Phi_M)$. This is an effect and $\operatorname{Tr}_R T=I_B/M$. The vector $y$ satisfies

$$
\operatorname{Tr}_E |y\rangle\langle y|
 \le \sum_{j\ge0}2^{-j}I_R\otimes(I_B-B_j)
 \le 2K I_R\otimes\rho_B. \tag{4}
$$

For the first inequality, the partial trace kills the terms between distinct $E_j$ intervals. By the Schmidt decomposition across $RB:E$, the $RB$ marginal of $E_j\xi$ has operator norm at most $2^{-j}$. Compress it on both sides by $I_B-B_j$. For the second inequality apply the scalar geometric sum $\sum_{j:\,2^{-j}<K\mu}2^{-j}\le 2K\mu$ at each eigenvalue $\mu$ of $\rho_B$, including zero. The sums follow by positive limits, or by first working with finite partial sums and taking the norm limit of the vectors. Consequently

$$
\sqrt f=\|\sqrt T\,\xi\|
 \le\|\sqrt T\,y\|+\|z\|
 \le\sqrt{2K/M}+\sqrt p. \tag{5}
$$

### Cross terms between spectral intervals

The projection $G$ need not commute with $E_j$ or $P$. Apply (2) with

$$
\omega_j=\operatorname{Tr}_R|Gz_j\rangle\langle Gz_j|,\qquad
A_k=GE_kG.
$$

Here $A_k$ is a finite-rank effect. Since $G\Sigma G\le2^{-n(g(N)-\epsilon)}I_E$,

$$
\operatorname{Tr}(A_k\Sigma)
 \le 2^{-n(g(N)-\epsilon)}2^{k+1}q_k.
$$

Also $GE_j$ is a contraction on $E$, so

$$
0\le(\omega_j)_B\le B_j\rho_B B_j\le (2^{-j}/K)I_B,
\qquad \operatorname{Tr}(\omega_j)\le p_j.
$$

The first order inequality follows by evaluating both sides on a receiver vector and using the contraction after taking its partial inner product with $B_j\xi$. Hence $\operatorname{Tr}[(\omega_j)_B^2]\le 2^{-j}p_j/K$. The left side of (2) is exactly $\|E_k G P G z_j\|^4$, giving

$$
\|E_k G P G z_j\|^4\le L\,2^{k-j}p_j q_k. \tag{6}
$$

Since $E_k z_k=z_k$, for $j\ge k$ this implies

$$
|\langle z_k,GPGz_j\rangle|
 \le L^{1/4} 2^{-(j-k)/4} p_k^{1/2}p_j^{1/4}q_k^{1/4}.
\tag{7}
$$

For $j<k$ use self-adjointness of $GPG$ and interchange $j,k$ **before** applying (7). For each $h\ge0$, Hölder's inequality gives

$$
\sum_{k\ge0} p_k^{1/2}p_{k+h}^{1/4}q_k^{1/4}
 \le \left(\sum_k p_k\right)^{1/2}
      \left(\sum_k p_{k+h}\right)^{1/4}
      \left(\sum_k q_k\right)^{1/4}\le 1.
$$

Summing over the diagonal once and the positive offsets twice proves absolute summability and

$$
\|PGz\|^2=\langle z,GPGz\rangle\le C_0 L^{1/4}. \tag{8}
$$

Finally $P\xi=\xi$, so

$$
p=\langle\xi,z\rangle
 =\langle\xi,PGz\rangle+\langle(I-G)\xi,z\rangle
 \le\sqrt{C_0}\,L^{1/8}+\sqrt{u}.
$$

The last inequality uses absolute values on the two summands and $\|z\|\le1$. Combining with (5) proves (3).

### Decay at every fixed excess rate

Let $X=-\log_2\tau_m$ with probability $\tau_m=N^m/(N+1)^{m+1}$. It has finite mean $g(N)$. The discarded probability $u$ is the probability that $n$ independent copies have sample mean below $g(N)-\epsilon$. For every $s>0$,

$$
u\le\left[2^{s(g(N)-\epsilon)}
\sum_{m\ge0}\tau_m^{1+s}\right]^n
=\left[\frac{2^{s(g(N)-\epsilon)}}{(N+1)^{1+s}-N^{1+s}}\right]^n.
\tag{9}
$$

The base equals one at zero and has log-base-two derivative $-\epsilon$ there. Some fixed $s>0$ therefore gives exponential decay. When $\liminf n^{-1}\log_2 M_n>q$, fix $\epsilon>0$ such that eventually $M_n\ge2^{n(q+3\epsilon)}$. Choose $K=2^{n(q+2\epsilon)}$. Then $2K/M_n\le2^{1-n\epsilon}$ and $L=2^{1-n\epsilon}$. Equations (3) and (9) prove the theorem for either fidelity convention. The entire argument allowed arbitrary normal input states at each block length.

## A second-order converse

A refinement avoids taking a square root of the bath tail in the final bound on the overlap. The proof through (8) works for **any real** $\epsilon$. Keep $p^{3/4}$ instead of one in the Hölder sum, and keep $\|z\|=\sqrt p$ in the final Cauchy–Schwarz estimate. With $x=\sqrt p$ this gives
$
 x^2\le\sqrt{C_0}\,L^{1/8}x^{3/4}+\sqrt u\,x.
$
If $x>\sqrt u$, then $(x-\sqrt u)^{5/4}\le (x-\sqrt u)x^{1/4}\le\sqrt{C_0}L^{1/8}$. Including the other case, we have
$
 \sqrt f\le \sqrt{2K/M}+\sqrt u+C_0^{2/5}L^{1/10}.                  \tag{10a}
$
This estimate also holds for mixed encodings by linearity of $f$.

Set $K=M/n^2$ and $n\epsilon=\log_2 M-nq-14\log_2 n$. Then $L=2 n^{-12}$. Write $\mathcal N_{\rm cdf}$ for the standard normal distribution function. The random variable $X$ in (9) is affine in a geometric count with variance
$
 V=N(N+1)\log_2^2(1+1/N)
$
for $X$ itself and finite third absolute moment. Consequently, if $\log_2 M=nq+t\sqrt n+o(\sqrt n)$ for fixed real $t$, the central limit theorem gives
$
 \limsup f_n \le \mathcal N_{\rm cdf}(-t/\sqrt V).
$
In fact Berry–Esseen applied at the moving cutoff $n g(N)-n\epsilon$ gives, for any fixed target overlap $0<f_0<1$,
$
 f_n\ge f_0\quad\Longrightarrow\quad
 \log_2 M\le nq-\sqrt{n V}\,\mathcal N_{\rm cdf}^{-1}(f_0)+14\log_2 n+O(1).
$
Indeed (10a) forces $u\ge f_0-O(1/n)$, the normal approximation costs $O(n^{-1/2})$, and the inverse normal distribution function has bounded derivative near $f_0$. Strict or weak cutoff conventions give the same error by taking left limits. This is an upper bound on achievable block sizes. A matching second-order coding theorem is not assumed.

## Interpolation outside the exact interval

Let $t=\eta-N(1-\eta)>1/2$. For $0\le x\le N$ put

$$
\lambda_x=\frac{t+x}{1+x},\qquad d_x=\frac{1-t}{t+x}.
$$

There is a channel identity

$$
\Phi_{\eta,N}=\Phi_{\lambda_x,x}\circ\mathcal A_{\eta/\lambda_x,0},
$$

where the second factor is a quantum-limited amplifier. Indeed $\lambda_x\le\eta$, the net power gain is $\eta$, and the added covariance in vacuum units is
$\eta-\lambda_x+(1-\lambda_x)(2x+1)=(1-\eta)(2N+1)$.
These first-moment and noise matrices specify the Gaussian channel on arbitrary inputs. Absorbing the amplifier into the encoder preserves each code's overlap.

Define the compact set

$$
\mathcal X=\{0\}\cup\{x\in(0,N]:d_x+(4+6x)d_x^2\le a_x\}.
$$

With $g(0)=0$, the resulting bound is

$$
Q^\dagger(\eta,N)\le
\min_{x\in\mathcal X}\left[\log_2\frac{t+x}{1-t}-g(x)\right]. \tag{10}
$$

The endpoint $x=0$ uses the combination of [Rosati, Mari and Giovannetti, Lemma 1, Eqs. (36)–(37)](https://arxiv.org/pdf/1801.04731v5) and [Wilde, Theorem 1 and Corollary 1](https://arxiv.org/pdf/2609.16608v1), as clarified in [challenge #8312](https://github.com/OpenRSI-Foundation/physics-commons/issues/8312). Every positive admissible $x$ uses the theorem above. The minimum is achieved at the largest allowed $x$. For $x>0$ the derivative times $\ln 2$ is $1/(t+x)-\ln(1+1/x)<0$, since the average of $1/v$ over $[x,x+1]$ exceeds $1/(x+1/2)$ by strict convexity. Thus every positive admissible choice strictly improves the twisted bound.

For example $(\eta,N)=(71/75,2)$ fails (1), with $t=21/25$. Choosing $x=1$ gives $\lambda_x=23/25$, which passes (1), and an amplifier of gain $71/69$. Thus

$$
Q^\dagger(71/75,2)\le\log_2(23/8)
<\min\left\{\log_2(21/4),\
\log_2\left[\frac{75}{4}\left(\frac{75}{71}\right)^2\frac{4}{27}\right]\right\}.
$$

The two comparison values are the twisted bound and the two-way assisted bound in [Wilde, Tomamichel and Berta, Corollary 25, Eq. (8.43)](https://arxiv.org/pdf/1602.08898). This example gives an upper bound only. The accompanying Python checks are supplementary to the analytical proof.
