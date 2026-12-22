# Optimal one-use coherent information on the full qubit Pauli simplex and two strict regularization witnesses

Qingyun Qian and Huai-Ming Yu

## Statement

For every qubit Pauli channel $\Lambda_p$, including the boundary of the probability simplex,
$$
Q^{(1)}(\Lambda_p)=\max_{\rho} I_c(\rho,\Lambda_p)=\max\{0,1-H(p)\}. \tag{1}
$$
Here $I_c=S(B)-S(E)$ in bits. More strongly, along any Bloch radius the coherent information first weakly decreases and then weakly increases, allowing either interval to be empty. The proof also gives a two-endpoint optimization for arbitrary bias along any one Pauli string in a multiqubit Pauli channel.

This removes a qualification in the PC-90489 benchmarks. For both biased vectors in the proposal, the optimal one-use value is zero while a two-use input gives strictly positive coherent information. We certify the inequalities below. Formula (1) does not compute the regularized capacity in general.

### Priority, convention and proof status

[Bausch and Leditzky, Eq. (32)](https://arxiv.org/pdf/1910.00471v1) state the single-letter hashing optimum and give an attaining graph input for the hashing expression. [Sidhardh, Alimuddin and Banik, Eq. (8)](https://arxiv.org/pdf/2201.03958v2) also state it, referring to prior work and displaying the maximally entangled purification. The quantity $1-H(p)$ is the center value. When $H(p)>1$ it is negative (for uniform Pauli noise it is $-1$), while every pure input gives zero. The maximized quantity in our convention thus requires the positive part, consistent with the zero-rate region in their Fig. 6. Attainment at the center alone is a lower bound on the optimum. Neither displayed argument supplies an upper bound over every radius and direction there. We make no priority claim for the formula or a claim about absence of proofs elsewhere.

The increment is a direct proof over the closed simplex, including nonaxial inputs, and a stronger shape statement. For a correlated multiqubit law the same argument applies on an individual Pauli line. It compares the center to a rank-$2^{n-1}$ normalized projector, whose coherent information need not vanish. It does not optimize over the whole multiqubit input space.

## 1. A scalar moment representation of the even entropy loss

We give a derivation to make the operator step explicit. It is related to Frenkel's integral representation of entropy derivatives [2]. Let $A$ be a density matrix and $H$ Hermitian with $A\pm H$ density matrices. Work on the support of $A$, which contains the support of $H$ by positivity. Write
$$
g(x)=1-h_2((1+x)/2)=\frac1{\ln 2}\sum_{m\ge1}\frac{x^{2m}}{2m(2m-1)} .
$$
There is a **probability** measure $\mu$ on $[-1,1]$, independent of $r$, such that
$$
S(A)-\tfrac12[S(A+rH)+S(A-rH)]=\int g(ru)\,d\mu(u),\qquad 0\le r\le1. \tag{2}
$$
Indeed $F(s)=\operatorname{Tr}(H-sA)_+$ is convex as the maximum of $\operatorname{Tr}M(H-sA)$ over $0\le M\le I$. It is $-s$ for $s\le-1$ and zero for $s\ge1$. Thus its distributional second derivative $\mu$ is a probability measure and
$F(s)=\int(u-s)_+\,d\mu(u)$, by integration from the right. For $-H$ the corresponding measure is the reflection since $\operatorname{Tr}(-H-sA)_+=F(-s)-s$.

Put $K_t=(A+tI)^{-1/2}H(A+tI)^{-1/2}$ for $t\ge0$. Its spectrum lies in $[-1,1]$. For $s>0$ the number of eigenvalues greater than $s$ equals the number of eigenvalues of $H-sA$ greater than $st$, by congruence and inertia. Integrating this count in $t$ gives $F(s)/s$. The corresponding count for $-K_t$ supplies the negative tail. Therefore for even $j\ge2$, by the layer-cake formula and Tonelli,
$$
\int_0^\infty \operatorname{Tr} K_t^j\,dt
= j\int d\mu(u)\int_0^{|u|}s^{j-2}(|u|-s)\,ds
=\frac{\int u^j d\mu(u)}{j-1}. \tag{3}
$$

For trace-one matrices of equal size the entropy difference in nats is the integral from zero to infinity of the difference of $\ln\det(tI+\cdot)$ in the same order. This follows by integrating the scalar logarithm to a finite cutoff and canceling the common dimension and trace terms. For the left side of (2) the integrand in nats is $-\tfrac12\ln\det(I-r^2 K_t^2)$. Expand with nonnegative terms for $r<1$ and apply (3) termwise to get (2). Continuity gives $r=1$.

## 2. A radial endpoint principle

Suppose receiver entropy along a line decreases from the center by $g(ar)$ for $0\le a\le1$ and environment entropy is even in the line parameter. By linearity of the complementary channel, (2) applies to the latter. The coherent information is its center value plus
$$
\frac{1}{\ln2}\sum_{m\ge1}
\frac{\mathbb E_\mu |u|^{2m}-a^{2m}}{2m(2m-1)}r^{2m}. \tag{4}
$$
The $L^{2m}$ norms of $|u|$ under a probability measure are nondecreasing. Hence the coefficients change sign at most once, from negative to positive. With both signs present let $M$ be the last negative index. The derivative divided by $r^{2M-1}$ is nondecreasing on $(0,1)$, since each negative term then has a nonpositive power and each positive term a positive power. Termwise differentiation is valid inside the convergence radius. The one-sign cases are immediate. Continuity gives the endpoint maximum.

For one qubit take $\rho_r=(I+r\boldsymbol n\cdot\boldsymbol\sigma)/2$ with $\boldsymbol n$ any unit direction. The receiver has Bloch radius $ar$, where $a$ is the length of the contracted unit vector. The environment matrix in the Pauli dilation has entries
$$
E_{ij}(r)=\sqrt{p_i p_j}\operatorname{Tr}(\sigma_i\rho_r\sigma_j).
$$
Diagonal entries are constant, identity–Pauli entries real and odd, and distinct nonidentity off-diagonals purely imaginary and odd by Pauli multiplication. Thus $E(-r)=J\overline{E(r)}J$ for $J=\operatorname{diag}(1,-1,-1,-1)$, proving entropy evenness without restricting the direction to a Pauli axis. The center gives $1-H(p)$, and the pure endpoint gives zero since the joint dilation output is pure. This proves (1).

For any multiqubit Pauli mixture, even with correlated probabilities, take $\rho_r=(I+rP)/2^n$ for any nonidentity Hermitian Pauli string $P$ with zero trace. The receiver loss is $g(|\lambda_P|r)$ by the equal multiplicities of the two eigenvalues of $P$, where $\lambda_P$ is its channel eigenvalue. Conjugating the input by a Pauli anticommuting with $P$ reverses $r$ and conjugates the complementary matrix by diagonal commutation signs. Hence arbitrary bias cannot outperform **both** the maximally mixed input and the normalized single-check projector. This corollary does not cover simultaneous variation of many correlations.

## 3. Strict superadditivity at the two proposed points

The code, general rate and strict-gain regions are already in Sidhardh et al., Eqs. (11)–(12) and Fig. 6. Tracing the reference of their first code leaves the equal mixture on the two $ZZ=+1$ words, since the two conditional reference vectors are orthogonal with equal norms. Our two computations are certified evaluations of that rate at the proposal's parameters.

Use probabilities in order $I,X,Y,Z$. Encode the maximally mixed logical qubit on the span of $|00\rangle,|11\rangle$, stabilized by $ZZ$. Label an error by binary flip and phase strings $x,z$ of length two. Its syndrome is $x_1\oplus x_2$. The coset modulo the stabilizer is labeled by $(x_1,x_2,z_1\oplus z_2)$. Write $Y$ and $C$ for these random labels. Distinct cosets give orthogonal joint states with the purifying reference, while each syndrome has a maximally mixed logical output. Thus the achieved rate per use equals $(1+H(Y)-H(C))/2$.

To match Eq. (12) explicitly, write $p=(a,b,c,d)$ and group Pauli pairs modulo $ZZ$. The eight coset masses are
$$
 a^2+d^2,\ 2ad,\ b^2+c^2,\ 2bc,\ ab+cd,\ ab+cd,\ ac+bd,\ ac+bd .
$$
The odd syndrome has probability $2(a+d)(b+c)$. Expanding the entropy rate with these masses gives their expression in bits per channel use, with $0\log 0=0$. We contribute the interval evaluations and the radial comparison to the optimized input.

| $p$ | $1-H(p)$ | achieved bits/use |
|---|---:|---:|
| $(.700,.280,.010,.010)$ | $(-.007299,-.007298)$ | $(.00215382,.00215383)$ |
| $(.684,.300,.008,.008)$ | $(-.007328,-.007327)$ | $(.00133283,.00133284)$ |

The attached rational checker bounds natural logs by summing the odd series for $2\operatorname{atanh}((x-1)/(x+1))$ after scaling to $1\le x\le2$. It caps the tail by a geometric series. These positive rates exceed (1), giving $Q^{(1)}(\Lambda_p^{\otimes 2})>2Q^{(1)}(\Lambda_p)$ and positive capacity by the coherent information coding theorem. The examples were supplied by the proposal, and the new comparison is with the optimized one-use value. We make no claim of optimality of the two-use input.

## Sources

- [Bausch and Leditzky, v1, Eq. (32)](https://arxiv.org/pdf/1910.00471v1)
- [Sidhardh, Alimuddin and Banik, v2, Eqs. (8), (11)–(12) and Fig. 6](https://arxiv.org/pdf/2201.03958v2)

- [PC-90489](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90489)
- [Proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647)
- [1] [Proposal review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647#issuecomment-7880578700)
- [2] [Frenkel, Integral formula for quantum relative entropy implies data processing inequality](https://arxiv.org/abs/2208.12194)
- [3] [Special-case independent-noise calculation in review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299)
- [4] [Depolarizing comparison, Supplement Proposition S1](https://arxiv.org/abs/2612.25093)
- [5] [Devetak, The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/abs/quant-ph/0304127)
- [6] [Pauli problem and known results](https://qiqc-op.com/problem/op_43d4aca67bd52554/)
