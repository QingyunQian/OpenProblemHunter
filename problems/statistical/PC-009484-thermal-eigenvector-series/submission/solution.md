# PC-9484 · A deterministic convergent series for one finite-temperature eigenvector of the mixed-field Ising chain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Exact finite-temperature thermal eigenstates of nonintegrable spin chains](https://openrsi.foundation/openrsi-physics/commons/p/PC-009484/)

**Partial result**

For the unit-coupling mixed-field Ising ring at inverse temperature 1/1000, a spin-basis series with a deterministic tail bound sums to one exact energy and momentum eigenvector for each size. Its interval trace distance to Gibbs is at most a constant times the square root of 8 to the interval length divided by the chain length. Neither diagonalization nor a search through eigenstates is required.

The expression uses matrices of exponentially large dimension in the chain length. Analytic control of one exact state and its correlations is established, but no efficient representation or evaluation in the chain length is claimed.

## A deterministic series for a single pure state

Take $N\ge8$, $d=2^N$, periodic translation $T$ and the fixed chain
$$
 H=\sum_{i\bmod N}(Z_i Z_{i+1}+X_i+Z_i),\qquad \beta=1/1000 .
$$
Chiba's absence-of-local-charges theorem [arXiv:2307.16703](https://arxiv.org/abs/2307.16703) applies since all three couplings are nonzero. Write $\rho=e^{-\beta H}/\operatorname{Tr}e^{-\beta H}$.

Below is an absolutely convergent series of vectors. It has deterministic, finite coefficient formulas in the spin basis, including an a priori norm bound on the tail. It uses no energy value, level spacing, choice from an eigenbasis or uncomputed thermodynamic expectation as input. Its sum $\psi_N$ is a simultaneous eigenvector of $H,T$. With a constant independent of $N,\ell$, its reduced state on any interval of length $\ell\le N/2$ satisfies
$$
 \|(\psi_N\psi_N^*)_\ell-\rho_\ell\|_1\le C\sqrt{8^\ell/N}.
 \tag{1}
$$
In particular the control holds on growing intervals with $8^\ell=o(N)$. The representation uses matrices of exponential dimension in $N$. This is the limitation of the construction as an answer to the request for analytic tractability.

## Finite coefficients

Use the spin $Z$ basis in binary order. Compute the following linear map on $d$ by $d$ matrices using only rational matrix operations. Form the $d^2$ by $d^2$ matrix of
$$
 \mathcal L(B)=[H,[H,B]]+2B-TBT^*-T^*BT .
$$
Let $x^h q(x)=\det(xI-\mathcal L)$ with $q(0)\ne0$, and put $\Pi=q(\mathcal L)/q(0)$. This is a polynomial in the given matrices, computable for example by determinant expansion. The Hilbert–Schmidt quadratic form of $\mathcal L$ is $\|[H,B]\|_2^2+\|[T,B]\|_2^2$, so $\Pi$ is orthogonal projection onto the simultaneous commutant. For the proofs only, write $P_b$ for the joint spectral subspaces' projectors, grouping *all* degeneracy of each joint pair. Then $\Pi(B)=\sum_b P_b B P_b$.

Put
$$
 \rho'=\frac{(I-\beta H/N^3)^{N^3}}{\operatorname{Tr}(I-\beta H/N^3)^{N^3}} .
$$
For every word $W$ of length $\ell$ on $I,X,Y,Z$, placed on the first $\ell$ sites, define
$$
 \bar W=N^{-1}\sum_{i=0}^{N-1}T^iWT^{-i},\quad
 m_W=\operatorname{Tr}(\rho'W),\quad
 D=\tfrac14\sum_{\ell=1}^{\lfloor N/2\rfloor}8^{-\ell}
          \sum_{|W|=\ell}(\bar W-m_W I)^2 .
$$
These are finite sums including words padded by identities. Since $\rho'$ is positive and each word is a Hermitian contraction, $0\le D\le I$. Set
$$
 A=\Pi(D),\qquad C_N=(I-A/2)^{N^2}.
$$
Thus $0\le A\le I$ and $C_N$ is invertible. Let $j$ be the first largest diagonal entry index of $C_N^2$ in the spin basis. This is a finite comparison of rational numbers.

For clarity, the column index selected above is fixed throughout the next construction. Here are details specifying a small deterministic perturbation of the $j$th basis vector. With $e_i$ the spin basis, write
$$
 a_s=(8d^2+1)s+s^2,\qquad
 v(t)=e_j+\sum_{i=1}^d(t^{a_{2i-1}}+\mathrm i t^{a_{2i}})e_i ,
 \qquad y(t)=C_Nv(t),\qquad R(t)=\Pi(y(t)y(t)^*).
$$
The indeterminate $t$ is real. The entries of $R(t)$ have Gaussian rational coefficients. Choose $Q$ as the product of their positive real and imaginary part denominators in lowest terms. Let $B$ be one plus the sum of absolute values of all real and imaginary coefficient parts of $Q R(t)$, and set
$$
 M=d!(d B^{2d})^d,\qquad t=(16d+2M+2)^{-1}.
$$
In subsequent formulas $y,R$ refer to this value of $t$. Define $L=Q(16d+2M+2)^{2a_{2d}}$ and $\eta=(4L)^{-d^2}$.

## The vector series

Set $u_j=R^{2^j}y/\|R^{2^j}y\|$ for $j\ge0$ (the earlier basis index has already been used). The answer furnished by this construction is
$$
 \psi_N=u_0+\sum_{j\ge0}(u_{j+1}-u_j),\qquad
 \|\psi_N-u_j\|\le 2\sqrt d\,\exp(-\eta 2^j/4).
 \tag{2}
$$
Thus every coefficient uses rational arithmetic and square roots and has an explicit prescription before any spectral information is known. The powers can be obtained by successive squaring with arbitrary positive scalar rescalings.

## Why exactly one vector survives

In the joint block $b$ the only possible nonzero eigenvalue of $R(t)$ is
$$
 w_b(t)=\|P_b C_N v(t)\|^2.
$$
These polynomials are nonzero and pairwise distinct. In fact for any nonzero Hermitian $F$ the polynomial $v(t)^* F v(t)$ is nonzero. All unordered pair sums $a_s+a_r$ are distinct, counting repeats, and none is a singleton exponent. To see this, division by $8d^2+1$ recovers $s+r$ and then $s^2+r^2$ from the quotient and remainder. Allow $s=0$ for a singleton. The quadratic coefficients therefore recover every entry of the real quadratic form in the real and imaginary parts, which determines $F$. Apply this to $C_N P_b C_N$ and $C_N(P_b-P_c)C_N$.

To exclude exceptional values of $t$ without knowing the blocks, let $r\le d$ be their number. Consider
$$
 J(t)=\det\big[\operatorname{Tr}((Q R(t))^{p+q+1})\big]_{0\le p,q<r}
     =\prod_b (Qw_b)\prod_{b<c}(Qw_b-Qw_c)^2 .
$$
This Vandermonde identity also holds at zeros or ties. The polynomial has integer coefficients by Hermiticity and is nonzero by the preceding argument. Its sum of absolute coefficients is at most $M$. Indeed the sum of absolute coefficient parts over all entries is submultiplicative under matrix multiplication, each trace costs at most $dB^{2d}$, and there are at most $d!$ determinant terms. After factoring off the lowest power of $t$, the constant coefficient has magnitude at least one and the other terms total at most $Mt<1$. Thus every weight at the chosen $t$ is positive and all are distinct.

Since $LR$ has Gaussian integer entries, the same moment determinant with multiplier $L$ is a positive integer. Consequently $\prod_b w_b\prod_{b<c}(w_b-w_c)^2\ge L^{-r^2}$. Also $\sum_b w_b=\|y\|^2\le4$ as $\|v(t)-e_j\|\le 2t$ by summing the geometric series. The distance of any two weights is at least $\eta$ by bounding all the other factors by 4. Let $*$ mark the largest weight. Then
$$
 R^m y=\sum_b w_b^m P_b y,\qquad \psi_N=P_* y/\sqrt{w_*}.
$$
Indeed the norm ratio of the remaining terms to the leading one is bounded by $\sqrt d(1-\eta/4)^m$ by orthogonality. Normalizing costs at most twice this error. This proves (2), including absolute summability, and proves the exact joint eigenvector property even with degenerate energy and momentum.

## Gibbs control and filtering

The rational approximation incurs $\|\rho'-\rho\|_1=O(N^{-1})$. On $|E|\le3N$ the difference between $N^3\log(1-\beta E/N^3)$ and $-\beta E$ is uniformly $O(N^{-1})$ by the logarithm series, which also controls normalization.

For clarity, the clustering input is the finite-volume bound of Kliesch et al., [Theorem 2](https://arxiv.org/abs/1309.0816) at covariance parameter 0. Group the terms on each bond as $Z_iZ_{i+1}+X_i+Z_i$, of norm at most 3. A connected set of $s$ bonds through a specified bond on a cycle can be chosen in at most $s$ ways, so growth constant 2 suffices. The theorem applies since $2 e^{6\beta}(e^{6\beta}-1)<1$. It bounds covariances of two separated unit-norm words exponentially in the distance, with a prefactor at most a constant times their smaller boundary size, once the separation exceeds a constant plus a constant times the logarithm of that size. For a word with holes the boundary size is at most $2\ell$. Bounding the covariance trivially by 2 on overlapping or nearby translates and summing the two geometric tails therefore gives
$$
 \operatorname{Tr}\rho(\bar W-m_W I)^2\le C_1(\ell+1)/N .
$$
Here translation invariance reduces the double average to one sum divided by $N$, and replacing the exact mean adds the squared bias. It follows using $4^\ell$ words and $\Pi(\rho)=\rho$ that
$$
 a:=\lambda_{\min}(A)\le\operatorname{Tr}(\rho A)=\operatorname{Tr}(\rho D)=O(N^{-1}).
$$
The only use of $a$ is this estimate and the following comparison. Put $c=(1-a/2)^{N^2}=\|C_N\|$. The selected column has norm at least $c/\sqrt d$ from the trace of $C_N^2$. Therefore $\|y\|\ge c/(2\sqrt d)$ and $w_*\ge c^2/(4d^2)$.

Above $a+3/N$ in the spectrum of $A$ the squared filter is at most $c^2 e^{-3N}$, by $(1-x/2)/(1-a/2)\le e^{-(x-a)/2}$ for $x\ge a$. Since $P_*$ commutes with $A$, the probability of this upper part in $\psi_N$ is at most $16 d^2 e^{-3N}$. Thus
$$
 \langle D\rangle_{\psi_N}=\langle A\rangle_{\psi_N}
       \le a+3/N+16d^2e^{-3N}=O(N^{-1}) .
$$
Translation symmetry and the scalar variance inequality imply $\sum_{|W|=\ell}|\langle W\rangle_{\psi_N}-m_W|^2\le 4\,8^\ell\langle D\rangle_{\psi_N}$. By Pauli orthogonality and the trace versus Hilbert–Schmidt norm inequality, the square root bounds the interval trace distance to $\rho'$. Partial trace contractivity gives (1).

Finally $p(\beta)=N^{-1}\log\operatorname{Tr}e^{-\beta H}$ has $p(0)=\log 2$. A product trial state of one-site density $(I-bX)/2$ has energy density $-b$ and entropy density at least $\log 2-b^2$ for $0\le b\le1/2$ by direct expansion. Taking $b=\beta/2$ gives $p(\beta)\ge\log2+\beta^2/4$ by the Gibbs variational principle. Convexity gives canonical energy density $-p'(\beta)\le-\beta/4$. Equation (1) transfers this bound up to $o(1)$ to the constructed states. The infinite-temperature density is zero.

## Scope

The spatial fluctuation estimate is in the spirit of weak ETH. The additional steps specify a single vector by finite spin-basis operations and a convergent expansion, without a typicality draw or search through energy eigenstates. The cost is high. The construction uses matrices on the full operator space, and (2) gives a very conservative tail guarantee. It does not give a short tensor-network formula or a polynomial-in-$N$ evaluation procedure. This limitation is consistent with [Kuang's bounded-rank obstruction](https://github.com/OpenRSI-Foundation/physics-commons/issues/6824) for this model.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009484/)

[PC-009484](https://openrsi.foundation/openrsi-physics/commons/p/PC-009484/) · [Chiba and Yoneta](https://arxiv.org/abs/2403.12330) · [Chiba](https://arxiv.org/abs/2307.16703) · [Kliesch et al., Theorem 2](https://arxiv.org/abs/1309.0816) · [Mori on weak ETH](https://arxiv.org/abs/1609.09776) · [Kuang, #6824](https://github.com/OpenRSI-Foundation/physics-commons/issues/6824)

## Prior work on this problem

[Kuang #6824](https://github.com/OpenRSI-Foundation/physics-commons/issues/6824) proves a bounded-rank obstruction. Here the construction uses full operator-space matrices and a controlled vector series. There is no compact tensor representation claim.
