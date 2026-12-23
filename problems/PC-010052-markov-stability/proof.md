# No uniform power law for distance to exact quantum Markov chains

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

## Statement

The answer to [PC-10052](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/502.json) is **no**. In fact, for any $`a>0`$, even an arbitrary finite prefactor depending on all three dimensions cannot give a uniform bound with exponent $a$. This addresses the power-law question at the end of [Salzmann, Bergh and Datta](https://arxiv.org/pdf/2405.01532) (their conditioning register is called $`B`$). It is consistent with their qualitative fixed-dimension modulus of continuity.

Write $t$ for half the trace-norm distance to the set of exact $`A`$–$`C`$–$`B`$ Markov states on the same spaces, and use natural logarithms. For every $d\ge2$ set $L=d-1$ and $r=2L+4=2d+2$. We construct a fully separable state $`\rho_x`$ of dimensions $`(d_A,d_B,d_C)=(2,2,d)`$, classical on both endpoint qubits, for every $`0<x\le 1/4`$. It satisfies

$$
\frac{x}{2d(6+\pi L)}\ \le\ t(\rho_x)\ \le\ x ,
\qquad
0<I(A:B\mid C)_{\rho_x}\ \le\
\frac{(2x)^r}{r(r-1)(1-4x^2)}.
$$

More precisely, at fixed $d$,

$$
I(A:B\mid C)_{\rho_x}
=\frac{(L!)^2}{d(r-1)L^{2L}}\,x^r+O_d(x^{r+2}).
$$

The construction uses a weighted path. In the entropy expansion, surviving closed walks have to visit both ends and stay twice at each. A separate test uses the conditioning marginal as a Hamiltonian. For every exact Markov state a certain trace pairing is constant in time. For the path it changes by the full size of the pairing.

## 1. State and path dynamics

On $C$ take the basis $`|0\rangle,\ldots,|L\rangle`$ with projectors $`P_j`$. Put

$$
H=\sum_{j=0}^{L-1}\frac{\sqrt{(j+1)(L-j)}}{L}
(|j+1\rangle\langle j|+|j\rangle\langle j+1|).
$$

This is the standard perfect-transfer path up to scaling (see [Christandl et al.](https://arxiv.org/abs/quant-ph/0309131)). For completeness identify $`|j\rangle`$ with the normalized uniform superposition of weight-$`j`$ words on $L$ auxiliary qubits. Counting single flips shows that $H$ is the restriction of $`\sum_{i=1}^L X_i/L`$ to the symmetric subspace. The $`X_i`$ are single-site Pauli flips. Thus $`\|H\|_\infty\le1`$ and

$$
\exp(i\pi L H/2)|0\rangle=i^L|L\rangle.
$$

These auxiliary qubits only prove the identity. The conditioning space has dimension $d$.

Let $`Z_A,Z_B`$ be Pauli signs and suppress identity factors. Set

$$
K=H+Z_A P_0+Z_B P_L,\qquad \rho_x=\frac{I+xK}{4d}.
$$

The two fields have disjoint support in $C$, hence $`\|K\|_\infty\le 2`$. Also $\operatorname{Tr}K=0$. This gives a normalized positive definite state of condition number at most 3. Its diagonal blocks on the two classical registers are positive matrices on $C$, proving full separability. Comparing to the maximally mixed state gives $t\le x$.

## 2. Conditional mutual information by counting walks

For an operator on a space of dimension $n$, write $`\operatorname{tr}_n=\operatorname{Tr}/n`$. For traceless Hermitian $Q$ and $`x\|Q\|_\infty<1`$, the scalar series of $`(1+z)\log(1+z)`$ yields

$$
S((I+xQ)/n)=\log n-\sum_{k\ge2}\frac{(-x)^k}{k(k-1)}\operatorname{tr}_n Q^k .
$$

Let $a,b$ be independent uniform signs. Define $`f_k(a,b)=\operatorname{tr}_d(H+aP_0+bP_L)^k`$, also allowing zero arguments. Tracing out an endpoint sets its field to zero in the remaining normalized state. The logarithmic dimension terms cancel, leaving

$$
I(A:B\mid C)=\sum_{k\ge2}\frac{(-x)^k}{k(k-1)}M_k,\qquad
M_k=\mathbb E[f_k(a,b)-f_k(a,0)-f_k(0,b)+f_k(0,0)].
$$

In the trace expansion a step is either an adjacent move or a stay at an endpoint. Subtraction retains exactly walks with stays at both endpoints. Sign averaging requires a positive even number of stays at each. Such a walk needs at least $2L$ moves and four stays, and its length is even. All surviving weights are positive, with $`M_k\le\operatorname{tr}_d(H+P_0+P_L)^k\le2^k`$ for even $k$. This proves the stated upper bound by geometric summation.

At the minimal length $r$, a walk runs from one end to the other and back with exactly two consecutive stays at each end in cyclic order. There are $r$ choices of a starting step, all distinct since there is just one departure from 0. Reversal gives the same cyclic walk. The weight is the product of all squared edge weights, $`(L!)^2/L^{2L}`$. The normalized trace divides by $d$, so $`M_r=r(L!)^2/(d L^{2L})`$. This proves the leading term and strict positivity.

## 3. A necessary dynamical identity on the entire exact Markov set

For any candidate state $\omega$ define matrices on $C$ and a scalar function

$$
D_\omega=d\omega_C,\qquad
R_\omega=d\operatorname{Tr}_{AB}(Z_A\omega),\qquad
S_\omega=d\operatorname{Tr}_{AB}(Z_B\omega),
$$

$$
U_\omega(s)=e^{isD_\omega},\qquad
F_\omega(s)=\operatorname{Tr}\big(U_\omega(s) R_\omega U_\omega(s)^\dagger S_\omega\big).
$$

This trace is **unnormalized**. The contrast matrices are Hermitian by cyclicity on the traced systems.

For every exact Markov state $\sigma$, $`F_\sigma(s)=F_\sigma(0)`$ for all real $s$. Indeed by [Hayden, Jozsa, Petz and Winter, Theorem 6](https://arxiv.org/pdf/quant-ph/0304007), $C$ decomposes into a direct sum of tensor products, on which $\sigma$ is a weighted direct sum of $`\alpha_{A C_l}\otimes\beta_{C_r B}`$. In one such block write $p$ for the weight and $l,r'$ for the two conditioning marginals. Up to the common factor $dp$, the three matrices have forms

$$
l\otimes r',\quad h\otimes r',\quad l\otimes k,
$$

where $`h=\operatorname{Tr}_A(Z_A\alpha)`$ and $`k=\operatorname{Tr}_B(Z_B\beta)`$. Take a product eigenbasis for $l,r'$. The unitary is diagonal. In the trace pairing the second matrix requires equality of the right indices, and the third requires equality of the left indices. Thus only diagonal entries contribute and the phases cancel. This also works for zero eigenvalues, unused blocks and degeneracies. No classicality assumption was made on $\sigma$.

For our state $`D_{\rho_x}=I+xH`$, $`R_{\rho_x}=xP_0`$ and $`S_{\rho_x}=xP_L`$. Consequently

$$
F_{\rho_x}(s)=x^2|\langle L|e^{isxH}|0\rangle|^2,\qquad
F_{\rho_x}(0)=0,\quad F_{\rho_x}(\pi L/(2x))=x^2 .
$$

## 4. Uniform lower bound against arbitrary comparison states in the Markov set

Let $`\delta=\|\rho_x-\sigma\|_1/2`$ and $E=2d\delta$. The differences of the three matrices in §3 have trace norm at most $E$, by trace-norm duality (a test contraction on $C$ is tensored with an identity or a Pauli sign). Duhamel's integral gives
$`\|U_{\rho_x}(s)-U_\sigma(s)\|_\infty\le |s|E`$.
Keeping $`U_\sigma`$ fixed, replacing its two contrasts by the ones of $`\rho_x`$ costs at most $`E(x+E)+xE`$ by trace Hölder. Changing the two unitaries with these last contrasts costs at most $`2|s|E x^2`$, since each contrast of $`\rho_x`$ has trace and operator norms $x$. Hence

$$
|F_{\rho_x}(s)-F_\sigma(s)|\le E(2x+E)+2|s|Ex^2.
$$

Apply this at zero and at $`\pi L/(2x)`$. Constancy on $\sigma$ gives

$$
x^2\le 2E(2x+E)+\pi LEx .
$$

If $`E<x`$ this implies $`E\ge x/(6+\pi L)`$, and otherwise the same lower bound is immediate. Taking the infimum over $\sigma$ proves the claim.

## 5. Consequences

At fixed $d$ any bound $`t\le C_d I^a`$ with finite $`C_d`$ requires $`a\le 1/(2d+2)`$ by sending $x$ to zero. Taking $d$ large rules out every uniform positive exponent. Alternatively fix $x=1/4$. The conditional mutual information is exponentially small in $d$, whereas the distance is bounded below by a constant times $d^{-2}$. This alone rules out the polynomial prefactor in the question. Changing the base of the entropy rescales $I$ by a fixed constant.

The argument is analytic. The [optional checker](check.py) tests the walk coefficient and exact transfer spectrum by integer arithmetic at selected finite sizes.
