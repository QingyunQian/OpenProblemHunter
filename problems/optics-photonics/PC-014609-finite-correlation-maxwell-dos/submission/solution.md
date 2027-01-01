# PC-14609 · A finite-order vector scattering expansion with a uniform error bound for the bulk photonic DOS

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Recurrent scattering and coherent reflection at a three-dimensional amorphous photonic gap](https://openrsi.foundation/openrsi-physics/commons/p/PC-014609/)

**Partial result**

For silicon in air, statistics of the phase indicator through order 200n determine an explicit approximation to the bulk Maxwell DOS in every Lipschitz frequency window away from zero, with a certified O(1/n) error uniform over all stationary networks. The expansion uses transverse vector propagators, keeps repeated visits, and has no fitted parameters. The same estimate bounds the difference between networks with equal finite-order statistics.

The bound is designed for convergence and can require many correlations for fine resolution. It neither evaluates the network statistics numerically nor identifies the DOS ratio with the direct transmission factor. Pointwise recovery requires additional regularity.

## A finite-correlation estimate

Let $b=1/\varepsilon$ be the reciprocal relative permittivity on $\mathbb R^3$, with $b_-\le b\le b_+$. Use the magnetic Maxwell operator
$$
 H=\nabla\times b\,\nabla\times
$$
defined by its closed form on transverse fields. Its spectral variable is $(\omega/c)^2$. Write $\tau$ for expected trace per unit volume. For a continuous compactly supported frequency window $f$ away from zero the desired integrated DOS is $\tau[f(c\sqrt H)]$. The homogeneous normalization for index $n_0$ is
$$
 I_0=\frac{n_0^3}{\pi^2 c^3}\int_0^\infty f(\omega)\omega^2\,d\omega
$$
from the two transverse polarizations. For nonnegative nonzero $f$ divide both the estimate and its error by $I_0$ to obtain the normalized observable. The frequency window can be placed anywhere in the proposed gap regime.

Fix any length $\ell>0$. Put
$$
 \beta=\frac{b_++b_-}{2},\quad q=\frac{b_+-b_-}{b_++b_-},\quad
 C_*=\frac{1}{4\pi(\ell^2\beta)^{3/2}},\qquad
 g(y)=\frac{f((c/\ell)\sqrt{1/y-1})}{y^2}
$$
on $0<y\le1$, extended by zero at zero. Write $B=\|g\|_\infty$ and $L_g$ for its Lipschitz constant. These are finite for a Lipschitz window supported in a compact subinterval of positive frequencies.

For the index pair $1,3.6$, $q=299/349<6/7$. For each integer $n\ge2$ the formula below gives a sum $Z_n$ from statistics through order $200n$, satisfying
$$
 \boxed{\quad
 |\tau[f(c\sqrt H)]-Z_n|
 \le C_*\left[
 \frac{\pi^4(1+\pi^4)}{64(1-q)^2}\frac{L_g}{n}
 +3B\,8^{-2n}\right].
 \quad} \tag{1}
$$
In particular any two stationary silicon networks with identical phase correlation functions through order $200n$ differ by at most twice the right side. No decorrelation, weak-scattering or independent-rod hypothesis is used. The constants are conservative.

## Vector multiple scattering

On the transverse space set
$$
 A=(1+\ell^2\beta\,\nabla\times\nabla\times)^{-1},\quad
 P=\ell\sqrt\beta\,\nabla\times A^{1/2},\quad
 V=b/\beta-1,\qquad K=P^*VP .
$$
All translation-invariant factors are specified by replacing the curl by $i\xi\times$ in Fourier space, on the transverse plane. Multiplication by $V$ acts on all components. The form factorization of $1+\ell^2H$ implies
$$
 Y=(1+\ell^2H)^{-1}=\sum_{j\ge0} F_j,\qquad
 F_j=(-1)^j A^{1/2}K^j A^{1/2}.
$$
Indeed $\|P\|\le1$ and $\|K\|\le q<1$. The expansion is on the negative spectral axis to keep this strict contraction in a high-contrast medium.

For $r\ge2$ and $M\ge0$ write
$$
 Z(r,M)=\sum_{j_1+\cdots+j_r\le M}
          \tau(F_{j_1}\cdots F_{j_r}).
 \tag{2}
$$
Each trace closes a sequence of vector propagators. A term of total degree $m$ uses $m$ factors of $V$, hence only the $m$-point moment of $V$ and lower orders. For two phases these are linear combinations of moments of the phase indicator. In particular there is no exclusion of returns. For example the $K^3$ piece has $P^*V(PP^*)V(PP^*)VP$, with the third scatterer allowed to belong to the same rod as the first. All multipoint correlations enter before any averaging over the network. The formula can be used in operator form without assigning pointwise values to a singular dyadic Green function.

Here are details justifying the traces and the statistical prescription. Extend transverse operators by zero on the gradient subspace. With $\chi$ the unit cube indicator use $\tau(B)=\mathbb E\operatorname{Tr}(\chi B\chi)$ for positive covariant operators and $\|B\|_2^2=\tau(B^*B)$. This norm equals the expected squared Hilbert–Schmidt norm of $B\chi$ under a square root. It is unchanged by adjoint. In fact dividing the output into unit cubes and translating each term interchanges the input and output cubes in the sum. This gives the two-sided ideal bounds for bounded covariant multipliers, and Cauchy–Schwarz in the localized trace gives $|\tau(UV)|\le\|U\|_2\|V\|_2$. Cyclicity for two such factors follows by polarization of the adjoint identity.

The Fourier integral $2\int(1+\ell^2\beta|\xi|^2)^{-2}\,d^3\xi/(2\pi)^3$ equals $C_*=\tau(A^2)$. Hence
$$
 \|F_j\|\le q^j,\qquad \|F_j\|_2\le q^j\sqrt{C_*}.
$$
For the latter, first use bounded Fourier support for $A$ so its square root also has finite trace-square norm. Cycling factors and applying Cauchy–Schwarz gives
$\|A^{1/2}K^jA^{1/2}\|_2^2
=\tau(A K^j A K^j)\le q^{2j}\tau(A^2)$.
Here $K$ stays fixed. Remove the cutoff by strong convergence and lower semicontinuity of localized positive traces, obtained by summing over a basis. The series for $Y$ therefore converges in both norms, with $\tau(Y^2)\le C_* /(1-q)^2$.

To see explicitly that the finite traces in (2) depend only on the stated moments, first retain finitely many localized diagonal matrix elements in a basis of the cube. In each matrix element insert deterministic finite-rank projections tending strongly to the identity on each side of every $V$. The resulting factors of $V$ are integrals against products of two $L^2$ functions, hence against $L^1$ weights. Their expected products use the given correlation functions by Fubini. Strong convergence and the uniform operator bounds remove these projections in each matrix element. Finally the diagonal series is absolutely integrable by the same localized Hilbert–Schmidt Cauchy–Schwarz estimate, using two of the $F_j$ factors. This prescription specifies the limits for discontinuous two-phase fields as well.

For $1<t<1/q$, weighting each omitted term by $t^{\sum j_i-M}>1$ gives
$$
 |\tau(Y^r)-Z(r,M)|
 \le C_*\,t^{-M}(1-tq)^{-r}. \tag{3}
$$

## From negative-axis data to a window on the physical spectrum

Set $m=2n-2$, $M=200n$. Convolve the even periodic function $g((1+\cos\theta)/2)$ with the nonnegative kernel
$$
 \left(\frac{\sin(ns/2)}{\sin(s/2)}\right)^4,\qquad -\pi\le s\le\pi ,
$$
normalized to integral one. Write the resulting even trigonometric polynomial as $p_m((1+\cos\theta)/2)$, with $p_m(y)=\sum_{j=0}^m a_j y^j$. The promised answer is
$$
 Z_n=\sum_{j=0}^{m} a_j Z(j+2,M).
$$
The unnormalized kernel has integral at least $32n^3/\pi^4$ by restricting to $|s|\le1/n$. Its first absolute moment is at most $(1+\pi^4)n^2$ by using $\min(n^4,\pi^4/|s|^4)$. Since the angular function has Lipschitz constant at most $L_g/2$,
$$
 \|p_m-g\|_\infty\le\frac{\pi^4(1+\pi^4)}{64n}L_g .
$$
Multiply by $\tau(Y^2)$ for the first error in (1), since $f(c\sqrt H)=Y^2g(Y)$.

The cosine coefficients are bounded by $2B$. The polynomial $T_j(2y-1)$ for $\cos(j\theta)$ has sum of absolute coefficients at most $7^j$ by the Chebyshev recurrence, since $2(2y-1)$ has coefficient sum six in absolute value. Thus $\sum|a_j|\le3B7^m$. Take $t=q^{-1/2}$ in (3). The remaining error is at most
$$
 3BC_* 7^m q^{100n}(1-\sqrt q)^{-2n}
 \le 3BC_*\,8^{-2n},
$$
since $(1-\sqrt q)^{-1}<14$ and $98q^{50}<1/8$ by $(7/6)^5>2$. This proves (1).

## Remaining comparison

The result applies to a smeared bulk DOS. Taking very narrow windows raises $L_g$ and the required order. Only the multiple-scattering truncation and frequency-window approximation are bounded here. Estimating the input correlations and numerical quadrature would require their own errors. In [1] the factor $T_0$ controls creation of diffuse photons and is compared empirically with normalized DOS. Equation (1) alone cannot justify identifying them. A separate boundary-transport calculation and a quantitative comparison with [1,2] remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014609/)

[1] Scheffold et al., [arXiv:2204.07774](https://arxiv.org/pdf/2204.07774), direct reflection discussion, Eq. (4) and Fig. 4(c).

[2] Aguilar Uribe et al., [Strong suppression of the photonic density of states in three-dimensional disordered silicon networks](https://arxiv.org/abs/2609.00432).

## Prior work on this problem

The 2022 paper uses a phenomenological direct-reflection factor. The later 3D study reports strong DOS suppression. No matching solution was found in the issue search.
