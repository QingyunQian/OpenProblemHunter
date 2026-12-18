# Certified trace-distance and bath-interpolation bounds for the fermionic hybridization expansion (partial result)

This **partial result** equips the established fermionic hybridization expansion with explicit normalized trace-distance truncation certificates, a quadratic-coupling bath-interpolation stability bound, an explicit computational cost scaling estimate, and a direct continuum evaluation on a broad flat-band bath ($2W = 2T$) at intermediate coupling. Work at $0<\beta<\infty$ in grand energies (subtract $\mu N$). The impurity Hamiltonian $H$ is any finite number-conserving interacting matrix. Write the tunnelling as $V=d^\dagger T c+c^\dagger T^\dagger d$ with impurity modes $d$, reservoir modes $c$, and bath one-body Hamiltonian $h$. Assume square-integrable form factors, so the matrix measure $J=T\,dP_h T^\dagger$ has finite mass. No gap, small hybridization, or bound on the impurity interaction is needed.

**What is standard vs. what is new:**
- **Standard background:** The all-order fermionic hybridization expansion itself ([Werner and Millis](https://arxiv.org/abs/cond-mat/0607136)), together with convergence and factorial tails via standard bounded-perturbation (Duhamel, Schatten Hölder, Peierls–Bogoliubov) estimates.
- **New contributions:** (1) The explicit normalized trace-distance certificate with positive-cone projection (controlling both truncation $r$ and quadrature error $\eta$); (2) the marked-line bath-interpolation trace-distance bound with quadratic coupling dependence $\lambda^2$ certifying finite-mode bath discretizations and high-frequency cutoffs; and (3) the direct continuum hybridization-series implementation using Duffy–Gauss–Jacobi ordered-simplex quadrature and Wick determinants, benchmarked on a broad flat-band continuum against independent Matsubara and 200-mode bath exact-diagonalization references.

## Ordered system matrices

Put $D=H+d\Gamma(h)$ (with identities understood), $Z_0=\operatorname{Tr}e^{-\beta D}$. For an impurity observable $A$ define
$$
R_n(A)=\frac{(-\lambda)^n}{Z_0}\int_{\beta>t_1>\ldots>t_n>0}
\operatorname{Tr}\!\left(Ae^{-(\beta-t_1)D}V e^{-(t_1-t_2)D}\cdots V e^{-t_nD}\right)d^nt.
$$
Initially take finite reservoirs. Expand each vertex as an ordered pair $d_i^\dagger b_i$ or $b_i^\dagger d_i$, $b=Tc$. Move the bath letters to the right retaining their order and the sign of each odd crossing. Evaluate the remaining impurity product with the displayed free propagation intervals and the free impurity partition denominator. For the bath take the signed sum over pairings in the given order (Wick's rule, equivalently a Pfaffian). At time difference $s\ge0$ the contractions for $b_i,b_j^\dagger$ and $b_i^\dagger,b_j$ respectively are
$$
K_{ij}(s),\quad K_{ji}(\beta-s),\qquad
K(s)=\int\frac{e^{-sx}}{1+e^{-\beta x}}\,J(dx).
$$
Like pairs vanish. This recipe is solely in impurity matrices and scalar integrals. Odd orders vanish. Number-changing test operators have zero final expectation. The desired state has expectations $\sum_n R_n(A)/\sum_n R_n(1)$ by Duhamel expansion. This part uses the established [hybridization expansion](https://arxiv.org/abs/cond-mat/0607136).

## A priori trace-distance certificate

Use $a=\beta|\lambda|\operatorname{Tr}\sqrt{J(\mathbb R)}$. Singular mode pairs diagonalize tunnelling into commuting hoppings with spectra $0,0,\pm s_i(T)$, so $\|V\|=\sum s_i(T)$. Schatten Hölder with the exponents $\beta/t$ for propagation intervals of lengths $t$ bounds each trace **before** splitting into Wick terms by $Z_0\|A\|\|V\|^n$. Thus through order $2m$ the unnormalized matrix error in trace norm is at most
$$
r=\sum_{k>m} a^{2k}/(2k)! \le
\frac{a^{2m+2}}{(2m+2)!}\left(1-\frac{a^2}{(2m+3)(2m+4)}\right)^{-1}
$$
when the parenthesis is positive. The denominator of the exact answer is at least one by convexity and the bath parity flip. For numerical error $\eta$ in trace norm, take the Hermitian part of the output, drop negative eigenvalues and normalize. The positive part changes the matrix by at most $r+\eta$ in trace norm since the exact matrix is positive. Consequently trace distance (half trace norm) is at most $2(r+\eta)$ provided $r+\eta<1$. For already positive output it is at most $r+\eta$. Alternatively minimize trace norm over the positive cone containing the exact matrix with trace at least one, then normalize.

Finite positive atomic approximations with weak convergence including masses give the continuum formula by bounded convergence of the kernels, each finite-order integral and the uniform factorial majorant. There is no infinite bath partition function in the construction. For compact bands, interval subdivision on the closed ordered simplex gives controlled quadrature. Derivatives of order $l$ of $K$ are bounded entrywise by band radius to power $l$ times total trace mass. The finitely many matrix exponentials have explicit derivative bounds from $H$. One may enclose each entry and charge $\sqrt{\dim H_{\rm space}}$ times the Frobenius error to $\eta$. Here the dimension means that of the impurity Hilbert space.

## A second certificate without exponential growth in coupling

For two physical kernels $K_0,K_1$ the **normalized** states satisfy
$$
D_{\rm tr}(\rho_1,\rho_0)\le
\lambda^2\beta\sum_{ij}\int_0^\beta |(K_1-K_0)_{ij}(s)|\,ds .
$$
To prove this first interpolate finite baths on their direct sum with amplitudes $\sqrt{1-u}\,T_0,\sqrt u\,T_1$. The free kernel is affine. Differentiate the unnormalized ordered series in $u$. In each pairing mark the differentiated line. For fixed ordered endpoints $t>r$, deleting that line leaves the full series in the interpolated bath with two odd impurity letters inserted at $t,r$. Indeed each remaining ordered vertex list has a unique interleaving with these endpoints. Moving the marked bath letters next to each other across whole intervening vertices incurs two odd exchanges per vertex, and moving their pair to the end costs no sign. The endpoint sign depends only on the two vertex types. Wick contraction of the remaining bath fields is exactly the expansion with the inserted impurity letters kept in place. This regrouping is justified even by absolute pair counting on bounded coupling intervals, since $(2k-1)!!/(2k)!=1/(2^k k!)$ and differentiation adds at most a factor $k$.

Divide by the interacting partition ratio. The two resulting ordered correlators for the two orientations are bounded separately by $\|A\|$ by the same Hölder argument now with the **interacting** grand Hamiltonian and norm-one impurity insertions. Differentiating the normalization costs a second copy of the bound. Integration over $t>r$ weights the two kernels by $\beta-s$ and, after reversing the argument, $s$. Sum over indices, integrate in $u$, and take half the dual norm. This proves the inequality, which passes to the continuum as above. Keeping only the marked pair with no other vertices gives the identical bound for the difference of normalized Taylor polynomials through order two (using the free expectations in the quotient derivative).

For example, dropping $|x|>W$ costs at most $\lambda^2\beta\,l\,\operatorname{Tr}J(|x|>W)/W$ for $l$ modes, by integrating the scalar kernel and using positivity of the matrix measure. Rounding energies within $\delta$ costs at most $\lambda^2\beta^3 l\delta\operatorname{Tr}J(\mathbb R)$ since the kernel's energy derivative is bounded by $\beta$. Atomic masses factor into at most $l$ bath orbitals each, giving an alternative finite diagonalization certificate.

## Computational cost estimate at truncation order $2m$

Set $a = \beta|\lambda|\operatorname{Tr}\sqrt{J(\mathbb{R})}$ and let $l$ be the number of coupled impurity modes in an impurity Hilbert space of dimension $D_{\mathrm{imp}} = 2^{n_{\mathrm{imp}}}$. To reach certified unnormalized tail $r_{2m} \le \varepsilon/2$, Stirling's approximation for $a^{2m+2}/(2m+2)!$ requires truncation order
$$
m \sim \left\lceil \frac{e}{2}\,a + \frac{1}{2}\ln\frac{1}{\varepsilon} \right\rceil \qquad \bigl(a = \beta|\lambda|\operatorname{Tr}\sqrt{J}\bigr).
$$
Evaluating all terms through order $2m$ deterministically over the ordered simplex $\beta > t_1 > \dots > t_{2m} > 0$ incurs the following cost factors:
1. **Creation/annihilation orientations & mode labels:** $\binom{2m}{m} l^{2m}$ particle-conserving vertex sequences (collapsing to $2$ alternating sequences when $l=1$ and $H$ is diagonal in $n_1$).
2. **Wick contractions at each time node:** $m!$ explicit Wick pairings if summed individually, or $O(m^3)$ per quadrature node via the exact $m \times m$ bath-kernel determinant $\det[\Delta(t_{2a-1}-t_{2b})]$ (as implemented in `check.py`).
3. **Impurity trace per node:** $O(m D_{\mathrm{imp}}^2)$ operations in the eigenbasis of $H$ (or $O(m D_{\mathrm{imp}}^3)$ via dense matrix exponentials of $H$ on the $2m+1$ propagation intervals).
4. **Ordered-simplex quadrature ($2m$-dimensional integrals):** Changing to smooth Duffy coordinates $t_1 = \beta u_1$, $t_j = t_{j-1} u_j \in [0,\beta]$ with exact $q$-point Gauss–Jacobi quadrature for the simplex Jacobian weight $u_j^{2m-j}\,du_j$ uses $q^{2m}$ quadrature nodes at order $2m$. For a compact band $[-W, W]$ and desired numerical error $\eta_m$, the analytic integrand has derivatives bounded in terms of $\beta(W + \|H\|)$ (modulo analytic poles on the imaginary axis), so $q$ grows modestly with $\beta(W+\|H\|)$ and logarithmically in $1/\eta_m$.

Combining these factors gives total deterministic computational cost
$$
\operatorname{Cost}(2m) = \mathcal{O}\!\left( \binom{2m}{m} l^{2m}\, q^{2m}\, \bigl(m^3 + m D_{\mathrm{imp}}^2\bigr) \right)
$$
(or with $m!$ in place of $m^3$ if pairings are enumerated without determinants). This scales exponentially in $m \sim \frac{e}{2}\beta|\lambda|\operatorname{Tr}\sqrt{J}$, which is why this submission is a **partial result**: the expansion is systematically improvable and practically computable at intermediate coupling when $\beta|\lambda|\operatorname{Tr}\sqrt{J} = \mathcal{O}(1)$ (as demonstrated directly up to order $2m=8$ below), but it does not achieve polynomial complexity in the arbitrarily low-temperature ($\beta \to \infty$) or strong-coupling ($|\lambda| \to \infty$) limits.

## Genuine broad flat-band continuum benchmark

To demonstrate direct evaluation on a genuine continuum at intermediate hybridization—where bandwidth $2W$, temperature $T = 1/\beta$, and hybridization scale $\lambda^2 M_J$ are all comparable—we benchmark the interacting two-mode impurity $H = U n_1 n_2$ ($U = 2$, $D_{\mathrm{imp}} = 4$) at $\beta = 1$ ($T = 1$) with mode $1$ coupled to a **broad flat-band continuum** $J(dx) = \frac{M_J}{2W}\mathbf{1}_{[-W, W]}(x)\,dx$, setting $W = 1$ (bandwidth $2W = 2 = 2T$) and $M_J = 1$ ($\operatorname{Tr}\sqrt{J}=1$), at two couplings: $\lambda = 1.2$ ($\lambda^2 M_J = 1.44$, $a = 1.20$) and $\lambda = 1.5$ ($\lambda^2 M_J = 2.25$, $a = 1.50$).

`check.py` (Part 2) directly integrates the truncated continuum hybridization series $R_0, R_2, R_4, R_6, R_8$ using the continuum kernel $K(s) = \frac{1}{2W}\int_{-W}^W \frac{e^{-sx}}{1+e^{-\beta x}}\,dx$ (represented via a Chebyshev surrogate verified to $\max|K_{\mathrm{cheb}} - K_{\mathrm{GL48}}| = 2.16 \times 10^{-15}$), Duffy Gauss–Jacobi ordered-simplex quadrature, and exact $k \times k$ Wick determinants, and compares against **two independent exact references** (which agree to $\le 6.55 \times 10^{-15}$):
- **(A) Exact Matsubara infinite product & sum** for each conserved sector $n_2 = s \in \{0,1\}$, with self-energy $\Sigma(i\omega_k) = -i(\lambda^2 M_J/W)\arctan(W/\omega_k)$ and analytic high-frequency tail correction;
- **(B) Exact diagonalization of a 200-mode Gauss–Legendre bath discretization**.

For order-8 quadrature error control, refining $q=4$ ($4^8 = 65{,}536$ nodes) to $q=5$ ($5^8 = 390{,}625$ nodes) shifts the unit-coupling order-8 coefficients by at most $2.29 \times 10^{-14}$, adding at most $7.50 \times 10^{-13}$ to the normalized/unnormalized error budget at $\lambda = 1.5$:

| Coupling | Reference `<n2>` | Weak 2nd-order Taylor $D_{\mathrm{tr}}$ | Direct Order-2 $D_{\mathrm{tr}}$ | Direct Order-4 $D_{\mathrm{tr}}$ | Direct Order-6 $D_{\mathrm{tr}}$ | Direct Order-8 $D_{\mathrm{tr}}$ | Order-8 unnorm err ($\le r_8$) |
|---|---|---|---|---|---|---|---|
| $\lambda=1.2$ ($a=1.2$) | `0.3458864429` | `5.99e-03` | `3.35e-03` | `1.65e-04` | `4.35e-06` | **`7.08e-08`** | `7.14e-07` $\le$ `1.73e-06` |
| $\lambda=1.5$ ($a=1.5$) | `0.3388545300` | `1.36e-02` | `6.50e-03` | `4.83e-04` | `1.99e-05` | **`5.06e-07`** | `6.69e-06` $\le$ `1.62e-05` |

At $\lambda = 1.5$, the direct order-8 series reaches trace distance $D_{\mathrm{tr}} = 5.06 \times 10^{-7}$ ($\langle n_2\rangle = 0.3388547850$, error $2.55 \times 10^{-7}$, vs weak 2nd-order error $6.75 \times 10^{-3}$ and $D_{\mathrm{tr}} = 1.36 \times 10^{-2}$), with actual unnormalized error $6.69 \times 10^{-6}$ strictly inside the *a priori* Theorem 1 certificate $r_8 = 1.62 \times 10^{-5}$ (plus quadrature residual $7.50 \times 10^{-13}$). Furthermore, comparing an $N_b = 8$ Gauss–Legendre bath discretization against the exact continuum at $\lambda = 1.5$ yields $D_{\mathrm{tr}} = 4.79 \times 10^{-15} \le 1.56 \times 10^{-13}$ from Theorem 2.

*(Note: Part 1 of `check.py` also retains the original rational narrow-band $[-10^{-4}, 10^{-4}]$ enclosure check at $\lambda = 3$, giving spectator occupation $\in [0.307776, 0.307777]$, second-order occupation $\in [0.238205, 0.238206]$, and order-16 tail $< 10^{-6}$, though that narrow-band case behaves near an atomic limit whereas Part 2 directly tests a genuine broad continuum.)*
