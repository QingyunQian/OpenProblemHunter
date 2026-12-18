# A certified fermionic impurity expansion and a bath stability bound

Work at $0<\beta<\infty$ in grand energies (subtract $\mu N$). The impurity Hamiltonian $H$ is any finite number-conserving interacting matrix. Write the tunnelling as $V=d^\dagger T c+c^\dagger T^\dagger d$ with impurity modes $d$, reservoir modes $c$, and bath one-body Hamiltonian $h$. Assume square-integrable form factors, so the matrix measure $J=T\,dP_h T^\dagger$ has finite mass. No gap, small hybridization, or bound on the impurity interaction is needed.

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

## An interacting continuum test

Take $\beta=1$, $H=2n_1n_2$, only mode 1 coupled with unit total mass uniformly on $[-10^{-4},10^{-4}]$, $\lambda=3$. For the atom at zero, conditional on $n_2=s$, the single-particle block is $((2s,3),(3,0))$ and the empty and full energies are $0,2s$. Thus $z_s=1+e^{-2s}+2e^{-s}\cosh\sqrt{s^2+9}$. The spectator occupation $z_1/(z_0+z_1)$ lies between 0.307776 and 0.307777. Expanding the ratio through order two gives between 0.238205 and 0.238206. The script encloses these numbers by rational series tails. Only one kernel entry changes, so each value moves by at most 0.0009 when restoring the continuum. The second-order error exceeds 0.067. At order 16 the unnormalized trace-norm tail is below $10^{-6}$. The bounds certify intermediate coupling without claiming polynomial cost at low temperature.
