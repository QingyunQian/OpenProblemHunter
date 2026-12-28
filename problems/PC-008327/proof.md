# Rightward free-fermion ray exponents for two thermal squared commutators

The dressing commutes with both probes and conjugates their entire dynamics and the Gibbs state, proving equality for either weighting at each x and t. For the left ray reflect the coordinate and expand about π. Then −E′(π+u) = 2ᵐ−v_* − m 2^(m−2)u² + O(u⁴), giving the ordinary quadratic-maximum saddle by the same m = 1 argument. Since v_* = 2^(−m) binom(2m,m) and binom(2m,m)/4ᵐ decreases strictly from 1/2 at m = 1, the leftward speed exceeds v_* for m ≥ 2.

[Betea, Bouttier and Walsh, Definition 4 and the discussion of (1.24)](https://arxiv.org/pdf/2307.05303) give the minimal multicritical lattice models and the asymmetric edges, building on [Le Doussal, Majumdar and Schehr](https://arxiv.org/abs/1802.06436). The hopping coefficients here follow by integrating the binomial expansion of E′. They are proportional to (−1)^(j+1) binom(2m,m−j)/j for 1 ≤ j ≤ m in the sine convention. The higher Airy scale t^(1/(2m+1)) is inherited. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9492#issuecomment-8109992966).

For every $m\ge1$ the rightward squared-commutator exponent of this finite-range free-fermion model is $p=1/(2m)$ for both weightings and fixed finite $\beta\ge0$.

## Chain and observables

Choose a real periodic odd trigonometric polynomial $E$ via
\[
 E'(k)=v_*-(1-\cos k)^m,\quad v_*=\int_{-\pi}^\pi (1-\cos k)^m\,dk/(2\pi).
\]
Use a number-conserving hopping Hamiltonian with symbol $-E$ and Jordan–Wigner transform on the line. A hopping term has a spin string of length at most $m+1$. Conjugate by the commuting nearest-neighbor gates $\exp(i\theta n_j n_{j+1})$ with generic $\theta$, where $n_j$ is occupation. This gives interacting density-dependent hopping at fixed range. Both $W=n_0$ and $V_x=n_x+n_{x+1}$ commute with the dressing, so do the calculation before dressing, transforming the thermal state as well. One can take open boxes to infinity first.

Write
\[
 f_x(t)=\int_{-\pi}^\pi e^{i(kx-E(k)t)}\,dk/(2\pi),
 \qquad P=|f_x|^2+|f_{x+1}|^2 .
\]
In one-particle notation $W(t)$ lifts the rank-one projection onto $f$, and $V_x$ lifts the coordinate projection $Q$ onto the two sites. The commutator lifts $A=[|f\rangle\langle f|,Q]$ of rank at most two with $\|A\|_F^2=2P(1-P)$.

For either weighting there are positive constants depending only on the band and temperature such that
\[
 c_\beta P(1-P)\le C_\beta\le C'_\beta P(1-P).
\]
Indeed in the energy basis with Fermi occupations $r_i$ bounded in $[\eta,1-\eta]$ the ordinary Wick formula gives $|\mathrm{Tr}(rA)|^2+\sum_{ij}|A_{ij}|^2r_j(1-r_i)$. The symmetric formula replaces the weight by $\sqrt{r_i(1-r_i)r_j(1-r_j)}$ by taking the geometric mean of forward and reverse configuration probabilities, keeping the diagonal variance and mean unchanged. All weights are bounded below, and the squared mean is at most $2\|A\|_F^2$ by the rank bound. This argument in finite boxes is uniform and passes to the limit by convergence of the one-body thermal kernels and the finite-rank vectors.

## Outside rays

Set $v=v_*+\delta$, $x=\lfloor vt\rfloor$, $a=2^{-m}$, $\rho=(\delta/a)^{1/(2m)}$, $\alpha=\pi/(2m)$. For every sufficiently small **fixed** $\delta>0$,
\[
 \Lambda_\beta(v)=-2\,\frac{2m}{2m+1}\,a^{-1/(2m)}
       \sin\alpha\ \delta^{1+1/(2m)}(1+O(\delta^{1/m})).
\]
Here are details ensuring the rate is a limit. Near zero the phase $\phi(z)=vz-E(z)$ equals $\delta z+a z^{2m+1}/(2m+1)+O(z^{2m+3})$. The saddle $z_+=\rho e^{i\alpha}+O(\rho^3)$ solves $\phi'=0$. Shift the contour to height $y=\Im z_+$, with vertical sides cancelling by periodicity of the full integrand. The absolute exponential is governed by the minima of $\Im\phi$. On this line they are $z_+$ and $-\bar z_+$, coinciding for $m=1$.

To see global minimality, away from zero $\Im\phi/y$ is bounded below by a positive constant. For $y\ll |s|\ll1$ the contribution above $\delta y$ is asymptotic to $ay s^{2m}$ at $s+iy$, much larger than $y^{2m+1}$. On the remaining scale $s=y b$ subtract $\delta y$ and divide by $ay^{2m+1}/(2m+1)$. The result converges with two derivatives on compact sets to $\Im(b+i)^{2m+1}$. Its critical points have $\arg(b+i)=j\pi/(2m)$ for $1\le j<2m$, and values $(-1)^j\sin^{-2m}(j\pi/(2m))$. The outer ones are the unique global minima up to reflection, nondegenerate. They persist, are related by symmetry, and are exactly the indicated saddles. This also proves strict quadratic damping along the shifted contour.

Gaussian integration on the horizontal line therefore gives for $(f_x,f_{x+1})$ a common factor $t^{-1/2}\exp(-t\Im\phi(z_+))$ times a sum of one or two columns $(1,e^{iz_j})^T$ with oscillating coefficients of moduli bounded above and away from zero, plus $o(1)$ inside the factor. The bounded floor offset only multiplies each coefficient by $e^{i(x-vt)z_j}$. The two columns when present are linearly independent. **There can be no exponentially accurate simultaneous cancellation**. This is why the local probe spans two sites. The rate is exactly $-2\Im\phi(z_+)$ and substitution gives the displayed expansion.

For $v$ slightly below $v_*$ there are two simple real stationary points. Ordinary stationary phase with the same two-column argument gives $P=\Theta(t^{-1})$ and rate zero. For any fixed $v>v_*$ a sufficiently small positive contour shift gives exponential decay. These locate the ballistic edge.

## Moving window and stability

Write $l=(at)^{1/(2m+1)}$ and $x=\lfloor v_*t+s l\rfloor$. For either offset $j=0,1$,
\[
 l f_{x+j}\longrightarrow \int_{\mathbb R}
 e^{i(su+u^{2m+1}/(2m+1))}\,du/(2\pi)
\]
as an oscillatory integral uniformly for bounded $s$. Rescale $k=u/l$ on compact intervals. Off $|u|\le R$ the rescaled phase derivative is positive of order at least $R^{2m}$ for large fixed $R$, monotone on each half up to the zone edge. The first derivative test bounds the tails uniformly by $O(R^{-2m})$. Thus $l^2P$ has a nonconstant limiting profile, and the thermal comparison gives the same width with amplitude of order $l^{-2}$ away from profile zeros. This is a decaying edge, not an order-one plateau.

The tuning is explicit. Adding a small positive multiple of $\sin k$ to $E$ restores a quadratic velocity maximum and $p=1/2$ by the same saddle argument. The ladder is controlled by the first nonconstant velocity derivative. It does not exhaust the possible genuinely scattering Hamiltonians.
