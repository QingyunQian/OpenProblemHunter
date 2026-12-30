# PC-7599 · Initial-data and instantaneous-rate tests for magnetic decay

**Partial result.** Initial rates and conditional budgets only. Finite-resistivity persistence over the pre-box interval is unproved.

Hosking and Schekochihin give the conditional −5/2 result. I add a same-spectrum contrast and the adverse continuation requested in review.

## Answer

Write $M=\langle B^2\rangle$ in Alfvén units. [Hosking and Schekochihin](https://arxiv.org/pdf/2012.01393) already give the conditional $B^4\xi^5$ conservation argument and its $-5/2$ energy exponent. The new question addressed here is which initial statistics and instantaneous derivatives are fixed by an energy spectrum. The disjoint-bump example separates helicity variance at initialization. Its zero-variance statement propagates under ideal evolution only with the flux decay assumptions below. Large $S$ by itself does not control the current-helicity correlation integral. The estimates do not show persistence at finite resistivity.

## Budgets and a finite-interval decision criterion

Assume homogeneous fields and the specified transverse gauge. In an infinite-volume statement averages are ensemble averages or their ergodic equivalents. In a box take scales well below the period and check convergence as it increases. Write $J=\nabla\times B$ and $P$ for transverse projection removing the constant mode. Induction gives $\partial_t A=P(u\times B)-\eta J$, whence
\[
 {d\over dt}\langle A^2\rangle=2\langle u\cdot(B\times A)\rangle-2\eta M.
\]
There is an ideal source of either sign, as made explicit below. Small diffusivity alone does not suppress it.

The local helicity balance is $\partial_t h+\nabla\cdot F=-2\eta c$, $c=J\cdot B$, from Faraday's law, with the gauge potential in $F$. Use connected correlations if needed. At zero mean helicity with reflection symmetry these are ordinary correlations. Assume decorrelation sufficient for the surface flux at infinite separation to vanish, as in the analysis of [Hew et al.](https://arxiv.org/abs/2511.09543). Let $I_{fg}$ be the integral of the connected $f,g$ correlation, and $I_c=I_{cc}$. These are limits of covariance of the integrals in a large window divided by its volume, by the overlap-of-windows formula for integrable correlations. In particular the two-by-two covariance matrix is positive semidefinite. Then
\[
 \dot I_H=-4\eta I_{hc},\qquad
 |\sqrt{I_H(t_2)}-\sqrt{I_H(t_1)}|
 \le 2\int_{t_1}^{t_2}\eta\sqrt{I_c}\,dt.
\]
The derivative bound follows by Cauchy–Schwarz and holds through zeros by regularizing the square root. The right side needs control on the actual interval. Large $S$ alone bounds neither the current correlation nor the elapsed time in turnover units.

Define the two dimensionless shapes
\[
 C_H={I_H\over M^2\xi^5},\qquad C_A={\langle A^2\rangle\over M\xi^2}.
\]
For $R=\xi_2/\xi_1>1$ write $p=-\Delta\ln M/\ln R$. The following are exact wherever the indicated quantities are positive:
\[
 p=\tfrac52+{\Delta\ln C_H-\Delta\ln I_H\over2\ln R}
 =2+{\Delta\ln C_A-\Delta\ln\langle A^2\rangle\over\ln R}.
\]
For example if the sum of bounds on the two absolute log changes in the first expression is less than $(\ln R)/2$, the slope is strictly closer to $5/2$ than to 2. A bound on the integral above of $\epsilon\sqrt{I_H(t_1)}$, $0\le\epsilon<1$, gives $|\Delta\ln I_H|\le-2\ln(1-\epsilon)$. A constant nonzero scaled integral of the normalized $h$ correlation is precisely the shape condition needed. Mere similarity of the **energy** spectrum fixes $C_A$, not $C_H$. For constant $I_H>0$ the competing $p=2$ requires $C_{H,2}/C_{H,1}=1/R$. Conversely $p=5/2$ with fixed spectral shape requires anastrophy to fall by a factor $R^{1/2}$. If both shapes and both invariants stay bounded above and away from zero independently of arbitrarily large $R$, the two equations contradict each other. A reconnection law for the clock does not resolve this inconsistency.

## Same complete energy spectrum, zero versus positive helicity variance

Choose a smooth nonnegative radial compact bump $f$ of radius $a$ with nonzero integral. Use spectral measure $d^3k/(2\pi)^3$. Let $F$ be a raw potential and take $B=\nabla\times F$, $A=PF$. Both ensembles below have raw spectral tensor $s(k){\bf1}$, $s=\sigma^2|\hat f|^2$. Their magnetic spectral tensor is $k^2 s P_k$, with zero helical part, and hence their shell energy has the same $k^4$ infrared behavior and a finite-scale peak. Neither has an imposed field.

1. Convolve three independent components of centered Gaussian white noise of intensity $\sigma^2$ with $f$ to obtain $F$. The transverse $A$ covariance in Fourier space is $sP_k$. Wick contraction gives
\[
 I_H=4\int k^2 s(k)^2\,{d^3k\over(2\pi)^3}>0 .
\]
Indeed the two connected pairings in the zero-mode quadratic form $A\cdot(\nabla\times A)$ give twice the trace of $(sP_k i k\times)^2$, and $(ik\times)^2=k^2P_k$. Equivalently take the variance per volume of total helicity in successively larger unconditioned Gaussian boxes. The mean helicity density is zero and its spatial mean tends to zero. In real space $BB$ and $AB$ correlations are derivatives of a compact convolution, so the Wick correlation is integrable despite the nonlocal gauge.
2. Take stationary isotropic centers $X_j$ separated by more than $2a$ with positive intensity $\lambda$, for example by keeping Poisson points with no neighbor within $3a$. Independently mark them with centered bounded isotropic vectors $e_j$ of covariance $(\sigma^2/\lambda){\bf1}$ and set
\[
 F(x)=\sum_j e_j f(x-X_j).
\]
Only equal-index terms survive in its covariance, proving the same raw spectrum. The supports are disjoint. Within each bump $F\cdot B=0$ because $B_j=\nabla f_j\times e_j$. It is important to check the **Coulomb** potential too.

Write $A=F-\nabla\phi$ where $\phi_j=e_j\cdot\nabla\Delta^{-1}f_j$, $\phi=\sum_j\phi_j$. Each term is bounded near its center and decays as distance to the power $-2$, its gradient as distance to $-3$. The centered series converges in mean square since hard-core packing bounds the sum of squared tails. Radial symmetry puts $\nabla\phi_j$ in the span of $e_j$ and $x-X_j$, so its dot product with $B_j$ vanishes. At well separated points in bumps $i,j$, only the product of the terms $\nabla\phi_j\cdot B_i$ and $\nabla\phi_i\cdot B_j$ survives the independent mark averages. This gives an integrable $O(r^{-6})$ tail.

For a cube of side $L$ the integrated helicity is $-\int_{\partial V}\phi B\cdot n\,dS$. Only $O(L^2)$ boundary bumps contribute. Conditional on the centers, the flux from $\phi_j B_i$ with $i\ne j$ has zero mean, is bilinear in the two marks, and has absolute size bounded by a constant times $(1+|X_i-X_j|)^{-2}$ in fixed length units. Self flux vanishes by the preceding orthogonality and divergence theorem. Different unordered pairs are uncorrelated. Squaring and summing, with at most a factor two for exchanged indices, gives variance $O(L^2)$ since the fourth-power tail is summable per boundary bump. Dividing by $L^3$ proves **$I_H=0$** in the required gauge.

These are spatially three-dimensional random fields. They can have arbitrarily small kinetic energy and arbitrarily high $S$. The second ensemble can never acquire a positive invariant by ideal evolution obeying the stated flux conditions. The first can. Thus even the whole initial spectrum fails to supply the nondegeneracy hypothesis. Nor does a vanishing $I_H$ imply conservation of $\langle A^2\rangle$.

## Initial three-dimensional rate construction

Use $M_m=\langle B\cdot|\nabla|^{-m}B\rangle$ for $m=0,1,2$, so $\xi=M_1/M_0$ up to convention, $M=M_0$, and $M_2=\langle A^2\rangle$. Incompressible decaying MHD is an admissible subclass. From induction and integration by parts,
\[
 \partial_t\ln M_m=\langle u\cdot g_m\rangle + d_m,\quad
 g_m={2\over M_m}P[B\times\nabla\times|\nabla|^{-m}B],\quad
 d_m=-2\eta M_{m-2}/M_m.
\]
This formula evaluates actual initial rates in unforced MHD. It does not prescribe a velocity later.

For the Gaussian ensemble the Gram matrix of the three $g_m$ is strictly positive. To see this, a zero-variance quadratic combination must have zero symmetrized kernel almost everywhere on contributing transverse Fourier pairs, by the Gaussian second moment formula. The kernels away from zero frequencies and zero output are continuous there. Choose nonparallel wavevectors $p,q$ with nonzero power, the $p$ polarization perpendicular to their plane and the $q$ polarization in the plane perpendicular to $q$. The term with the curl acting at $q$ vanishes. The other is proportional to
\[
 -(B_q\cdot p)B_p |p|^{-m},
\]
apart from the common imaginary unit and moment normalization. Projection at $p+q$ leaves this vector unchanged. A null combination would require a polynomial in $1/|p|$ of degree at most two to vanish on an interval. All coefficients vanish. These quadratic fields have finite variance because the infrared spectrum is steep and the ultraviolet tail smooth.

Set $u=\sum_m [G^{-1}(r-d)]_m g_m$ with $G_{ij}=\langle g_i\cdot g_j\rangle$. For any fixed positive $\alpha$ take $r=\delta(-1,-1+\alpha,1/4)$. As $\delta,\eta$ decrease the kinetic energy is $O((\delta+\eta)^2)$ for fixed magnetic statistics. Yet
\[
 \partial_t\ln M=-\delta,\quad \partial_t\ln\xi=\alpha\delta,\quad
 \partial_t\ln M_2=\delta/4.
\]
The instantaneous exponent is $1/\alpha$. Choices $0.4,0.5,0.65$ for $\alpha$ give the two proposed tangents and a third distinct tangent, **for the same magnetic field statistics**, even in the positive-$I_H$ class. This algebra is also exact in smooth periodic truncations whenever $G$ is invertible, with projection restricted to retained modes. This is an instantaneous-rate construction. It gives no common interval of distinct power-law trajectories as the decay parameter and diffusivity decrease.

## Time continuation as a negative control

Use the parity-symmetric Galerkin experiment described below. For $R_j=d\ln\langle B,|k|^{-j}B\rangle/dt$ compute the local exponent directly as $-R_0/(R_1-R_0)$ from the induction RHS. With RK4 step .00125 the exponents change rapidly.

| $\alpha$ | initial | time .1 at $32^3$ | time .1 at $48^3$ |
|---:|---:|---:|---:|
|.40|2.500|3.894|3.918|
|.50|2.000|3.734|unmeasured|
|.65|1.538|3.566|3.600|

Thus the ratios at initialization should not be read as exponents for the subsequent evolution. Neither early-time separation nor the drift proves an asymptotic decay law.

## Independent calculation and interpretation

The verifier uses dealiased three-dimensional Fourier Galerkin MHD with both diffusivities 0.0005 in a $2\pi$ box, fourth-order Runge–Kutta and the same finite seed at $32^3$ and $48^3$. Its even magnetic field and odd velocity enforce exactly zero box helicity by parity. The modal variance scales as $k^2\exp(-k^2/8)$ before a cutoff at 8. The code checks the rate identities against the full nonlinear right-hand side and the total energy balance. Initial $S$ is 527.8 and $L/\xi$ is about 24. The smallest Gram eigenvalues are 0.12591 and 0.12624. The largest kinetic-to-magnetic ratio among the three constructions is below 0.009.

For $\alpha=0.65$ both grids evolve to $M/M(0)\simeq0.99384$ and $\xi/\xi(0)\simeq1.00304$ by $t=0.025$. The two products differ in direction at that time. The script records the actual anastrophy and power of $h$ in $0<|k|\le2$ too. This last statistic is **not** a measurement of the thermodynamic $I_H$. The exact zero Fourier mode of $h$ in a helicity-constrained finite box would give a spurious zero. A similarity test needs a plateau of window variance divided by volume at $\xi\ll L_{\rm window}\ll L_{\rm box}$ with boxes, resolution, time baselines and current-correlation losses checked for convergence. The short runs verify the obstruction, not a turbulent decay exponent.

[Zhou et al.](https://arxiv.org/abs/2206.07513) and [Kasselmann et al.](https://arxiv.org/abs/2606.02617) support the positive-variance scaling in their regimes. [Anandavijayan and Bhat](https://arxiv.org/html/2601.17955v1) favor anastrophy in their regime. The log-change criterion specifies the extra measurements that distinguish a conserved nondegenerate similarity constraint from a transient apparent slope. A universal late-time attractor for generic turbulent initial ensembles is a stronger question than the trajectory under the given hypotheses.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007599/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14160#issuecomment-8210002209) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1d4dbaab6fbd4af7dd53c379307a72c0d649c55c/problems/plasma/PC-007599-helicity-shape-criterion) · [Sources and checks](README.md)
