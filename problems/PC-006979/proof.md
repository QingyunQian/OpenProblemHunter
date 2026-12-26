# The order-zero term is a screened source derivative times a dressed readout

Work at fixed second leg $q$, first leg $Q-q$ on the reciprocal torus. Use Cartesian displacements first, then contract with phonon vectors and normalization factors in a common gauge. I give the long-wave formula and a direct nonlinear frozen-displacement benchmark on a specified polar insulating crystal model. The benchmark is not a calculation for a named compound.

## Separating the macroscopic line

In a static self-consistent response calculation split the scalar potential head $v$ and all remaining cell-periodic variables $w$. After two displacement derivatives the unknown second response obeys the **linearized** equations with the two first responses included in the source. In a Poisson normalization write
\[
 av+bw=s,\qquad cv+Dw=t,\qquad
 g=g_{\rm bare}+mv+lw .
\]
All quantities may depend on $Q$ and the sources on the individual legs. The first line can be obtained by multiplying the macroscopic Coulomb equation through by $|Q|^2$. Include charge, volume and electron potential signs in the blocks. Work on a stable insulating branch where the head-constrained microscopic solve is nonsingular. Then exactly
\[
 g=g_{\rm reg}+F S/L,\quad
 g_{\rm reg}=g_{\rm bare}+lD^{-1}t,\quad
 F=m-lD^{-1}c,\quad S=s-bD^{-1}t,\quad L=a-bD^{-1}c.
\]
Thus $S$ is the short-circuit second-order charge source, $L$ the response to imposing a unit head and $F$ the electronic matrix element of that same screened test potential. In particular the microscopic local-field derivative and the derivative of the final Bloch state must both be included in $F$.

Let $Q=\tau n$. For the analytic irreducible response expand
$S=\tau S_1+\tau^2 S_2+\cdots$, $L=\tau^2 L_2+\tau^3 L_3+\cdots$, $F=F_0+\tau F_1+\cdots$. Subscripts are directional Taylor coefficients including factorials. Charge conservation eliminates the source constant, gauge invariance and finite positive dielectric response give the quadratic head $L_2=n^t\epsilon_\infty n$ in appropriate units. Static reciprocal scalar screening is even, but keep $L_3$ to allow different phase conventions. The two subtractions are
\[
 g_{-1}=\frac{F_0 S_1}{\tau L_2},\qquad
 g_0=\frac{F_0 S_2+F_1 S_1}{L_2}
             -\frac{F_0 S_1 L_3}{L_2^2}.
\]
Here $S_2=\frac12 n_i n_j\partial_i\partial_j S(0;q)$ is the quadrupolar source in this convention. Differentiating includes the change of the first phonon momentum. A phase moved from $S$ to $F$ cancels between the two numerator terms. Retaining $S_2$ alone would break this check. No point-group simplification is used. These coefficients can be extracted from constrained DFPT runs at opposite displacements in momentum, differentiating the head residual for zero and unit imposed head, with the readout in a smooth Wannier frame. A nonanalytic input leg at its own polar Gamma point needs separate treatment: specify its electrical boundary condition, remove its first-order long-range line before Taylor expansion or take the coefficients on each fixed ray including that line. If the regular readout then has its own directional constant it must also be subtracted. Arbitrary eigenvector phases at a degeneracy do not define a Taylor series.

Use smooth periodic images of the subtractions, equal to the displayed singular pieces through degree zero (a cutoff flat near zero suffices). Fourier transform the residual in the Wannier frame, interpolate, restore and rotate to the band frame. At the head sample use the common regular limit. At fixed mesh a continuous cardinal interpolant through that sample then has error tending to zero. With dipole alone one continuous interpolant cannot reproduce two distinct directional limits. A general grid-dependent constant error can remain if the head is omitted.

## Direct crystal test

Use a simple cubic lattice of polar units aligned along $z$. Each cell has a filled two-level ground orbital of Hamiltonian $\sigma_x-(d+u+E_z)\sigma_z$ with $d=.4$ and polarization $\langle\sigma_z\rangle$. The gap is at least two, with nonzero equilibrium polarization and effective charge. The optical coordinate $u$ is a relative sublattice displacement, with a restoring potential chosen to stabilize zero. An empty probe band uses one site Wannier orbital per cell (an arbitrary sufficiently high onsite energy separates it). Its potential is the self-consistent scalar potential plus a local quadratic deformation term $\ell(Q)(u^2)_Q/2$, $\ell=.12+.04\cos Q_x$. The latter is a finite neighbor stencil. The probe Bloch matrix element is the transfer Fourier coefficient.

Take the outgoing link polarization $P=p(d+u+E_z)-p(d)$, $p(y)=y/\sqrt{1+y^2}$. Lattice Poisson with backward divergence and forward gradient gives
\[
 v_Q=-a(1-e^{-iQ_z})P_Q/l_Q,\quad E_{z,Q}=-a z_Q P_Q/l_Q,
 \quad z_Q=4\sin^2(Q_z/2),\quad l_Q=\sum_i4\sin^2(Q_i/2)
\]
with $a=.6$ and zero macroscopic field at exactly zero. For $q=(\pi,\pi,\pi)$ put $f(k)=l_k/(l_k+a p'(d)z_k)$. The first-order local field factor is $f$ by solving the linear response. Applying the same inverse to the second derivative gives
\[
 g=\ell(Q)-\frac{a p''(d) f(q) f(Q-q)}{l_Q+a p'(d) z_Q}
 (i\sin Q_z+z_Q/2).
\]
Use these two periodic numerator terms with $f(Q-q)$ replaced by $f(q)$ as dipole and quadrupole, respectively. Its derivative vanishes at this $q$, leaving an $O(|Q|)$ residual beyond $\ell$. The quadrupole correction is finite and anisotropic even with an exactly constant probe orbital.

For the independent test apply both phonons with amplitudes $\pm h$ and solve the nonlinear field in a $2M$-cell periodic quotient. Coordinates are $v\cdot R\bmod M$ and $\sum R_i\bmod 2$, with $Q=2\pi v/M$ and odd $M$. Fourier characters have momenta $jQ+bq$. Use complex Fourier perturbations by analytic continuation around zero, take the mixed central difference and extrapolate from .002 and .001. No differentiated equation enters the frozen solve. Compare with inverse Fourier interpolation from $9^3$ and $13^3$ samples. The real-space matrix is onsite in the electronic indices, so only transfer interpolation is needed on this slice.

|direction|dipole-only error, $13^3$, M=1025|both terms|predicted limiting dipole-only error|
|--|--|--|--|
|001|.12466|$3.4\,10^{-9}$|.12469|
|101|.07439|$2.5\,10^{-5}$|.07442|
|111|.05300|$3.5\,10^{-5}$|.05304|
|100|below $10^{-14}$|below $10^{-14}$|0|

[Both grids and all distances](trace/check.txt) show the directional floor and its removal. The direct extrapolation is also checked against the closed response. This is a polar insulating model test of the interpolation mechanism. Transferability to actual first-principles materials and the separate single-leg singular surfaces require material-specific tests.
