# PC-6979 · Fixed second momentum away from Gamma, with direct nonlinear supercell tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6979) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9974#issuecomment-8158844519) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4b5aaec22b42da40b29dc1308b5484e8ae0d462f/problems/PC-006979)

# Residual directional term after position-phase dipole subtraction in a polar lattice

The original independent frozen solve is at the zone corner. The additional solve below uses a generic commensurate second momentum. The earlier generic-momentum interpolation is checked against the closed response and the coefficients against constrained local perturbations. The derivation assumes the stated analytic, static head-constrained branch.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9974#issuecomment-8115957496) identified the position phase in [Eqs. (59) and (61)](https://arxiv.org/pdf/2412.09470), supplied the generic momentum and diagnosed the missing derivative.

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
The two legacy terms $i\sin Q_z$ and $z_Q/2$ sum to $1-e^{-iQ_z}=2i\sin(Q_z/2)e^{-iQ_z/2}$, precisely a lattice dipole at the link center. The second error column thus already uses the standard position phase of [Eqs. (59), (61)](https://arxiv.org/pdf/2412.09470). Since $\nabla f(q)=0$ at this corner the phased dipole leaves only a vanishing error. The phase-free column is a convention check.

For the independent test apply both phonons with amplitudes $\pm h$ and solve the nonlinear field in a $2M$-cell periodic quotient. Coordinates are $v\cdot R\bmod M$ and $\sum R_i\bmod 2$, with $Q=2\pi v/M$ and odd $M$. Fourier characters have momenta $jQ+bq$. Use complex Fourier perturbations by analytic continuation around zero, take the mixed central difference and extrapolate from .002 and .001. No differentiated equation enters the frozen solve. Compare with inverse Fourier interpolation from $9^3$ and $13^3$ samples. The real-space matrix is onsite in the electronic indices, so only transfer interpolation is needed on this slice.

|direction|phase-free error, $13^3$, M=1025|phased dipole|phase-free limit|
|--|--|--|--|
|001|.12466|$3.4\,10^{-9}$|.12469|
|101|.07439|$2.5\,10^{-5}$|.07442|
|111|.05300|$3.5\,10^{-5}$|.05304|
|100|below $10^{-14}$|below $10^{-14}$|0|

[Both grids and all distances](trace/check.txt) compare with the frozen solve. In the legacy output “dip” denotes the phase-free column and “both” the phased dipole.

## General leg and extraction

Set $q=(1.1,.7,1.9)$ and $B=-a p''(d) f(q)$. At $Q=\tau n$ the constrained calculation gives
$$
 S_1=i n_z B f(q),\qquad S_2=B[n_z^2 f(q)/2-i n_z n\cdot\nabla f(q)],\qquad
 F_0=1,\quad F_1=0,\quad L_2=n^tn+a p'(d)n_z^2,\quad L_3=0 .
$$
Indeed the constrained source is $B(1-e^{-iQ_z}) f(Q-q)$ and $f$ is even. Its derivative at $-q$ is **minus** its gradient at $q$. The latter has components $2a p'(d)\sin(q_i)(z_q-l_q\delta_{iz})/(l_q+a p'(d)z_q)^2$. Only the real part of $S_2$ belongs to the position phase. For $D=l_Q+a p'(d)z_Q$ take the dipole $B(1-e^{-iQ_z})f(q)/D$. Add the same expression with $f(q)$ replaced by $-\nabla f(q)\cdot\sin Q$, componentwise sine. Fill the head of each residual table with $\ell(0)$. Along a ray the phased-only residual tends to $\ell(0)-i B n_z n\cdot\nabla f(q)/L_2$. The corrected residual tends to $\ell(0)$ continuously. This proves the error limits by cardinality on either fixed odd grid.

[New program](generic.py), [output](generic.txt). Against the exact response with $Q=2\pi n/M$, the $13^3$ errors are

|n|phased limit|phased M=1025|corrected M=1025|corrected M=16385|
|---|---|---|---|---|
|001|.012193|.012190|.00000225|.000000141|
|101|.004327|.004373|.0000473|.00000295|
|111|.009061|.009128|.0000703|.00000439|
|100|0|below $10^{-14}$|below $10^{-14}$|below $10^{-14}$|

For numerical extraction at $\tau=\pm h$, hold the head at zero and solve the two first responses at the actual input momenta. Compute the mixed charge with the microscopic response relaxed. Here the mixed derivative of $p(d+u f(q)+v f(Q-q))$ at zero, times $-a(1-e^{-iQ_z})$, is $S$. Use four signs of $u,v$ with equal magnitudes .001 and .0005 and cancel quadratic error by Richardson extrapolation. Separately vary an imposed potential head about zero, solving the microscopic response with no displacements. Differentiate the residual of the Poisson equation for $L$ and the smooth-frame matrix element for $F$. Here use $l_Q V+a(1-e^{-iQ_z})[p(d-(e^{iQ_z}-1)V)-p(d)]$ with $V=\pm .001$, and readout $V$.

Write $X_e=(X(h)+X(-h))/2$ and $X_o=(X(h)-X(-h))/2$ for these constrained outputs. Evaluate $(S_o/h,S_e/h^2,F_e,F_o/h,L_e/h^2,L_o/h^3)$ with zero residual constants and linear screening coefficient enforced by the sum rules above. Taylor bias is quadratic in $h$. The maximum coefficient error across four directions falls from $2.90\,10^{-5}$ at .01 to below $1.82\,10^{-6}$ at .0025. Electronic, field and displacement tolerances in an ab initio calculation must resolve even the $O(h^3)$ odd screening difference before shrinking $h$. Singular individual legs and material-specific convergence remain separate issues.

## Direct nonlinear comparison at a fixed generic second momentum

Use $q=2\pi(3,2,5)/17$ and $Q=2\pi v/M$. On the finite group with characters $mQ+jq$ the internal electric field has multiplier $-a\,z(k)/l(k)$ acting on the nonlinear polarization, where $z=4\sin^2(k_z/2)$ and $l=\sum_i4\sin^2(k_i/2)$. Set its zero component to zero. Iterate this real-space nonlinear map on the complex analytic continuation about the insulating baseline, with sources at $q$ and $Q-q$. The characters are distinct because the orders are coprime and each generating vector is primitive modulo its denominator. Under the small displacements the branch is locally unique by the implicit-function theorem (the feedback derivative has norm at most $a p_1<1$). The independently solved Fourier coefficient of the potential at $Q$ is divided by the mixed source amplitudes by a central four-sign difference. The known local vertex is added exactly.

For the 13-cubed grid at this same $q$ use direct solves with step 0.001 for every nonzero $Q$ and the specified short-circuit value at zero. Then subtract the phased dipole alone or with the first-leg derivative, interpolate the remainder, and add back the corresponding expression. Evaluate the reference *independently* at each target by two steps 0.002 and 0.001 and Richardson combination. No closed-response values enter the interpolation samples or the target. The last column of the output is a separate diagnostic.

| Direction at $M=1025$ | Dipole error | Corrected error |
|---|---:|---:|
|001|0.0134005|0.00000156|
|101|0.00368177|0.00004998|
|111|0.00890094|0.00007709|
|100|below $10^{-13}$|below $10^{-13}$|

Here and for $M=65,257$ these are absolute errors in the model units. The transverse direction is a null control. The direct and analytic targets agree to within $10^{-6}$ in these runs. See the output for step changes. Floating point comparisons do not certify an error bound.

**Restriction.** Keep $q$ fixed away from $\Gamma$, with the same branch and samples computed directly at that momentum. As $q$ tends to zero, the derivative of the angular screening factor can grow as $1/|q|$. Expanding in $Q$ when $|Q|$ is larger than $|q|$ can then worsen interpolation, as in the reviewer's example. No joint small-leg claim or uniform error estimate is made.


## Scope of the conclusion

Fixed second-phonon momentum away from Γ and direct coarse samples at that same momentum. The joint small-momentum problem remains open.

[Sources and reproduction](README.md)
