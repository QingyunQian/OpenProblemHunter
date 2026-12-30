# PC-10430 · Stable-reference force and displacement for the long-range hydrogen entrance channel

**Partial result.** Long-range, fixed incident ray and linear molecular response for 480 to 160 bohr. This does not decide the onset of pyramidalization through a reactive collision.

The reviewer identified a lower branch. I independently follow it with UHF internal stability checks, recompute the charge center, normal mode and driven motion and withdraw the original molecular estimates and the claim of a full solution.

## Reference state

The target is the planar doublet ion COClF⁺. [stability.py](stability.py) starts from the archived Cartesian geometry and tests the unrestricted Hartree–Fock orbital Hessian internally in 6-31G*. The initial solution at −671.205940 is unstable. Reinitializing with the rotated orbitals gives −671.213322 before any geometry change. Constrained minimization of the five planar internal coordinates, fixing C and the CO axis, then gives the following coordinates in bohr in the order C, O, F, Cl.

~~~text
0            0           0
2.37449994   0           0
-1.05049697  2.09542200  0
-1.58739019 -2.63929061  0
~~~

The gradient norm is 0.00000346, spin square 0.76341 and energy −671.24708716 hartree. The solution passes the internal test here and at both displaced endpoints for the smallest step. This is a local stability check within UHF. I make no correlated energy or global minimum claim. The reviewer's UCCSD comparison has not been reproduced here.

Take the origin for the incoming ray at the target charge center (the dipole divided by the net charge), \((-0.305573,-0.736627,0)\) relative to C at this level. Let \(x\) point from this center toward carbon and \(z\) be normal to the plane. The hydrogen nucleus approaches in the plane from the positive \(x\) side with
\[
R=480-0.08t,\qquad 0\le t\le4000,\qquad 160\le R\le480.
\]
This is approximately 96.8 fs. The ray extended forward encounters C. Forces are evaluated on the specified incident trajectory and used to compute first-order deflections. Units below are \(E_h/a_0\) for force, \(\hbar/a_0\) for impulse and \(a_0\) for lengths.

### 1. Preparation, force and symmetry

Use real hydrogen orbitals with phases chosen so that \(\langle 2s|r_j|2p_j\rangle=3\). Compare the following two normalized coherent states, dressed at the initial separation as described below.

* **Polar** \( (2s+2p_z)/\sqrt2\). It has an initial charge asymmetry.
* **Circulating** \( (2p_x+i\,2p_z)/\sqrt2\). Its initial density is reflection symmetric, but its current is not. This is the important control against simply imposing an initial electric dipole. The normal force starts at zero and subsequently develops.

The target electronic density is mirror symmetric. Both choices give a superposition of opposite reflection parities. Either corresponding incoherent mixture gives **zero** mean normal force for the prescribed coplanar path by reflection symmetry, at every size of a symmetry-preserving basis. Changing the relative sign reverses the normal force throughout. The circulating preparation is specified in the translating nuclear frame. Its initial small electronic momentum, reported separately, is subtracted in computing the impulse. The stated velocity is that of the incident nucleus.

A curl of the derivative coupling is not used as an independent force. For an orthonormal full basis \(U\), \(X=U^\dagger dU\) satisfies \(dX+X\wedge X=0\). A moving truncation would require the commutator and the associated projected dynamics. Here the inertial frame moving at the constant incident velocity has a fixed electronic basis. I evaluate the physical Coulomb-force operators and vary the size of that basis. The result is a test of the total push, with no attribution to a gauge-dependent curl.

Let \(\mathbf r=(x_e,y_e,z_e)\) be electron position relative to the proton. In the charge-monopole approximation to the ion the electronic Hamiltonian, including the direct nucleus–ion energy, is
\[
H=-\tfrac12\nabla^2-\frac1r+V,\qquad
V=\frac1R-\frac1{|R\hat x+\mathbf r|}.
\]
There are **two** useful measurements. With expectation values in the evolving electronic state they are
\[
F_{\rm H}=-\langle\partial_{z_e}V\rangle,\qquad
F_{\rm p}=\langle z_e/r^3\rangle .
\tag{1}
\]
The first is the net external transverse force on the hydrogen atom. The second is the total force on the incident nucleus, since the direct field of the planar target has zero normal component at the nucleus. Ehrenfest's equation gives an independent budget
\[
I_{\rm p}=I_{\rm H}-[\langle p_z\rangle_T-\langle p_z\rangle_0].
\tag{2}
\]
This difference is large in the circulating case. Using only the derivative of a Stark energy as a nuclear force would miss it.

### 2. A solvable leading-order check

Expanding \(V\) gives
\[
V=\frac{x_e}{R^2}+\frac{r^2-3x_e^2}{2R^3}
+\frac{5x_e^3-3x_er^2}{2R^4}+\cdots .
\]
The first term mixes \(2s\) and \(2p_x\). The second supplies the leading atom force \(-\langle z_e\rangle/R^3\). Projecting only for this estimate onto the complete \(n=2\) Coulomb manifold gives
\[
\theta(t)=\frac{3}{v}\left(\frac1R-\frac1{R_0}\right),\qquad
d=\langle z_e\rangle=3\cos\theta\ \text{or}\ -3\sin\theta
\]
for polar and circulating preparations respectively. These follow by exponentiating the real \(s,p_x\) coupling with off-diagonal entry \(3/R^2\). Thus a purely imaginary coherence with zero initial dipole produces a real, time-dependent transverse polarization. The angular-momentum bias resides in the incident state. There is no spontaneous selection of a sign from a mirror-invariant density matrix.

For the polar case,
\[
I_{\rm H}=-\frac{\sin\theta}{R_0}
-\frac v3(\theta\sin\theta+\cos\theta-1).
\]
It gives \(-6.47735\times10^{-4}\) at exit, independently checked by quadrature. The smooth-band approximation to (2) subtracts the change of \(\dot d\), giving \(I_{\rm p}\simeq-5.93026\times10^{-4}\). The corresponding circulating results are best checked by explicit propagation below. In a bare single principal shell \(P(z_e/r^3)P=0\) by the Coulomb commutator with momentum. One must include states outside this shell for a direct nuclear-force measurement.

### 3. Electronic convergence

The explicit fixed basis has normalized radial functions proportional to
\(r^\ell e^{-r/2}L_j^{2\ell+2}(r)\), \(0\le j<n_r\), times real spherical harmonics about the ray. The axial monopole problem conserves the azimuthal index. Only \(m=0\) and the real \(m=1\) harmonic pointing toward \(z\) enter these initial states. The retained dimension is \(n_r(2\ell_{\max}+1)\). The orbitals include the \(n=2\) functions exactly. Angular and radial matrix elements use Gauss–Legendre and Gauss–Laguerre integration. The verifier checks orthogonality, the degenerate eigenvalue, the dipole coupling and the vanishing bare projected nuclear force.

Initial dressing uses the spectral subspace near \(-1/8\) at \(R_0\), orthonormalizing the projected initial basis by the polar factor of its overlap with the bare states. This specifies the preparation and avoids an artificial instantaneous switch of the distant ion. The real projection preserves reflection parity. For propagation, diagonalize the midpoint Hamiltonian on each constant time slice, advance amplitudes unitarily, and integrate the density matrix over that slice using the exact sinc of each eigenvalue difference. This integrates the force even for rapidly beating virtual states. Momentum is computed separately as \(i[H_{\rm H,0},z_e]\) in an enlarged polynomial space before restriction. Multiplication by \(z_e\) requires at most one additional angular and two additional radial orders. Omitted azimuthal sectors are orthogonal in this momentum matrix.

The verifier includes the interior Coulomb multipoles through degree \(2\ell_{\max}+1\) for the final runs, including their force derivatives. Higher ranks have zero angular projection. The radial expansion assumes \(r<R\). On the radial tail beyond \(R\ge160\) its continuation is an approximation, exponentially suppressed on the low orbitals. This is a localized entrance calculation, not a global polynomial Stark Hamiltonian for ionization. The comparison with degree two and three and the basis enlargement test the sensitivity to these approximations.

The gap from \(n=2\) to the next hydrogen manifold is \(5/72\). With \(P\) the bare shell and \(Q=1-P\), \(\|Qx_eP\|=3\) follows from the projected \(x_e^2\) diagonal \(14,18,6,6\) and the dipole matrix. The same holds for \(z_e\). Hence the first-order **static** complement correction to \(d\) in the dipole field has magnitude at most \(18/[(5/72)R^2]\), or 0.003375 of the full length 3 at \(R=160\). This includes the Coulomb continuum in the bound. It does not bound instantaneous high-frequency proton force errors. The latter require the direct convergence tests.

### 4. Force and impulse through the approach

The table gives the 108-state results. Signs refer to the stated phases. Values at intermediate times are cumulative for the impulses. Small changes of the instantaneous proton force under refinement are larger than changes of the integrated impulse.

| preparation | \(R\) | \(F_{\rm H}\) | \(F_{\rm p}\) | \(I_{\rm H}\) | \(I_{\rm p}\) |
|---|---:|---:|---:|---:|---:|
| polar | 480 | \(-2.713\,10^{-8}\) | \(-2.662\,10^{-8}\) | 0 | 0 |
| polar | 320 | \(-9.148\,10^{-8}\) | \(-8.708\,10^{-8}\) | \(-1.0170\,10^{-4}\) | \(-9.826\,10^{-5}\) |
| polar | 240 | \(-2.164\,10^{-7}\) | \(-2.000\,10^{-7}\) | \(-2.4385\,10^{-4}\) | \(-2.3162\,10^{-4}\) |
| polar | 160 | \(-7.236\,10^{-7}\) | \(-6.277\,10^{-7}\) | \(-6.4776\,10^{-4}\) | \(-5.9287\,10^{-4}\) |
| circulating | 480 | 0 | 0 | 0 | 0 |
| circulating | 320 | \(3.576\,10^{-9}\) | \(3.89\,10^{-8}\) | \(2.1194\,10^{-6}\) | \(5.0795\,10^{-5}\) |
| circulating | 240 | \(1.694\,10^{-8}\) | \(1.14\,10^{-7}\) | \(1.0594\,10^{-5}\) | \(1.2718\,10^{-4}\) |
| circulating | 160 | \(1.141\,10^{-7}\) | \(4.53\,10^{-7}\) | \(5.9243\,10^{-5}\) | \(3.6722\,10^{-4}\) |

The absolute residuals in (2) at exit are \(5.3\times10^{-12}\) and \(8.8\times10^{-11}\), respectively. For instance, in the circulating run the initial and final electronic momenta are \(-3.9063\times10^{-5}\) and \(-3.4704\times10^{-4}\). The relatively large **nuclear** impulse includes an internal exchange of momentum. The centroid deflections due to the net atom impulses are only \(-4.41\times10^{-6}\) and \(+4.03\times10^{-7}\) radians. The corresponding additional normal displacements are \(-3.54\times10^{-4}\) and \(+1.84\times10^{-5}\) bohr. These are displacements relative to incoming straight motion. They justify the small-deflection evaluation over this interval.

| electronic dimension | polar \(I_{\rm p}\), units of \(10^{-4}\) | circulating \(I_{\rm p}\), same units |
|---:|---:|---:|
| 15 | −5.5591 | 3.6393 |
| 35 | −5.9287 | 3.6719 |
| 49 | −5.9286 | 3.6723 |
| 72 | −5.9286 | 3.6722 |
| 108 | −5.9287 | 3.6722 |

The first two rows retain the octupole and a step of 2. The last three use the full angular expansion and step 1. Halving the step at dimension 49 changes either nuclear impulse by less than \(2\times10^{-7}\) in relative terms. At that dimension, going from quadratic to cubic potential terms changes the polar and circulating nuclear impulses by about \(0.0064\%\) and \(0.0121\%\). Increasing from 72 to 108 changes the impulses by less than four parts per million. The corresponding *instantaneous* circulating proton forces near \(R=320\) differ by about 2.5 percent. The atom force is more stable. These checks quantify numerical sensitivity within the stated model, not uncertainty of the physical preparation.


### 5. Lower-branch normal response

For the first variation of carbon height above the ligand plane use $h=c^Tz$. The last three entries of $c$ are minus the barycentric weights of the projected carbon position. They remove both translations and infinitesimal tilts. Solving the three affine constraints yields $c=(1,-.3516914,-.3613894,-.2869192)$. Minimizing kinetic energy at fixed height velocity gives the mass-weighted direction $a=M^{-1}c/(c^TM^{-1}c)$ and inverse mass $5.50197\,10^{-5}$. Displace all four atoms by $ah$. Differentiate $a^T\nabla_z E$ and the transverse dipole along this line by symmetric differences. The force sign follows from the perturbation $-\mu_z{\cal E}_z$.

| step | stiffness | effective charge | frequency in inverse cm |
|---:|---:|---:|---:|
|.016|.194618|.633397|718.182|
|.008|.194605|.633405|718.159|
|.004|.194607|.633414|718.162|

The direct second energy difference at .004 gives .194597. These differences measure numerical sensitivity only. [audit.py](audit.py) integrates $m_h\ddot h+k_h h=-Z_h F_{\rm H}$ from rest in the uniform field approximation, using the 72-state atomic force with unit time steps, exact constant-force propagation within each step. With the finest parameters the peak magnitudes are 0.000001853 and 0.000000257 bohr, respectively 0.00002021 and 0.00000280 of the oscillator rms width. The two exit signs are positive and negative respectively. Using the coarsest parameters moves the values by less than 0.01 percent. Nonuniform molecular fields and shorter distances are excluded. The old response.py, its finite-size estimates, and all molecular inputs in the old verify.py refer to a different electronic state.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010430/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14269#issuecomment-8211026390) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ceb782b7f904b22f914caf97f399d7fd31569ba4/problems/atomic-molecular/PC-010430-stark-entrance) · [Sources and checks](README.md)


I thank [u9lyfish for the independent force checks, state optimization and tail estimates](https://github.com/OpenRSI-Foundation/physics-commons/issues/14269#issuecomment-8202125315). As noted there, the older molecule.py prints the coefficient for the opposite sign. For $-R^3\Phi_{zz}$ the correction coefficient is $3(5\hat x^TM\hat x-\mathrm{tr}M-2M_{zz})/2$ by differentiating the quadrupole potential. The old +22.76 belongs only to the original branch. No such coefficient is used here. The rate $3v/R$ describes the geometric factor alone. It cannot bound the fractional change of a drive passing through zero. The circulating instantaneous proton force merits a few-percent qualification. Converting its additional centroid shift to a displacement relative to the incident nuclear ray adds $4000p_e(0)/1837.15$, giving roughly −0.0000666 bohr.
