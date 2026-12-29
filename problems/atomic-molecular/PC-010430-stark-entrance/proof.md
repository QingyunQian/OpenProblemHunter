# A coherent hydrogen atom approaching a planar carbon center

## An entrance collision with both a force and a null control

I use a **charged planar molecule** and a coherently excited **neutral atom**. This permits a long-range benchmark with a controlled electronic-state test and a comparison to an independently calculated molecular restoring force. The question asks about the start of the deformation. I stop well before charge transfer and bond formation and do not predict products.

The target is planar carbonyl chloride fluoride in its singly ionized doublet state, \(\mathrm{COClF}^+\). The four attachments O, F, Cl, H are distinct. The parent molecule's symmetry is tabulated by NIST. The target is defined by the following **computed** reference geometry, not by assuming that the neutral and ionic geometries coincide. In atomic units the C, O, F and Cl planar coordinates are \((0,0),(2.17434246,0),(-1.697691,1.61417581),(-1.08524181,-3.23231794)\). These are the result of a planar unrestricted Hartree–Fock (UHF) 6-31G* optimization on a doublet branch. The residual gradient norm on re-evaluation is \(4.3\times10^{-6}\). The out-of-plane curvature on this branch is positive. Neither the choice of branch nor its force constants are experimental inputs.

Take the origin for the incoming ray at the target charge center (the dipole divided by the net charge), \((-0.89635,-1.52791,0)\) relative to C at this level. Let \(x\) point from this center toward carbon and \(z\) be normal to the plane. The hydrogen nucleus approaches in the plane from the positive \(x\) side with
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

### 5. Molecular distortion and subsequent restoring forces

Define the pyramidal coordinate \(h=z_C-\sum_j b_j z_j\), where the barycentric weights of C in the projected ligand triangle are \((0.40722,0.39535,0.19743)\) for O, F, Cl. Write \(c=(1,-b_1,-b_2,-b_3)\), \(M\) for the diagonal nuclear masses, \(a=M^{-1}c/(c^\top M^{-1}c)\), and \(m_h=(c^\top M^{-1}c)^{-1}\). The displacement \(z=a h\) excludes translation and infinitesimal rotations because \(c\) annihilates every affine function of planar coordinates. For the only internal out-of-plane coordinate of this four-center molecule, the stiffness and effective charge are
\[
k_h=a^\top H_{zz}a,\qquad Z_h=a^\top\partial_z\mu_z .
\]
Here \(H_{zz}\) is the molecular energy Hessian and \(\mu_z\) the molecular dipole, including nuclei. The second formula follows from the energy \(-\mu_z{\cal E}_z\). Both derivatives use opposite displacements and a fresh self-consistent electronic response. I used masses for the light isotopes of C, O and Cl and for fluorine.

| UHF basis | step in bohr | \(Z_h\) | frequency in cm\(^{-1}\) | sum of atomic effective charges |
|---|---:|---:|---:|---:|
| 6-31G* | 0.008 | 0.718 | 679.25 | 1.00228 |
| 6-31G* | 0.016 | 0.717 | 679.45 | 1.00174 |
| cc-pVDZ | 0.008 | 0.709 | 696.17 | 1.00046 |

The molecular charge sum should be 1. Its finite-difference deviation is retained, not normalized away. The cc-pVDZ check is at the same geometry and has a residual in-plane gradient of 0.024 in atomic units. It probes sensitivity to basis choice, not a second optimized vibrational prediction. The main branch has \(\langle S^2\rangle=0.794\), compared with 0.75 for a pure doublet. This is a mean-field molecular response, with no claim of exact correlation energies.

The driving field at the ion to dipole order is \(d/R^3\), opposite to \(F_{\rm H}\) in sign. More generally the code uses the negative of the calculated total atom force as the equivalent uniform field for an ion of charge one. For the molecular response to an extended source this replacement is accurate only to leading order. The oscillator calculation propagates
\[
m_h\ddot h+k_h h=Z_h {\cal E}_z,\qquad h(0)=\dot h(0)=0,
\]
exactly for each piecewise constant drive. On the 6-31G* branch \(m_h^{-1}=5.653\times10^{-5}\), \(k_h=0.16945\). The following is the main comparison using the 72-state field.

| preparation | \(R\) | \(h\) in bohr | drive | restoring force |
|---|---:|---:|---:|---:|
| polar | 320 | \(2.53\,10^{-7}\) | \(6.56\,10^{-8}\) | \(-4.28\,10^{-8}\) |
| polar | 240 | \(9.26\,10^{-7}\) | \(1.55\,10^{-7}\) | \(-1.57\,10^{-7}\) |
| polar | 160 | \(2.37\,10^{-6}\) | \(5.19\,10^{-7}\) | \(-4.01\,10^{-7}\) |
| circulating | 320 | \(-1.26\,10^{-8}\) | \(-2.57\,10^{-9}\) | \(2.14\,10^{-9}\) |
| circulating | 240 | \(-5.56\,10^{-8}\) | \(-1.22\,10^{-8}\) | \(9.42\,10^{-9}\) |
| circulating | 160 | \(-3.24\,10^{-7}\) | \(-8.18\,10^{-8}\) | \(5.50\,10^{-8}\) |

Already on approach the restoring force competes with the drive. At a displacement of just \(0.01a_0\) its magnitude would be \(1.69\times10^{-3}\), over three thousand times the largest polar drive here. This comparison uses the local curvature and assumes small excursions. The reference ground-state oscillator width is \(1/\sqrt{2m_h\omega_h}=0.0956a_0\). Even dropping cancellation in the retarded solution gives
\[
\max|h|\le\int |Z_h{\cal E}_z|\,dt/(m_h\omega_h).
\]
The main polar estimate of this upper bound is \(8.50\times10^{-6}a_0\), below \(10^{-4}\) of the width. For the circulating case the corresponding bound is \(7.77\times10^{-7}a_0\).

### 6. Size of omitted effects

* **Fine structure and lifetime.** From the linked NIST levels the full \(n=2\) span is \(0.3659\ {\rm cm}^{-1}\). The free phase spread during this flight is below 0.0067 radians. The \(2p\) radiative rate of about \(6.265\times10^8\,{\rm s}^{-1}\) bounds the probability of emission by \(6.07\times10^{-5}\) even if the state were all \(2p\). The verifier propagates both spin components with the measured \(2s\) shift, the \(2p_{3/2}\) projector \(2(1+\mathbf L\cdot\mathbf S)/3\) on the \(p\) manifold and an absorbing \(2p\) term. Switching these on changes the projected atom impulses from \(-6.47731\) to \(-6.47706\) in units of \(10^{-4}\) and from \(5.92445\) to \(5.92415\) in units of \(10^{-5}\), respectively. This is a sensitivity test, not a full radiative scattering calculation.
* **Molecular size.** Placing the origin at the net charge center removes the permanent dipole term. The independent molecular potential calculation compares \(-R^3\partial_z^2\Phi\) with one by symmetric differences using the full UHF charge density. At 480, 320, 240 and 160 the ratios are 1.00010, 1.00022, 1.00039 and 1.00087. These agree with the first finite-size coefficient \(+22.76/R^2\). For the deformation the corresponding field gradient matters more. The measured \(R^3\partial_h\partial_z\Phi\) is 0.728, 0.733, 0.738 and 0.748 for \(h=0.008\), with changes of about 0.0011 at twice that displacement. Propagating this varying effective charge gives exit displacements of \(+2.46\times10^{-6}\) and \(-3.36\times10^{-7}\) bohr, compared to \(+2.24\times10^{-6}\) and \(-3.09\times10^{-7}\) using the cc-pVDZ uniform-field parameters. Even the larger polar value is only \(2.57\times10^{-5}\) of the reference oscillator width.
* **Field strength.** At transverse test fields \(2\times10^{-5}\) and \(10^{-4}\), both larger than the maximum incident field here, the even part of \(\mu_z(h,{\cal E})/h\) stays between 0.7166 and 0.7174 for the two test heights. The measured transverse polarizability is about 11–12 atomic units. A peak field below \(7.3\times10^{-7}\) then induces at most about \(9\times10^{-6}\) atomic units of dipole in the linear estimate. This is a small perturbation to the monopole field at \(R\ge160\). The smallest same-spin UHF orbital gap is about 0.38 hartree versus the maximum drive variation rate \(3v/R=0.0015\) in atomic units. This favors a static molecular response within the orbital approximation. The orbital gap is not a many-body excitation bound.

The computations estimate the sensitivity to several approximations separately. They do not give a rigorous joint error bar for a reacting many-electron collision. Close-range exchange, ionization, electronic state changes of the ion and nonlinear bond rearrangement are outside the stated interval. In this interval the coherent force is nonzero and can **start a signed mean displacement**, even from the initially mirror-symmetric circulating charge density. Its scale is negligible compared with the molecular zero-point spread. No measurable stereochemical preference follows from these entrance forces alone.
