# Helical stress modes and microcanonical gain in ABJM

## Boundary description and regime

Take $U(N)_k\times U(N)_{-k}$ ABJM at large $N$, fixed $k$ (one can take $k=1$), on a unit two-sphere. Work at large stress coefficient $C_T$ in the neutral sector of the classical Einstein truncation. In the Freund–Rubin dual one may replace the external unit AdS metric by a metric with $R_{\mu\nu}=-3g_{\mu\nu}$ and use the corresponding external volume form for the flux. Its Bianchi identity and field equation still hold and the external and internal Ricci equations are unchanged. This specifies which sector of the CFT is meant. Additional matter or internal instabilities in the full theory need not be absent.

Consider the bifurcation regime of a small, nevertheless semiclassical, rotating core. Take $C_T\to\infty$ first, then radius in AdS units $\rho\ll1$. At onset the exterior mode is weakly damped and has a finite nonzero frequency. In the CFT language use a heavy rotating band *constrained to have no macroscopic exterior coherent mode*, with entropy $S_c(E,J)$ of that saddle, plus the narrow stress-tensor modes described below. The Kerr saddle fixes
\[
 \partial_E S_c=\beta,\qquad \partial_J S_c=-\beta\Omega
\]
with $\Omega=\Omega_H$ in the nonrotating boundary frame. This is a **restricted microcanonical** description. A global Gibbs trace with $\Omega>1$ diverges, and the maximum entropy state at those charges need not be Kerr. In particular this is no argument that resonators are the endpoint.

The boundary dynamical inputs are separation of the weakly coupled mode from a large smooth absorbing band and regularity of its inclusive transition strength under order-one changes of the band labels at fixed densities. These are the usual semiclassical reservoir hypotheses. For the branch at issue, small size gives weak overlap with a normal mode of unit wavelength. The presence of an absorptive channel can also be checked independently in the Einstein sector, as discussed below. The angular spectrum and the sign of the gain will be derived without taking the sign of a Kerr quasinormal frequency as input.

## Which collective modes?

The stress tensor creates a spin-two conformal primary of energy 3. Its only primitive conformal shortening relation is the spin-one divergence. With $q$ counting energy and $y$ counting the rotation generator $J=J_z$, its character is
\[
 \frac{q^3(\chi_2-q\chi_1)}{(1-q)(1-qy)(1-q/y)}
 =\sum_{\ell\ge 2}\chi_\ell(y)\sum_{p\ge0}
 (q^{\ell+1+2p}+q^{\ell+2+2p}),\qquad
 \chi_\ell=\sum_{m=-\ell}^{\ell}y^m .
\]
Indeed the three translations have weights $0,\pm1$, the null module starting at 4 is long, and summing the geometric series gives the equality. At level $n$ parity is $(-1)^n$ since the spatial stress primary is a polar rank-two tensor. The first tower has parity $(-1)^\ell$ and the second $(-1)^{\ell+1}$. They are polar and axial stress harmonics, respectively. This gives both small-core towers including their missing spins zero and one. As $\rho\to0$ the core energy in units of $C_T$ tends to zero. Away from the shrinking core the limiting modes are vacuum cylinder modes. For the regular branch the same statement follows by matching an exterior regular partial wave to the small absorbing region. At fixed $\ell\ge2$ the regular and irregular static multipoles scale as $r^\ell$ and $r^{-\ell-1}$ in the matching region $\rho\ll r\ll1$ for a scalar radial potential variable. A finite dimensionless response of the near region gives a relative irregular coefficient $O(\rho^{2\ell+1})$. Smooth exterior metric shifts may already occur at order $\rho$. Only the limiting frequencies are used here.

The relevant collective operator for the original scalar $\ell=m=2$ branch is the positive-frequency quadrupole of
\[
 C_T^{-1/2}\int_{S^2}Y_{22}^* T_{tt}\,d\Omega .
\]
The frequency projection selects the lowest polar pole, tending to 3. In the vacuum the overlap is nonzero by the stress two-point function. Equivalently radial quantization contracts the Cartesian spin-two primary with two radial unit vectors to give $Y_{22}$. Normalize the pole to a canonical annihilation operator $a$ with $[J,a]=-2a$. Large-$N$ factorization of normalized stress modes supplies the oscillator description for small amplitudes. On the heavy band this is a continued narrow **collective** pole. A phase-selected state with $\langle a\rangle=O(\sqrt{C_T}\epsilon)$, $0<\epsilon\ll1$, therefore produces an order-$C_T\epsilon$ one-point harmonic. Products of the corresponding raising operator on a heavy band and coherent superpositions of neighboring occupation numbers are the relevant state sector. A number eigenstate alone would give an axisymmetric expectation value.

## Why the axisymmetric saddle has gain

Let $\omega$ denote the real mode frequency including conservative shifts and $m>0$ its rotation charge. Write $\Gamma_+$ for the spontaneous emission coefficient and $\Gamma_-$ for the absorption coefficient per incident unit occupation. The interaction between this pole and the residual CFT degrees of freedom has the resonant part $a^\dagger O_{-m}+aO_{-m}^\dagger$ with the coupling included in $O$. It is the off-diagonal block between adjacent occupation sectors of the boundary Hamiltonian. No additional boundary system is introduced.

In equally normalized microcanonical windows, Hermiticity gives the Golden Rule identity
\[
 e^{S_c(E,J)}\Gamma_+(E,J)=
 e^{S_c(E-\omega,J-m)}\Gamma_-(E-\omega,J-m).
\]
Both sides sum identical squared matrix elements between the two sets of residual states. The windows contain many levels but are narrow on the thermodynamic scale. Dividing and using smoothness of the absorption strength gives
\[
 \Gamma_+/\Gamma_-=\exp[-\beta(\omega-m\Omega)+o(1)] .
\]
The entropy Hessian is suppressed at large $C_T$ with fixed $\rho$. This argument requires neither a thermal trace over the unstable modes nor a guess about a negative-temperature population of the entire theory.

Enhanced emission and absorption have rates $(n+1)\Gamma_+$ and $n\Gamma_-$. More directly, coarse-graining over band correlation times, the resonant generator has jump operators $\sqrt{\Gamma_+}a^\dagger,\sqrt{\Gamma_-}a$. In its adjoint action on $a$ the two terms give $+\Gamma_+a/2$ and $-\Gamma_-a/2$, respectively. Thus
\[
 \partial_t\langle a\rangle=\left[-i\omega+
 \tfrac12\Gamma_-\big(e^{-\beta(\omega-m\Omega)}-1\big)\right]\langle a\rangle
\]
at leading weak damping and large $C_T$. A seed grows for $\omega<m\Omega$ and damps for $\omega>m\Omega$. With no seed the mean remains zero by symmetry, but the occupation grows from spontaneous emission in the gain region. Phase selection is required to discuss a single classical resonator.

Why allow $\Gamma_->0$? The stress quadrupole is a tidal channel, unlike a conserved monopole. For the Einstein-sector check, consider a nonextreme small core subject to a weak incident tidal harmonic at nonzero corotating frequency $\nu=\omega-m\Omega$. The future-regular radial solution at a simple horizon is the ingoing Frobenius branch. Its leading amplitude cannot vanish for a nontrivial solution at generic real $\nu$ since the recurrence fixes all higher coefficients. For the radiative $\ell=2$ degree of freedom this gives nonzero transmitted shear. The quadratic horizon shear integral is positive. This checks dissipative coupling for nearby detunings independently of its lab-frame sign, and the ordinary small-core absorption and mode spectrum are also treated by Cardoso et al. A vanishing coupling at the exact synchronous frequency does not change either one-sided sign. The magnitude of the microscopic ABJM matrix element is unnecessary for the boundary gain criterion.

## Helical tensor and synchronization

At the bifurcation the net gain vanishes, so the real frequency is $\omega=m\Omega_H$. This predicts the small-core polar onset $\Omega_H=(\ell+1+2p)/m+o(1)$ and axial onset $\Omega_H=(\ell+2+2p)/m+o(1)$. In particular the lowest polar $(2,2)$ mode gives $3/2$. This is one branch. The co-rotating thresholds for $\ell=m$ accumulate at one, so the quadrupole need not be the first instability as the angular velocity increases. These are predictions for the limiting onsets and the locking condition. Finite-size dispersion shifts require the real part of the pole on the heavy state.

The full linear stress pattern can be written down. Let $\gamma$ be the unit sphere metric, $Y=e^{-i\omega t}Y_{\ell m}$, $L=\ell(\ell+1)$. For the polar tower choose a complex amplitude $A$. Add to the stationary background the real part of
\[
 \delta T_{tt}=A Y,\qquad \delta T_{ta}= A\,i\omega\nabla_aY/L,
\]
\[
 \delta T_{ab}=A\left[\frac12\gamma_{ab}Y+
 \frac{1/2-\omega^2/L}{L/2-1}
  \left(\nabla_a\nabla_bY+\frac L2\gamma_{ab}Y\right)\right].
\]
The trace vanishes. The trace-free Hessian has divergence $(1-L/2)\nabla_bY$ by the unit sphere Ricci identity, which proves conservation and fixes the coefficient. For the branch of interest the angular function is proportional to $\sin^2\theta\,e^{2i\phi}$, with Hessian coefficient tending to $-1/2$. At synchronization every component is annihilated by $\partial_t+\Omega_H\partial_\phi$. The order parameter breaks the two separate continuous transformations to their diagonal combination.

A stationary phase-selected single-mode branch retains that locking beyond the linear waveform. In a rotating-frame collective action, rotational symmetry makes the averaged energy depend on occupation $n$ rather than its phase. At fixed total charges varying $n$ changes the core entropy by $\beta(m\Omega_H-\partial_n E_{\rm mode})\,dn$ to leading order in the split, with conservative frequency $\partial_n E_{\rm mode}$. Thus a stationary exchange point has the same phase speed. Equivalently, expanding the solution in its complex amplitude and conjugate, every sourced monomial of degrees $r,s$ has frequency $(r-s)\omega$ and azimuth $(r-s)m$. Mode mixing can change the polar profile and generate higher harmonics while preserving the helical generator. This explains the symmetry of the known branch. It does not prove nonlinear stability or exclude independent unstable harmonics. The large-$N$ phase-selected description is essential because an exact finite-volume density matrix diagonal in $H,J$ would show no rotating one-point function.

The new content relative to interpreting the resonator as a finite-spin condensate is the explicit ABJM stress harmonic, its two shortened-module towers, the band matrix-element balance for the amplitude, and the tensor-level synchronization check. The result is a boundary effective explanation under stated semiclassical hypotheses, without a first-principles calculation of ABJM transition magnitudes.
