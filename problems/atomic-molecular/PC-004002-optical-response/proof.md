# PC-004002 | A two-component molecular R matrix for both core and continuum, tested on HCl

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result.** A single spinor variational flux gives a matched stationary and time-dependent molecular R matrix. A frozen-spectator, active-electron realization predicts a chlorine $2p$ spin–orbit centroid gap of **1.638 eV** in HCl, versus approximately 1.66 eV in photoelectron spectroscopy. It resolves three Kramers pairs. The smaller molecular-field splitting is underestimated. The calculation also produces continuum dipole strengths and verifies time-dependent probability transfer through the matching sphere. This is a model benchmark, with no claim of correlated spectroscopic accuracy.

## Operator and matching

Use atomic units and fixed nuclei. In zero-order regular approximation (ZORA), eliminating the Dirac small component with its energy neglected against $2c^2-V$ gives
\[
 h=V+(\boldsymbol\sigma\cdot p)A(\boldsymbol\sigma\cdot p),\qquad
 A=(2-V/c^2)^{-1},\quad p=-i\nabla .
\]
Fix the zero of $V$ at infinity and use the same $A$ on both sides and for the bound and free electron. A length-gauge driving term $\mathcal E(t)z$ is added after reduction. In particular the operator contains $\boldsymbol\sigma\cdot(\nabla A\times p)$, which acts even on the outgoing electron in a nonspherical region. There is no fitted spin-orbit constant and no spinless exterior. Neglected terms include the energy dependence of the small-component elimination, relativistic corrections to the dipole operator and two-electron spin-dependent terms.

For a domain with outward normal $n$, take the weak kinetic form $\int(\sigma\cdot\nabla u)^\dagger A(\sigma\cdot\nabla v)$. Integration by parts gives the boundary pairing $u^\dagger D_n v$, $D_n=(\sigma\cdot n)A(\sigma\cdot\nabla)$. Match spinor traces and set the sum of the two outward conormals to zero. This cancels surface terms including the tangential spin current. With the same radial basis across the cut one may equivalently integrate the constant part $A=1/2$ into the ordinary scalar kinetic form globally, using the corresponding scalar derivative plus the conormal for $A-1/2$ at *both* faces. The two conventions agree after gluing.

To define the channel R matrix, take spinor traces $\Omega_{\kappa m}$ on the sphere, tensored if needed with orthonormal residual-ion states, and expand the interior in a conforming basis with trace map $T$. In a multielectron extension use antisymmetrized interior products, include confined correlation functions, and use the same ionic threshold matrix and projected exterior operators in the channel basis. The example below retains a single active electron, with the initial orbital identifying the hole and other electrons represented by a common scalar field.

For $D=H-ES$ and volume source $s$, the weak interior equation is $D u=s+T^\dagger f_{\rm in}$, so
\[
 T u=T D^{-1}s+R f_{\rm in},\qquad R=T D^{-1}T^\dagger .
\]
Here $S$ is overlap, $f$ is conormal flux in dual surface coordinates, and no additional $1/2$ is required. With a shared trace node $b$ and internal nodes $i$, the inverse R matrix is the Schur complement $D_{bb}-D_{bi}D_{ii}^{-1}D_{ib}$. Assemble the outer complement with the opposite normal, splitting shared-node contributions once. Add the two complements and the condensed sources, solve for the common trace and back-substitute. This works also at complex response energies. In time, for a midpoint step of length $\Delta t$, use exactly the same solver with
\[
 D=H(t_{1/2})-2iS/\Delta t,\qquad
 s=-[H(t_{1/2})+2iS/\Delta t]u_{\rm old}.
\]
It conserves the overlap norm for real fields without absorbers. The implementation condenses the adjacent radial blocks from both ends and never forms a dense inverse.

## Fixed molecular model

Put chlorine at the origin and hydrogen at $2.409\,a_0$ on the positive $z$ axis. With $s$ now the distance to H, set
\[
 V=-\frac{1+16(0.35e^{-0.3u}+0.55e^{-1.2u}+0.10e^{-6u})}{r}
   -e^{-2s}(1+1/s),\qquad
 u=\frac r{0.8853\,a_0/17^{1/3}} .
\]
The first term adapts the Molière screening function to an ion of unit asymptotic charge with the full nuclear charge 17 at short range. The second is the electrostatic field potential energy of neutral hydrogen with a 1s density. This deliberately simple superposition does not optimize the molecular bond, core-hole relaxation or orbital exchange. Absolute binding energies are approximate. The screening choice is specified independently of the spin splitting.

Expand as $u_\kappa(r)\Omega_{\kappa m}/r$. For $\kappa=-(l+1),l$ the angular momentum is $j=|\kappa|-1/2$, dropping $\kappa=0$. The reduced $\sigma\cdot p$ maps to the opposite $\kappa$ with radial derivative $\partial_r+\kappa/r$ up to a common phase. Thus project $V$ and $z$ on ordinary spinor harmonics, and $A-1/2$ on the opposite harmonics. Integrate with 60 polar Gauss points and analytic azimuthal orthogonality. Use $r_i=r_{\max}(i/N)^2$, piecewise linear reduced functions, lumped overlap, nodal centrifugal and scalar potentials, and midpoint quadrature for the regularized kinetic correction. The identity part is discretized as radial gradient plus centrifugal energy to preserve the spin degeneracy exactly when $c^{-2}=0$.

## Experimental test

The two $|m|=1/2$ core eigenvalues in ascending electron energy are $e_1,e_2$ and the $|m|=3/2$ eigenvalue is $e_3$. The positive hole splitting to the centroid is $(e_2+e_3)/2-e_1$ and the molecular field gives $e_3-e_2$. With radius 18 bohr:

| $l_{\max}$ | $N$ | Centroid gap (eV) | Molecular field (meV) |
|---:|---:|---:|---:|
| 2 | 300 | 1.64031 | 49.640 |
| 3 | 600 | 1.63826 | 49.685 |
| 3 | 1200 | 1.63772 | 49.692 |

Removing hydrogen gives less than $10^{-8}$ eV splitting of the upper electron pair of doublets. With hydrogen present and relativity off the triplet of doublets instead becomes one $\sigma$ and a degenerate $\pi$ pair separated by 75.9 meV. The quoted experimental spin–orbit scale of 1.66 eV is reproduced to about 1.3%, while a molecular-field scale of 80–85 meV exceeds the computed 49.7 meV. These discrepancies exceed the observed discretization changes. The calculation tests the central spin–orbit term more successfully than the anisotropic bonding field.

## Continuum and time-domain checks

For bond-parallel polarization and each orbital $u_i$, form $d_i=z u_i$ and solve $(H-E-iW)y_i=d_i$ at electron kinetic energy $E=2$ hartree. Use $W=3\max(2r/r_{\max}-1,0)^4$. The continuum strength is $\operatorname{Im}(d_i^\dagger y_i)/\pi=y_i^\dagger W y_i/\pi$ in orthonormalized coordinates. The equality tests flux and sign. At fixed kinetic energy each orbital corresponds to a different incident photon energy $E-e_i$. These strengths are per initial spinor, without cross-section prefactors or magnetic degeneracy.

| Cutoff, mesh, outer radius | $e_1$ channel | $e_2$ channel | $e_3$ channel |
|---|---:|---:|---:|
| 3, 1200, 80 | .00626271 | .00699567 | .00556344 |
| 3, 2400, 80 | .00626416 | .00699702 | .00556488 |
| 4, 2700, 100 | .00625684 | .00698455 | .00556354 |

Changing the matching sphere from 4 to 12 bohr at fixed mesh changes the response vector by less than $10^{-8}$ relatively. The absorber is an outgoing approximation. The table is a convergence diagnostic rather than a comparison to measured branching ratios.

For an independent time-domain test launch a normalized reduced radial packet proportional to $\exp[2ir-(r-3.85)^2/0.5]$ in the $\kappa=-2,m=1/2$ channel, apply field $0.03\cos(10t)$ and take 20 steps of 0.0125. The probability inside the 4-bohr cut falls from 0.669043 to 0.247258 while the total norm remains one to $10^{-10}$. Every step checks the change inside against $2\Delta t\,\operatorname{Im}(u_{b-1}^\dagger H_{b-1,b}u_b)$ at the midpoint. This tests a wave crossing the interface, not merely a tightly localized bound state. A fully correlated molecular calculation and experimental time-resolved spectrum remain beyond this demonstration.

A screening sensitivity check with 600 radial intervals and $l_{\max}=3$ gives gaps of 1.533 and 1.737 eV upon multiplying the Thomas–Fermi length by 0.95 and 1.05. The nominal agreement with the experimental centroid should therefore not be read as a 1.3% uncertainty estimate.
