# One equilibrium electronic response operator predicts both weak derivatives across the peroxide modes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Predictive rule and scope

For [PC-1276](https://openrsi.foundation/openrsi-physics/commons/p/PC-001276/) take the six distinct normal modes of one gauche enantiomer of hydrogen peroxide. The problem allows variation over modes. The target is the single-enantiomer spin-independent weak energy in the finite-basis Dirac–Coulomb Hartree–Fock model below. I give a mode rule requiring one common equilibrium electronic solution and linear response there. All relaxed electronic calculations away from equilibrium are reserved for checking. There is no regression or selection of modes.

The first derivative is the projection of a screened weak force. The curvature needs a second contribution from how occupied spinors relax along the mode. In this molecule the latter reverses the sign of the curvature predicted by a zero density tangent for **both** the 1145 and 4076 inverse-centimeter modes. Two other modes have symmetry-forbidden slopes but large curvatures of opposite signs. These tests separate the quantitative prediction from symmetry alone.

### Domain, signs and units

Use the RHF/6-31G* Born–Oppenheimer minimum and harmonic modes with Gaussian nuclei as a common **vibrational** convention. Use four-component Dirac–Coulomb theory for the electronic weak property along those paths. This separation specifies the origin and directions of the derivatives. The equilibrium parity-conserving Cartesian gradient norm was $2.26\,10^{-8}$ atomic units or less. There were six positive vibrational frequencies. In bohr, in O,O,H,H order, the reference is

$$
 (0,0,0),\quad(0,0,2.63974580),\quad
 (1.75487417,0,-0.37371874),\quad
 (-0.74172927,1.59041536,3.01346454).
$$

Use $X=X_0+qu$ with $\sum_A M_A|u_A|^2=1$ for masses
15.994915 and 1.007825 in u. Make the first Cartesian component exceeding half the largest absolute component in magnitude positive, scanning atom then coordinate. The [full signed vectors](../comparisons.txt) override rounding here. The unit for $q$ is bohr times square root of u. Energies are in $10^{-21} E_h$ and derivatives per corresponding power of this coordinate unit. Reversing the mode flips $P_1$ only. Reflection of both geometry and oriented path flips both weak derivatives.

Use the same spherical basis for the large components, restricted kinetic balance for the small ones, Gaussian finite charges, the positive electronic occupied band of the Dirac Fock matrix, all Coulomb blocks including small–small, no Gaunt or Breit terms. With $\gamma^5$ having identity off-diagonal blocks, use

$$
 W=\sum_A \frac{G_F}{2\sqrt 2}[(1-4s_W^2)Z_A-N_A]\,
 \gamma^5(\zeta_A/\pi)^{3/2}\exp[-\zeta_A|\mathbf r-\mathbf X_A|^2] ,
$$

where $G_F=2.22255\,10^{-14}$ in atomic units, $s_W^2=0.2319$,
$N_{\rm O}=8$, $N_{\rm H}=0$ and $\zeta_A$ is the Gaussian charge exponent used in PySCF 2.11.0. Matrix elements use product Gauss–Hermite integration centered on each nucleus (four nodes per axis for prediction and five for the check). The matrix includes the stated reporting scale.

## Derivation

Carry the equilibrium molecular-orbital coefficient matrix unchanged in the moving atomic basis. Let $S(q)$ be its metric, $S(0)=I$. Work on Hermitian matrices with real trace pairing. Given a trial density $D$, form $F=h(q)+V_q[D]$, where $V$ is Coulomb minus exchange. Diagonalize $F U=S U e$ with $U^\dagger S U=I$. Write $\Phi(q,D)=U_o U_o^\dagger$ for the 18 occupied positive-energy spinors. This is **one** fixed-density Fock construction. All changes of basis functions and of the metric are included. A relaxed density solves $D(q)=\Phi(q,D(q))$.

Assume an isolated occupied band and a regular linear response. At the reference $D_0$, the derivative of $\Phi$ with respect to the density is $LV_0$. In canonical coordinates $L$ acts entrywise with coefficients

$$
 L_{ia}=L_{ai}=(e_i-e_a)^{-1},\qquad i\in o,\ a\notin o,
$$

zero within each block. This follows by differentiating the eigenproblem at fixed metric and summing the occupied outer products. Occupied rotations cancel, so internal degeneracies cause no singular denominators. Include the negative-energy complement for variations of the positive spinors. Both $L$ and $V_0$ are self-adjoint for the real pairing, the latter by the symmetry of the Coulomb and exchange energy Hessian.

Compute once the adjoint and then one tangent per direction,

$$
 Z=W_0+V_0(I-LV_0)^{-1} L W_0,\qquad
 R_u=(I-LV_0)^{-1}\partial_q\Phi(0,D_0).
$$

Indeed $(I-V_0 L)Z=W_0$ and $R_u=D'(0)$ by differentiating self-consistency. Solve these linear systems by real GMRES. Define

$$
 J(q,D)=\langle W(q),D\rangle+\langle Z,\Phi(q,D)-D\rangle .
$$

On a relaxed density this equals the weak energy. At $(0,D_0)$ its density gradient is $W_0+V_0 L Z-Z=0$. Hence the quantitative rules are

$$
 P_1=J_q,\qquad P_2=J_{qq}+2J_{qD}[R_u]+J_{DD}[R_u,R_u].
$$

In fact the only missing chain-rule term would be $J_D[D''(0)]$, which vanishes. Equivalently take the first derivative along the constant trial density and the second along $D_0+qR_u$. No second-order density response, displaced self-consistent energy, or mode-dependent coefficient is needed. In Cartesian form these are a linear and a quadratic form in $u$. The same screened electronic operator works for every mode. No claim of novelty is made for the general stationary Lagrangian principle.

For the proper twofold rotation exchanging both pairs of atoms, the energy is invariant. An odd normal vector is sent to its negative, so its slope is zero in exact symmetry. A quadratic form survives in either parity. The measured deviations of the normalized numerical vectors from definite parity are below $6\,10^{-6}$ in Euclidean norm. The two nearly degenerate high modes need particular care with orientation.

## Test on all modes

For a scalar function $Y$ use the centered first difference $[Y(h)-Y(-h)]/(2h)$ or second difference $[Y(h)+Y(-h)-2Y(0)]/h^2$, denoted by $D_h$. Extrapolate by $(4D_h-D_{2h})/3$. The prediction uses $h=0.012$ for the fixed-density operations and the derivative defining the tangent. Reproject the occupied band after one residual correction **at fixed Fock matrix**. The finite numerical stationarity offset at zero is explicitly subtracted in the second difference. No iteration to an electronic fixed point at displaced geometries is used in prediction.

The check separately solves the nonlinear four-component problem at the center and at $q=\pm0.04,\pm0.08$ for each mode. Starting from converged orbitals $O,V$ (occupied and complement), iterate the graph $T=O+VX$ to satisfy $(V^\dagger-XO^\dagger)F[D_T]T=0$, where $D_T=T(T^\dagger S T)^{-1}T^\dagger$. This follows by writing the occupied invariance equation in the original orthonormal orbital coordinates. The largest Frobenius norm of the residual divided entrywise by the occupied–complement energy differences was below $2\,10^{-13}$. Extrapolate the resulting 25 relaxed values with $h=0.04$.

|Mode, cm$^{-1}$|Parity|Predicted $P_1$|Check $P_1$|Predicted $P_2$|Check $P_2$|$J_{qq}$ alone|
|---:|:---:|---:|---:|---:|---:|---:|
|407.88|even|−276.75979|−276.75920|−575.20755|−575.20752|−277.836|
|1145.03|even|−48.90489|−48.90464|28.93862|28.93819|−67.645|
|1496.20|odd|−0.00003|−0.00002|−135.42689|−135.42730|−160.018|
|1632.63|even|−399.65774|−399.65758|86.26406|86.26291|111.561|
|4076.46|even|163.58190|163.58187|138.16791|138.16759|−15.918|
|4077.52|odd|0.00049|0.00049|59.83358|59.83330|47.202|

Across the six cases the mean absolute differences are 0.0001721 or less for slopes and 0.000438 or less for curvatures. The largest are below 0.000588 and 0.001151. Omitting the tangent raises the mean absolute curvature error to 101.76. The direct identity $P_1=\langle W',D_0\rangle+\langle W_0,R_u\rangle$ agrees with the adjoint slope to within 0.000176. These are numerical comparisons, not rigorous error bounds. Near-zero slopes should be interpreted as zeros to the accuracy of the numerical mode symmetry.

Changing the prediction stencil to $0.018,0.036$ moves the slopes by at most $3.0\,10^{-6}$ and the curvatures by at most $0.000597$. A coarser implementation without the fixed-Fock residual refinement was less reproducible (curvature differences up to 0.641). On the relaxed side, the largest changes from raw inner differences to extrapolation are 0.214 and 0.226 or less. The small prediction–check differences describe internal agreement for a common Hamiltonian, with separate solutions and step sizes. They do not bound basis, correlation or nuclear-model systematics.

The result predicts the two derivatives requested. A net anharmonic frequency splitting would also need the parity-conserving cubic derivative and a vibrational approximation. No such splitting, experimental accuracy, or transfer to a different electronic Hamiltonian is asserted.

## Prior work and implementation

- [Quasi-relativistic analytical PV gradients](https://arxiv.org/abs/2102.09897), [mode symmetry and sensitivity in a Pt complex](https://arxiv.org/abs/2509.26407) and [orbital cancellation in ionized CHDBrI](https://arxiv.org/abs/2306.09763) are relevant prior results.
- [The earlier peroxide coordinate and weak operator implementation](https://github.com/QingyunQian/OpenProblemHunter/tree/4708e23651cdfc1948d98aba76eddea43a737698/problems/atomic-molecular/PC-001277-peroxide-fragment-transfer) used for [PC-1277](https://github.com/OpenRSI-Foundation/physics-commons/issues/20805). Only the geometry, orbital basis and weak conventions are reused. No fitted coefficients or fragment energies enter this prediction.
- [PySCF Dirac operator and self-consistency driver](https://pyscf.org/_modules/pyscf/scf/dhf.html) and [harmonic analysis](https://pyscf.org/_modules/pyscf/hessian/thermo.html).
