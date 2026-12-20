# PC-4488 · Entrainment, elastic mixing and normal transport in a locked supersolid

**Result.** With a common locked lattice, $N$ independent phases and $r$ displacement fields suffice at zero temperature. In each direction the $N+r$ leading speeds are the singular values of a real matrix built from the thermodynamic Hessian, superfluid-density matrix and a kinematic matrix. Its singular vectors give the mixtures. The same construction at nonzero temperature identifies additional propagating and diffusive variables, and gives attenuation by a positive transport form. A soft elastic direction may require a bending stiffness in addition to the ordinary elastic tensor.

We give linear hydrodynamics about uniform rest in a Galilean-invariant, time-reversal-invariant continuum with no pinning, dislocations, vortices or long-range gauge forces. We assume ordinary commuting translation generators and no extra gapless relative lattice slides. Spatial anisotropy is allowed. Equations are local at the scales of interest. At finite temperature the normal excitations are in local equilibrium with a common velocity.

## 1. Zero-temperature action and boost conditions

Use mass densities $\rho_a$ in equilibrium and fluctuations $d_a$. Let $\varphi_a=\hbar\theta_a/m_a$, $v_a=\nabla\varphi_a$, and stack $v$ into $ND$ entries in spatial dimension $D$. Write $E$ for the stack of $N$ spatial identity matrices, $R$ for the stack of $\rho_a I_D$, and $P$ for a $D\times r$ matrix of orthonormal broken directions. The displacement in space is $Pu$. Define the full symmetric superfluid matrix $S$, with $S_{ab}^{ij}=S_{ba}^{ji}$ and off-diagonal entrainment, and put

$$
B=R-SE,\qquad M=E^TB,\qquad M_b=P^TMP.
$$

At zero temperature impose $B=BPP^T$, so unbroken motion needs no independent normal inertia. In particular $M=PM_bP^T$ by symmetry. The phase stiffness is positive definite and $M_b>0$ on the moving lattice. These are physical constraints. Specifying entrainment while holding all other stiffnesses and the normal fraction arbitrary may violate the boost response.

Let $e_{iA}=\partial_i u_A$, and write the quadratic static energy as

$$
f=\tfrac12 d^T A d+d^T X e+\tfrac12 e^T C e .
$$

Here $A$ is the density Hessian at fixed strain, $X$ the mixed density-strain derivative and $C$ the elastic tensor at fixed density. Use the strain combinations allowed by the material, e.g. symmetrize the spatial displacement gradient in an ordinary rotationally invariant full crystal. Forbidden rotations must not be assigned an elastic cost. The mixed derivatives are needed in addition to separate compressibility and elastic data. Denote $f_d=\mu$ (chemical potential per mass) and $f_{e_{iA}}=\sigma_{iA}$.

A quadratic Lagrangian density, dropping constant and total derivative terms, is

$$
\mathcal L=-d^T\dot\varphi-f
+\tfrac12\dot u^TM_b\dot u-v^T BP\dot u-\tfrac12 v^T S v.
\tag{1}
$$

Variation gives, with divergence on the spatial index of each current,

$$
\dot d=-\operatorname{div}j,\qquad j=S v+B P\dot u,\qquad
\dot\varphi=-\mu,\qquad
\partial_t(M_b\dot u-P^TB^Tv)_A=\partial_i\sigma_{iA}.
\tag{2}
$$

The physical energy is $f+v^T S v/2+\dot u^TM_b\dot u/2$. A common boost $v\mapsto v+Ew$, $\dot u\mapsto\dot u+P^Tw$ shifts $j$ by $Rw$, as required. Total momentum $g=E^T j=R^T v+P(M_b\dot u-P^TB^Tv)$ thus obeys
$\dot g=-\sum_a\rho_a\nabla\mu_a+P\operatorname{div}\sigma$.
These checks fix the signs of the mixed kinetic terms.

## 2. Two ways to predict all branches

Take a wave $\exp[i(k n\cdot x-\omega t)]$ with unit $n$, $k>0$. Write $U=I_N\otimes n$ (an $ND\times N$ matrix), and $X_n,C_n$ for restriction to $e=n\otimes(ik u)$. Put $S_n=U^TSU$. Eliminate $d=-A^{-1}(\dot\varphi+Xe)$ and integrate the kinetic mixing by parts once in space and once in time. With $c=\omega/k$ the phase-displacement pencil is

$$
\begin{pmatrix}
S_n-c^2 A^{-1}&cG_n\\
cG_n^T&C_n-X_n^TA^{-1}X_n-c^2 M_b
\end{pmatrix}
\binom{\varphi}{u}=0,\qquad
G_n=A^{-1}X_n-U^TBP.
\tag{3}
$$

The determinant is even in $c$. The density amplitude is $ik A^{-1}(c\varphi-X_nu)$. In particular zero thermodynamic mixing need not eliminate dynamical mixing. When $G_n=0$ the two sectors decouple in these variables. For $N=r=1$ the equation is $(S_n-c^2/A)(C_n-X_n^2/A-c^2 M_b)-c^2 G_n^2=0$, giving the two mixed sounds. In the exchange-symmetric binary case a relative-phase eigenvector orthogonal to the common lattice coupling decouples. An unequal row sum or strain response generally removes this simplification.

A positive singular-value formulation is useful for degeneracies, anisotropic media and finite temperature. At zero temperature set
$x=(d,ik u)$ and $p=(z,P^Tg)$, where $v=Uz$. Let $H$ be the static Hessian on $x$, and $K$ the kinetic Hessian on $p$. Explicitly

$$
H=\begin{pmatrix}A&X_n\\ X_n^T&C_n\end{pmatrix},\qquad
p^T K p=z^TS_n z+
(P^Tg-P^TE^TSUz)^TM_b^{-1}(P^Tg-P^TE^TSUz).
$$

This expression follows by solving for $\dot u$ in the momentum. Define

$$
L_0=\begin{pmatrix}I_N&\rho n^T P\\0&-I_r\end{pmatrix}
$$

with $\rho$ the density column. Equations (2) imply
$\dot x=-ik L_0 Kp$, $\dot p=-ik L_0^T Hx$.
For instance the first part of $Kp$ is $U^TS(Uz-EP\dot u)$, to which $L_0$ adds the common mass current. In energy coordinates $H^{1/2}x,K^{1/2}p$ the ideal mode matrix is symmetric with zero diagonal blocks and upper block

$$
Z=H^{1/2} L_0 K^{1/2}.
\tag{4}
$$

For each singular pair $Z b_j=c_j a_j$, $Z^T a_j=c_j b_j$ the branches have leading frequencies $\pm k c_j$, with amplitudes proportional to $(H^{-1/2}a_j,\ \pm K^{-1/2} b_j)$. Physical density or strain response to a probe follows by projection onto those coordinates. Use the projector of a degenerate subspace when individual mixtures are not unique. For positive $H,K$, $L_0$ is invertible and there are exactly $N+r$ positive velocities.

If $H$ has a directional soft mode, include the leading allowed gradient energy before taking the small-$k$ limit. For example a freely rotating stripe with normal $x$ has compression $(\partial_x u)^2$ and transverse bending $(\partial_y^2u)^2$, without a tilt modulus. For transverse propagation, vanishing mixing by reflection symmetry and bending coefficient $\kappa$, one gets $\omega^2=(\kappa/M_b)k^4$. The mode remains required even though ordinary sound stiffness vanishes. More generally use (4) at nonzero $k$ with the extra stiffnesses. Accidental zeros without stabilizing higher gradients cannot be resolved from the leading tensors.


## 3. Finite temperature

Assume the orders survive, normal collisions are fast on the observation time, and $M>0$ now in the full spatial space. Include entropy fluctuation $\delta s$ in $f$ about equilibrium entropy density $s_0$ and temperature $T_0$, with $f_{\delta s}=\delta T$. Equivalently subtract equilibrium linear terms from the internal energy. Keep all allowed thermal expansion and density-entropy derivatives. Use the temperature-dependent matrices $S,B,M$ without the zero-temperature restriction $B=BPP^T$. The independent normal velocity $w$ and the relative currents $J$ obey

$$
g=E^TSv+M w,\qquad J=S(v-Ew),\qquad
j=J+Rw+i_d .
$$

Here $i_d$ denotes a dissipative species flux satisfying $E^T i_d=0$. The ideal current is $Sv+Bw$, and total mass current remains momentum. The following linear equations include a consistent dissipative closure:

$$
\begin{aligned}
\dot d&=-\operatorname{div}j,\\
\partial_t\delta s&=-\nabla\cdot(s_0 w+j_s),\\
\dot u&=P^T w+\eta,\\
\dot v_a&=-\nabla(\mu_a+\nu_a),\\
\dot g&=-\sum_a\rho_a\nabla\mu_a-s_0\nabla\delta T+
P\operatorname{div}\sigma+\operatorname{div}\tau .
\end{aligned}
\tag{5}
$$

Here $j_s$ is the nonconvective entropy flux, $T_0 j_s$ the heat flux in this linear convention, $\eta$ lattice permeation, $\nu$ a dissipative Josephson correction, and $\tau$ viscous stress. The entropy production term starts at second order. In particular the lattice need not travel exactly with the normal component once permeation is included.

To verify the closure, let $\mathcal F$ be the integral of $f+v^TSv/2+w^TMw/2$. At fixed $g$ its velocity derivative is $J$, and at fixed $v$ its momentum derivative is $w$. With periodic or no-flux boundaries the nondissipative terms cancel in $\dot{\mathcal F}$. The remainder is

$$
\dot{\mathcal F}=\int\big[
i_d\cdot\nabla\mu+j_s\cdot\nabla\delta T
-\eta\cdot\operatorname{div}\sigma+
\nu\cdot\operatorname{div}J-\tau:\nabla w\big]\,d^D x .
\tag{6}
$$

Thus take $(i_d,j_s,\eta)$ equal to minus a positive semidefinite symmetric transport matrix acting on $(\nabla\mu,\nabla\delta T,-\operatorname{div}\sigma)$, with the total diffusion direction projected out. Similarly take $(\nu,\tau)$ equal to minus a positive semidefinite symmetric matrix on $(\operatorname{div}J,-\operatorname{sym}\nabla w)$ with symmetric stress. Use the point-group restrictions on each block. This allows interdiffusion, thermal cross effects, permeation, shear and coupled bulk viscosities. The local production is the sum of the two nonnegative quadratic forms divided by $T_0$, up to flux divergences from the integration by parts. Adding it to the entropy equation restores heating at the order at which dissipation costs energy. This is one Onsager-compatible class. Extra reversible transport allowed by other symmetries is outside this rest-frame model.

In Fourier space take $x=(d,ik u,\delta s)$, $p=(z,g)$, $H=f_{xx}$ with the directional strain convention, and

$$
p^TKp=z^TS_nz+(g-E^TSUz)^TM^{-1}(g-E^TSUz),\qquad
L_T=\begin{pmatrix}
I_N&\rho n^T\\
0&-P^T\\
0&s_0 n^T
\end{pmatrix}.
$$

Equation (4) applies with $L_T$, now possibly rectangular. When the Hessians are positive the number of propagating pairs is $N+\operatorname{rank}\binom{P^T}{s_0 n^T}$. For a full crystal this is $N+r$ with one residual even variable. With unbroken directions a thermal sound can also propagate when $n$ has an unbroken component. Null vectors may represent entropy, lattice or transverse normal motion. This rank statement presumes finite thermal inertia and directional elastic stability. Obtain zero-temperature modes from the reduced system in Section 2, since setting $s_0=0$ while retaining spurious normal degrees of freedom can make $K$ singular.

For attenuation let $Y=(x,p)$, $\mathcal H=\operatorname{diag}(H,K)$ and
$\mathcal A=\left(\begin{smallmatrix}0&L_T\\L_T^T&0\end{smallmatrix}\right)$.
The normalized spatial derivatives in (6) acting on $\mathcal H Y$ define a real force matrix $D_n$ after removing $ik$, with rows
$(n\mu_a,n\delta T,-\sigma_n;\ n\cdot J_a,-\operatorname{sym}(n\otimes w))$.
Only the longitudinal component of each $J_a$ is needed. For the two transport blocks together denoted $\mathcal L_d$, equations (5) give

$$
\dot Y=-ik\mathcal A\mathcal H Y-k^2 D_n^T\mathcal L_d D_n\mathcal H Y .
$$

Thus the sound with normalized energy eigenvector $v_j$ of $\mathcal H^{1/2}\mathcal A\mathcal H^{1/2}$ has $\omega_j=c_j k-i\Gamma_j k^2+O(k^3)$ where
$\Gamma_j=v_j^T\mathcal H^{1/2}D_n^T\mathcal L_d D_n\mathcal H^{1/2}v_j\ge0$.
Diagonalize this positive form within any degenerate space. Its restriction to the zero space gives the leading diffusion constants. A zero there requires higher-order data. For bending modes of order $k^2$ solve the full matrix at finite $k$ rather than perturbing a simple linear sound.

## 4. Numerical checks and relation to prior work

[The script](verify.py) uses synthetic dimensionless tensors stated in full in the code. It solves (3) by an indefinite quadratic companion linearization and compares all signed speeds to (4) to tolerance $10^{-10}$. For three species and two broken translations at angle $\pi/6$ the results are

|input|positive speeds|
|---|---|
|zero temperature without drag|.91482, 1.00120, 1.03426, 1.11127, 1.75666|
|zero temperature with drag|.83325, .98795, 1.02596, 1.08441, 1.75634|
|thermal example with drag|.79405, .91607, .95998, 1.02655, 1.70903|

Here the drag update leaves the row sums fixed. The thermal example has a zero-speed diffusion coefficient .22538 and five sound attenuation coefficients from .02302 to .08477. Direct complex frequencies at $k=.0025$ reproduce the leading damping coefficients to within $2\times10^{-8}$ at this angle. [The output](check_output.txt) includes the energy-coordinate mixtures for axial propagation, further angles, a stripe rank check and a bending example. The inputs illustrate the equations and are not fitted material constants.

[The binary dipolar calculation](https://arxiv.org/abs/2312.03390) and [two-component hydrodynamics](https://arxiv.org/abs/2609.20487) motivate the problem. [Single-component action and correlation functions](https://arxiv.org/abs/1001.0621) and [the diffusive mode](https://arxiv.org/abs/1010.0974) provide precedents. The construction above gives a common tensor calculation for arbitrary species count and broken subspace with entrainment, mixed moduli and a positive dissipative extension.

