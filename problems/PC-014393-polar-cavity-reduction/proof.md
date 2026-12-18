# A polar-crystal cavity reduction with a mixed electric profile

I specify a harmonic polar solid with a constrained optical displacement. This example allows exact response matching rather than a fitted dielectric constant. Use units $\epsilon_0=c=1$, perfectly conducting grounded plates at $z=0,\pi$ and periodic lateral coordinates with period $2\pi$. Work in the dipole approximation with normalized real mode functions.

## Microscopic model

Each neutral cell has two opposite charges $\pm e$ with relative displacement $u_j$ along $z$, reduced mass $m_j$ and compact or cell-distributed polarization profile $w_j$. The linearized microscopic polarization is $\mathbf e_z\sum e u_j w_j$, so bound charge is minus its divergence and current is its time derivative. Model one optical branch by a rigid collective pattern $u_j=s_j X$, with $\sum m_j s_j^2=1$. This is a holonomic harmonic crystal model, equivalently the limit of infinite short-range restoring stiffness in the perpendicular coordinates. Bare short-range energy in this coordinate is $X^2/2$. Other charge transitions are absent. No measured dielectric constant is inserted.

For definiteness use the continuous array version of these cells with uniform mass density and pattern chosen so the polarization per mass-normalized displacement is
$$
F=\mathbf e_z\,C\cos x\,(\cos z+\cos 2z).
$$
Here each term has unit squared norm, $C^{-2}=\int \cos^2x\cos^2 z\,d^3r$. This fixes the charge-to-square-root-mass scale of the solid. Equivalently this model has two interpenetrating oppositely charged elastic continua with their relative motion constrained to that standing displacement. The electromagnetic calculation also works for the discrete cell functions using their exact overlaps instead.

For each $j=1,2$ define normalized fields $Z_j=C\mathbf e_z\cos x\cos jz$ and $X_j=C\mathbf e_x\sin x\sin jz$. The orthonormal combinations
$$
l_j=(-X_j+j Z_j)/\omega_j,\qquad
t_j=(jX_j+Z_j)/\omega_j,\quad \omega_j=\sqrt{1+j^2}
$$
are respectively the normalized gradient of a Dirichlet potential and a divergence-free cavity mode. Thus $F_L=\sum j l_j/\omega_j$ and $F_T=\sum c_j t_j$ with $c_j=1/\omega_j$. In particular $\|F_L\|^2=13/10$.

## Joint Hamiltonian and response

Gauss's law fixes $E_L=-F_L X$ in this notation, including the conducting boundary condition. The transverse field in the electric dipole gauge has energy $\|D_T-F_T X\|^2/2$, with the magnetic energy providing its conjugate quadratic term. This follows also by starting from the transverse Lagrangian $\sum(\dot A_j^2-\omega_j^2 A_j^2)/2-\sum c_j X\dot A_j$ (integrate the current coupling by parts), then using $D_j=-\partial L/\partial\dot A_j$ and the canonical rotation $Q_j=D_j/\omega_j$, $P_j=\omega_j A_j$. Consequently the entire coupled sector is
$$
H=\tfrac12(P_X^2+X^2)+\tfrac12\|F_L\|^2X^2+
\tfrac12\sum_j[P_j^2+(\omega_j Q_j-c_j X)^2].
$$
All orthogonal photon modes are spectators and may be kept freely if below a desired total cutoff. In coordinates $(X,Q_1,Q_2)$ the Hessian is
$$
K=\begin{pmatrix}3&-1&-1\\-1&2&0\\-1&0&5\end{pmatrix}.
$$
The $XX$ susceptibility to a force on the optical displacement is
$$
[3-s-(2-s)^{-1}-(5-s)^{-1}]^{-1},\quad s=(\omega+i0)^2 .
$$
At zero it is $10/23$, precisely the inverse of the bare stiffness plus the longitudinal contribution. This cancellation of the static transverse terms is a useful double-counting test.

## Low-energy modes

Take the two smallest roots of
$$
(3-s)(2-s)(5-s)-(5-s)-(2-s)=0 .
$$
There is one root in each of $(0,2),(2,5),(5,8)$ by the endpoint signs and the degree. At each root normalize $u_s=(1,(2-s)^{-1},(5-s)^{-1})$. The canonical transformation with these orthonormal columns acts on momenta and coordinates together. Keeping the first two coordinates $q_s,p_s$ yields
$$
H_{\rm low}=\frac12\sum_{s<5}(p_s^2+s q_s^2)
$$
up to a vacuum constant and independent low spectator photons. For each $s$ the electric field multiplying $q_s$ is
$$
-(u_s)_0 F_L+\sum_{j=1}^2[\omega_j (u_s)_j-c_j(u_s)_0]t_j.
$$
Both transverse coefficients are nonzero and their relative magnitude depends on the matter-shifted pole. Each normal coordinate carries its own longitudinal field too. The Hamiltonian is exact on the coupled low-excitation sector with the omitted oscillator in its vacuum. For driven response the high pole contributes the analytic term $|(u_{s_3})_0|^2/(s_3-s)$, bounded by $1/(s_3-S)$ on $|s|\le S<s_3$. Keep that term as a background response if required.

The material parameters contain no Coulomb depolarization, photon dressing or active phonon screening. Electrostatics appears once through the longitudinal projection. The transverse square is retained in full and generates dynamical dressing by diagonalization. Projecting onto the hybrid modes already includes the active polarization, so one must not add a further susceptibility from the same cells. The model is deliberately harmonic and constrained. It does not substitute an empirical material fit for microscopic matching.
