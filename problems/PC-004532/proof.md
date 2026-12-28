# Ellipticity curvature bounds Taylor response under a fixed band convention

Define diagonal and off-diagonal blocks using the spectral projections of the band Hamiltonian before the transition dipole is added. For the flat control these are the σ_z projectors. The dipole σ_x then has zero diagonal. In the instantaneous lower eigenstate of the driven Hamiltonian, the expectation of σ_x is dEₓ/√(Δ²/4+d²Eₓ²). Its cubic term is already present in a diagonal population in that instantaneous basis. The energy derivative below computes the total polarization, with no invariant interband attribution.

The proposed diagnostic has two different versions. Here is a necessary and sufficient response test, and an optimal lower bound on the missing field given independent intraband calibration. It works even at a dark linear harmonic.

## Local test at fixed fluence

Use the **collected complex harmonic amplitude**, including the transfer function, polarization analyzer and frequency window, as a vector in the detector Hilbert space. Absorb the positive intensity metric into the amplitudes. Use a fixed decomposition convention (e.g. diagonal and off-diagonal instantaneous energy blocks with whole degenerate subspaces grouped together), and sum amplitudes before squaring. Write the channel vectors as $X_j$ (intraband), $Z_j$ (interband), and $A_j=X_j+Z_j$ for the coefficients of $\epsilon^j$, $j=0,1,2$. Thus the last coefficient includes a factor of one half. A fixed spectrum implementation has drive $(E_x+\epsilon E_y)/\sqrt{1+\epsilon^2}$ with orthogonal, equal-energy axes in quadrature. The second variation must include the longitudinal reduction $-E_x/2$.

For the full collected yield, the odd slope is $2\Re\langle A_0,A_1\rangle$. It decides the one-sided response if nonzero. For a reflection-compatible crystal, beam and detector or the helicity average, the first test is
$$
 K(A)=\|A_1\|^2+2\Re\langle A_0,A_2\rangle .
$$
Enhancement at quadratic order is equivalent to $K(A)>0$. An orthogonal first-order harmonic adds intensity even when the co-polarized response falls. The interference term in $K(A)-K(X)-K(Z)$ is
$$
 2\Re\{\langle X_1,Z_1\rangle+\langle X_0,Z_2\rangle+\langle Z_0,X_2\rangle\}.
$$
For analytic responses with a vanishing test, use the first nonzero allowed coefficient $\sum_{j=0}^r\Re\langle A_j,A_{r-j}\rangle$ for order $r>2$. If all vanish the analytic yield is locally constant. A finite measured curvature alone cannot decide a flat nonanalytic response.

Band and drive inputs can be used without fitting small differences. In a fixed orbital basis expand the driven generator $\mathcal L$ and the detected current operator $O$ in the same parameter. For Peierls shifts of an analytic Bloch matrix $H(k)$ along $k+\xi_x+\epsilon\xi_y-\epsilon^2\xi_x/2$, use
$$
 H_1=\partial_{\xi_y}H,\qquad
 H_2=(\partial_{\xi_y}^2H-\partial_{\xi_x}H)/2
$$
evaluated on the full linear-drive trajectory. Derivatives here are directional, with the displacements held fixed. Include any drive dependence in relaxation, projectors and the current operator. Solve $\dot\rho_j=\sum_{l=0}^j\mathcal L_l\rho_{j-l}$ with zero higher initial variations for fixed preparation, then collect the Fourier components of $\sum_{l=0}^j{\rm tr}(O_l\rho_{j-l})$ over occupied momentum and time. These identities follow by differentiation of the linear evolution and include nonperturbative longitudinal acceleration. They specify which transverse band derivatives, drive scales and phases to compare.

## Sharp diagnosis conditional on an independent calibration

Measure a positive lower bound $k$ on total curvature and calibrate $X$. Set
$$
 r^2=\|X_1\|^2+\|(X_0+X_2)/\sqrt2\|^2,\qquad
 s=\|(X_0-X_2)/\sqrt2\|.
$$
This orthogonal change of coordinates gives $K(X)=r^2-s^2$. If $k\le K(X)$ no interband field is forced by this lower observation. Otherwise the **least possible**
$\|Z\|=(\sum_{j=0}^2\|Z_j\|^2)^{1/2}$ is the distance from $(r,s)$ to $u^2-v^2\ge k$, $u,v\ge0$. Reverse triangle inequalities give this lower bound and parallel choices attain it in the two transformed spaces. For $r>0$ solve the strictly increasing equation
$$
 r^2/(1-t)^2-s^2/(1+t)^2=k,\quad 0<t<1 .
$$
Use $(u,v)=(r/(1-t),s/(1+t))$. Global optimality follows by subtracting $t(u^2-v^2-k)$ from the squared distance objective and minimizing the resulting strictly convex quadratic. For $r=0$, substitute $u^2=k+v^2$ to obtain $v=s/2$ and squared distance $k+s^2/2$. With calibration error at most $\eta$ in the same norm subtract $\eta$ from the distance, clipping at zero. This is the strongest inference available from that norm ball and a curvature lower bound alone. A material model can further constrain admissible coefficients.

This bound concerns ellipticity response, not just the yield at zero. For example an interband field zero at linear polarization can have arbitrary nonzero $Z_1$. If a lower bound on interband field at a particular ellipticity is desired, use the reverse triangle inequality on the measured total amplitude norm and the independently bounded intraband norm there. Interference forbids assigning a positive additive fraction of the observed intensity to each mechanism in general.

## Opposite signs with no change in channel content

Take a narrow single-band carrier packet centered at zero in a square-lattice band
$$
 E(k)=2-\cos k_x-\cos k_y+\lambda(1-\cos k_x)(1-\cos k_y)
$$
with no interband coupling. Observe the $x$ component of the third harmonic along $(x,y)=A(\cos t,\epsilon\sin t)/\sqrt{1+\epsilon^2}$. The current up to overall sign is $\sin x[1+\lambda(1-\cos y)]$. At small $A$, the cosine coefficient is
$$
 -\frac{A^3}{24}\left[1+(3\lambda-3/2)\epsilon^2+O(\epsilon^4)\right]+O(A^5).
$$
Hence transverse dispersion alone switches the sign across $1/2$ to leading order. The strict signs persist for narrow finite packets. At $A=1.2$, direct quadrature gives $K=-0.0121761$ at zero coupling and $K=+0.0145538$ at unit coupling. The borderline shifts, with positive curvature already at $\lambda=1/2$. The companion code differentiates the current and checks against shrinking steps.

Conversely take flat two levels with a transition dipole only along $x$ and no band velocities. In weak driving away from poles the leading third-harmonic polarization is proportional to $E_x^3$ for a nonzero cubic susceptibility. For example, in the adiabatic limit the lower energy of $(\Delta/2)\sigma_z-dE_x\sigma_x$ is $-\sqrt{\Delta^2/4+d^2 E_x^2}$, giving a nonzero cubic term on differentiation. This remains nonzero for sufficiently small nonresonant drive frequency by perturbation theory. The leading yield scales as $(1+\epsilon^2)^{-3}$ and decreases with off-diagonal polarization in the bare-gap basis only.

Thus a bare rise is neither necessary nor sufficient. The calibrated inequality says exactly when a specified response norm is unavoidable. The [experimental and theoretical context](https://arxiv.org/abs/1706.02890) motivates the test. The two controls do not fit individual compounds.
