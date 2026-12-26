# Which pressure does a spinning suspension transmit?

## The measurement convention matters

Fix a dividing line with normal $n$ and tangent $t=-Jn$, where $J(a,b)=(b,-a)$. Take positive compression, and the sign of vorticity $\omega=\partial_x u_y-\partial_y u_x$. All stresses refer to momentum per unit time per unit line length after integration through the thickness. Fix a physical Cauchy stress convention by specifying the force on a cut, including any contact stress. A constitutive split useful for a two-fluid suspension is
$$
 \sigma_p=-p_m I+E_p+\eta_o M(u)+aJ+R,\quad
 M_{ij}=\partial_i(Ju)_j+J_{ik}\partial_k u_j,\qquad
 \sigma_s=-p_s I+E_s .
$$
$u,w$ are particle and solvent velocities. $p_m$ is the scalar particle stress predicted by a calibrated local density relation, with intrinsic spin state fixed or measured. $E_b$ contains ordinary shear and dilation, e.g. $\eta_b(\nabla v_b+\nabla v_b^T-I\,{\rm div}\,v_b)+\zeta_b I\,{\rm div}\,v_b$ for $v_p=u,v_s=w$. The skew part $aJ$ includes spin-to-orbit torque exchange. The symmetric $R$ collects any additional particle stresses including an independent isotropic spin pressure, gradient terms and contact corrections. Non-Newtonian solvent stresses may likewise be included in $E_s$. Use the stress of the actual momentum balance, avoiding double counting any spin improvement of the momentum current. The coefficient $\eta_o$ in this convention is calibrated for that stress, not inferred solely from an acceleration fit.

Two momentum equations have exchange forces $+d,-d$, and include external force densities $f_p,f_s$. Their sum gives
$$
 \partial_t g+\nabla\cdot C=\nabla\cdot(\sigma_p+\sigma_s)+f_p+f_s,\quad
 g=\rho_p u+\rho_s w,\quad C=\rho_p u u^T+\rho_s w w^T .
$$
Fluctuation transport relative to each mean is included in stress. In a substrate-damped experiment external friction belongs in $f$, even in steady flow. Interphase drag cancels only in the sum.

## The test

Let $P_{\rm map}=p_m-\eta_o\omega+p_s^{\rm ref}$ use the same pressure zero as the instrument. The solvent reference can be its actual local pressure if independently known. Direct component calculation gives
$$
 M_{xx}=-M_{yy}=\partial_x u_y+\partial_y u_x,\quad
 M_{xy}=M_{yx}=\partial_y u_y-\partial_x u_x,\qquad
 M_{nn}=\omega+2n\cdot\partial_t^{\parallel} u ,
$$
where $\partial_t^{\parallel}=t\cdot\nabla$ is a spatial derivative. On a curve with $dn/ds=\kappa t$, put $B=d(u\cdot n)/ds-\kappa u\cdot t$. On a straight interior cut $B=\partial_t^{\parallel}u_n$. Then exactly
$$
 \boxed{P_{\rm cut}-P_{\rm map}=p_s-p_s^{\rm ref}
 -n^T(E_p+E_s+R)n-2\eta_o B},\qquad
 P_{\rm cut}=-n^T(\sigma_p+\sigma_s)n . \tag{1}
$$
Equality is equivalent to vanishing of the displayed residual, including cancellations. For the total flux of normal momentum through a stationary control line add $\rho_p u_n^2+\rho_s w_n^2$ to the right. For a probe selectively permeable to solvent the load on its particulate face is obtained from the particle traction and the actual solvent jump, not by presuming the whole solvent pressure acts on the membrane. The skew stress contributes zero directly to (1). It can still generate velocity gradients. For a straight fixed impermeable wall, even tangential slip leaves $B=0$. Curved impermeable walls give $+2\eta_o\kappa u_t$ in (1). Incompressible no slip kills the ordinary Newtonian normal terms because $\partial_n v_n=-\partial_t^{\parallel}v_t=0$ there in a fixed Cartesian frame. With compressibility one must measure dilation or the corresponding stress. A varying spin magnitude can also invalidate a density-only calibration of $p_m$.

There is a second, independent requirement if the map is extrapolated from a resolved interior curve to a wall. For a flat layer $0<x<h$ with wall at $h$, take $\Pi=C-\sigma_p-\sigma_s$. Direct integration gives
$$
 \Pi_{xx}(h)=\Pi_{xx}(0)+\int_0^h
 \big(f_{p,x}+f_{s,x}-\partial_t g_x-\partial_y\Pi_{xy}\big)\,dx .
$$
Here $\partial_t$ means time. At an impermeable wall with all surface loading represented by traction, the left side is the wall load. A finite-range wall body force should either be included with its opposite force on the instrument or represented by the surface traction, once only. This formula specifies the additional test on unresolved layers, including tangential transport. For a curved patch the same control-volume balance uses the actual normals on its sides. In a dry propelling gas, treating propulsion as a body force leaves its layer integral in this equation. Internal solvent exchange drops out of the total. Internal torque by itself supplies no normal body force.

## Why two scalar maps cannot suffice

Using row divergence,
$$
 \partial_j(\eta_o M_{ij})=\partial_i(\eta_o\omega)
 +\eta_o J_{ik}\partial_k{\rm div}\,u+
 (M_{ij}-\omega\delta_{ij})\partial_j\eta_o .
$$
Thus even the bulk replacement by a pressure gradient requires checking the last two terms. Conversely vanishing of those terms does not imply (1) has zero residual. A constant multiple of $M-\omega I$ is divergence free in incompressible flow and changes traction by a term proportional to $B$. Bulk motion alone cannot select that contact convention.

An explicit indistinguishability test uses the two incompressible fields
$$
 u=w=\Omega(-y,x)\ \pm b(y,x).
$$
They have identical uniform densities, spin, dilation and vorticity $2\Omega$. Their advective accelerations are identical, $(b^2-\Omega^2)(x,y)$, since the velocity gradient squares to a scalar matrix. They solve the same local steady balances with constant pressures, constant transport coefficients, $R=0$, zero relative drag, equal per-mass body acceleration as above and uniform spin drive balancing spin losses. They can be imposed by different outer boundary velocities. On the $x$-normal interior cut the ordinary viscous normal stresses vanish and $M_{xx}=\pm2b$. Hence loads differ by $4|\eta_o b|$ in magnitude despite identical maps, even with the same solvent pressure. This is a failure inside the simplest constitutive subclass.

Finally, in rigid rotation in a disk, $M=0$ everywhere. At the slipping rim $\kappa u_t=\Omega$, so the curvature term restores precisely the $2\eta_o\Omega$ subtracted in the effective pressure. This checks both the sign and the fact that a swirl signal is not itself a direct wall load. Equation (1) gives a comparison protocol once stresses, slip and the solvent reference are specified. It does not determine constitutive coefficients from the two scalar maps.
