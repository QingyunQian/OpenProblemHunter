# A pathwise local-guide-field expansion with explicit residuals

Use magnetic velocity units and equal diffusivities. The ideal inertial-range statement also follows by setting diffusivity to zero. Write $z^\pm=u\pm b$, smooth both by a fixed Eulerian convolution of width $\Delta$, and put
$$Z^\pm=U\pm B,\qquad w^\pm=z^\pm-Z^\pm,\qquad D=\partial_t+U\cdot\nabla.$$
No smallness of the outer field relative to its spatial average is assumed. Work in a regular patch without magnetic nulls. This derivation estimates the residual of the reduced equations on a family of smooth solutions, not long-time shadowing.

## Exact local equations

Subtract the filtered incompressible equations, with $\pi$ the high-pass total pressure:
$$ (D\mp B\cdot\nabla+w^\mp\cdot\nabla)w^\pm
=-\nabla\pi-w^\mp\cdot\nabla Z^\pm+
\nabla\cdot\tau^\pm+f^\pm_{\rm high}+\nu\Delta_x w^\pm,$$
where $\tau^\pm_{ij}=\overline{z^\pm_i z^\mp_j}-Z^\pm_i Z^\mp_j$. The stress enters with a plus sign because the resolved equation contains its negative divergence. This term should not be dropped merely because the filter commutes with derivatives.

Choose an oriented orthogonal matrix $E$ with columns $e_i$, $e_3=B/|B|$, using a smooth local section on a directional cap. For example project a fixed axis transverse to the cap and normalize, then use a cross product. Write $v^\pm=E^T w^\pm$, $\partial_i=e_i\cdot\nabla$, $\Omega_i=E^T\partial_i E$, $\Omega_D=E^T D E$. These are skew matrices. Components obey
$$ (D\mp |B|\partial_3+v^\mp_i\partial_i)v^\pm
=-(\partial_i\pi)_i-E^T(w^\mp\cdot\nabla Z^\pm)+E^T F^\pm
-(\Omega_D\mp |B|\Omega_3+v_i^\mp\Omega_i)v^\pm,$$
where $F^\pm$ is the stress, forcing and diffusion sum above. Also $\sum_i[\partial_i v_i^\pm+(\Omega_i v^\pm)_i]=0$. The time derivative here is on scalar components along the resolved flow. This moving orthonormal frame need not be integrable: $[\partial_i,\partial_j]$ equals $(\partial_i e_j-\partial_j e_i)\cdot\nabla$. No commuting curved coordinate derivatives have been assumed.

## Ordering and error

Let $|B|\asymp V$, $|v^\pm|\lesssim u_*=\epsilon V$, $\epsilon\to0$, $\ell\ll\Delta\ll L$. Bound perpendicular derivatives of $v$ by $C u_*/\ell$, parallel derivatives by $C u_*/\ell_\parallel$ with $\ell/\ell_\parallel\asymp\epsilon$. Require on the patch
$$\gamma=\frac{\ell}{u_*}(\|\nabla U\|+\|\nabla B\|+\|DE\|)+
\frac{\ell\|F^\pm\|}{u_*^2}=o(1)$$
for both signs, using supremum norms. For the cap section $\|\nabla E\|\le C\|\nabla B\|/V$ and $\|DE\|\le C\|DB\|/V$. Projection onto the first two components gives
$$ (D\mp |B|\partial_3)v^\pm_\perp+
v^\mp_\perp\cdot\nabla_\perp v^\pm_\perp
=-\nabla_\perp\pi+O((\epsilon+\gamma)u_*^2/\ell),\qquad
\nabla_\perp\cdot v^\pm_\perp=O((\epsilon+\epsilon\gamma)u_*/\ell).$$
Indeed longitudinal nonlinear transport costs $O(\epsilon)$, resolved strain and time rotation $O(\gamma)$, guide curvature $O(\ell\|\nabla B\|/u_*)$, and nonlinear rotation another factor $\epsilon$ smaller. The pressure is retained as measured. With the analogous slow parallel pressure estimate the parallel components are passively transported at leading order. The estimates use absolute units of the retained terms, not division by a possibly canceling instantaneous nonlinearity. A rapidly spinning choice of transverse axes requires keeping its connection.

For an explicit sufficient filter estimate assume a compact smooth unit-mass kernel and bound increments on its support by $d_\Delta$ for both fields. Differentiating the covariance in its convolution form bounds $\|\nabla\cdot\tau\|\le C d_\Delta^2/\Delta$: center both factors at their local filtered values, whose derivative terms integrate to zero. Similarly gradients cost $C d_\Delta/\Delta$. The filtered induction equation bounds $\|DB\|$ by $V\|\nabla U\|+C d_\Delta^2/\Delta$ plus resolved forcing and diffusion. Thus for increments $d_\Delta\lesssim u_*(\Delta/\ell)^h$, $0<h<1/2$, the two spatial criteria decay as $(\ell/\Delta)^{1-h}$ and $(\ell/\Delta)^{1-2h}$. These are sufficient bounds **in addition** to the fluctuation ordering. Scale-$\ell$ smallness alone does not bound the entire high-pass field by $u_*$ if a large intermediate band is present. In that case treat the intermediate band explicitly, or retain its sweeping and stress terms. For a separate bandpass the commutators must also be included.

If a Cartesian frame frozen at one point is desired, its angle error on the whole patch must be $o(\epsilon)$ to replace the parallel derivative, since perpendicular derivatives are larger by $1/\epsilon$. Otherwise use the directional equation above. In particular curvature radius comparable to $\ell_\parallel$ or rotation over one nonlinear time of order one leaves terms of leading size. The reduction is local and pathwise; random patches obey it in probability when the hypotheses hold with probability tending to one.
