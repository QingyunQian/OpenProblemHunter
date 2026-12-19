# A flux comparison and a constant-strength example

Use incompressible MHD at constant density, magnetic field in velocity units, and a periodic volume or homogeneous average. Resolve $z^\pm=v\pm b$ into toroidal $t^\pm$ along $B_0\times k$ and the remaining solenoidal polarization $p^\pm$. On axial modes count both transverse directions as toroidal. Remove means. Use a fixed low pass $P$ at a scale in the inertial range. For an orthogonal spectral filter define
$$F(a,b,c)=\langle Pc\cdot P(a\cdot\nabla b)\rangle.$$
The outward total energy flux is $\Pi=\frac12\sum_\pm F(z^\mp,z^\pm,z^\pm)$ by the two Elsasser equations. Pressure and linear propagation integrate to zero. The toroidal prediction $\Pi_T$ replaces all three entries by $t$. The signed correction consists, for each sign, of
$$ F(p,t,t)+F(t,p,t)+F(t,t,p)+F(p,p,t)+F(p,t,p)+F(t,p,p)+F(p,p,p) $$
with the first index carrying the opposite sign. This is a closed diagnostic from third moments, allowing imbalance and phase cancellations. In particular $F(t,p,p)$ can be leading even for strictly perpendicular gradients. Small parallel derivatives only suppress advection by a purely parallel **first** entry.

Here is a sufficient test requiring no third moments of the omitted polarizations. For a smooth convolution with kernel $G_\ell$ instead measure filtered resolved energy ($P$ on both contributing factors). Write $a_3=\sup_{r\in\mathrm{supp}\,G_\ell}\|\delta_r a\|_3$ with normalized spatial norms, using a smooth compact kernel of unit mass, nonnegative. For $b=c$, integration by parts gives $F=-\langle\nabla Pc:[P(a\otimes b)-Pa\otimes Pb]\rangle$ with the advective index contracted against the derivative. For different $b,c$ this identity holds **only after symmetrizing** those two slots, because the discarded resolved terms sum to $\langle Pa\cdot\nabla(Pb\cdot Pc)\rangle=0$. The expanded total contains every required partner with identical advector, so this justifies applying the covariance estimate to that sum. The bracket is a covariance of increments and has norm at most $2a_3 b_3$ in $L^{3/2}$ by Hölder. Thus with $T=\max t_3^\pm$, $U=\max p_3^\pm$,
$$|\Pi-\Pi_T|\le 2\|\nabla G_\ell\|_1[(T+U)^3-T^3].$$
A small right side compared to measured $|\Pi_T|$ suffices. In a scale family with toroidal efficiency $|\Pi_T|\ell/T^3$ bounded below, $U/T=o(1)$ suffices. Weak efficiency from alignment demands a stronger check. At finite amplitude one should use the signed seven-term sum if the bound fails. Near constant strength imposes $2B_0\delta b_\parallel=\delta|B|^2-\delta|b|^2$ with scalar $B_0$ the mean magnitude of the reference vector. Thus small fluctuations of strength alone give no small increment parameter.

## A strict failure at finite amplitude

On a $2\pi$ torus independent of $z$ set
$$ B=(a\cos2y,a\cos x,c),\quad c=\sqrt{1-a^2(\cos^2 x+\cos^2 2y)},\quad v=V(2,-1,0)\sin(2x+4y),$$
with $0<a<1/\sqrt2$, $V>0$. Both are divergence free, $|B|=1$, and the mean field is axial. Both Elsasser signs are present. Use the sharp cutoff $|k|\le2$. Velocity is entirely outside, transverse magnetic modes entirely inside. Their instantaneous contribution to the resolved energy derivative vanishes since no sum of two such magnetic wavevectors can reach $|(2,4)|>4$. Thus $\Pi_T=0$. In contrast $Pc=\bar c+A\cos2x$ with $A=2\langle c\cos2x\rangle<0$. Induction gives
$$\partial_t\langle(Pc)^2/2\rangle=\langle c\,v\cdot\nabla Pc\rangle=-4VA\langle c\sin^2(2x)\cos4y\rangle<0.$$
The odd cross term vanishes by reflection. Both strict signs follow by conditioning on the other coordinate, since the square root decreases strictly with the corresponding cosine of double argument and that cosine has zero mean. The whole forward flux here is due to the mandatory parallel component. Rescaling both coordinates by an integer moves the example to arbitrarily high wavenumber. This instantaneous transfer example is not a claim of a stationary cascade or of universal flux fractions. The statistical comparison above is what applies to a stationary ensemble.

The check computes the signed integral by two independent trigonometric forms.

## A stationary finite-amplitude criterion without small parallel polarization

The previous norm estimate loses useful cancellations. Here is a different estimate for statistically stationary counter-propagating fields. Assume equal viscosity and magnetic diffusivity $\nu$, a fixed direction of the uniform mean field, periodic smooth fields with finite moments, and forcing $f^\pm$ in both Elsasser equations. Take the orthogonal cutoff as above. Brackets now include a stationary average. Use the same solenoidal polarizations for the forcing. The same calculation applies to Galerkin truncations retaining the selected modes. Let
$$
 I_p=\tfrac12\sum_\pm\langle Pp^\pm\cdot Pf^\pm\rangle,\qquad
 D_p=\tfrac{\nu}{2}\sum_\pm\langle|\nabla Pp^\pm|^2\rangle.
$$
For each sign test the Elsasser equation with its low-pass poloidal component. The mean energy derivative vanishes, the propagation term is skew, and orthogonality removes pressure and the toroidal diffusion contribution. Hence
$$
 \tfrac12\sum_\pm F(z^\mp,z^\pm,p^\pm)=I_p-D_p.
$$
The toroidal-output remainder after subtracting the purely toroidal transfer is exactly
$$
 R=\tfrac12\sum_\pm [F(p^\mp,t^\pm,t^\pm)+F(z^\mp,p^\pm,t^\pm)].
$$
Resolve vectors into components along and perpendicular to the mean field, denoted by $\parallel,\perp$. Because $p^\mp$ is solenoidal ($\nabla\cdot p^\mp = 0$), integrating by parts in the first term of $R$ moves the derivative onto the low-pass filtered field $Pt^\pm$:
$$
 F(p^\mp,t^\pm,t^\pm)=\langle Pt^\pm\cdot(p^\mp\cdot\nabla t^\pm)\rangle
 =-\langle t^\pm\cdot(p^\mp\cdot\nabla Pt^\pm)\rangle
 =-\langle t^\pm\cdot(p^\mp_\perp\cdot\nabla_\perp Pt^\pm+p^\mp_\parallel\partial_\parallel Pt^\pm)\rangle.
$$
With joint space and ensemble $L^3$ norms (using the Frobenius norm for $|\nabla Pt^\pm|$ and $|\nabla_\perp Pt^\pm|$) define the Reynolds-number-independent bound
$$
 B=\tfrac12\sum_\pm\big[
 \|t^\pm\|_3(\|p^\mp_\perp\|_3\|\nabla_\perp Pt^\pm\|_3+
             \|p^\mp_\parallel\|_3\|\partial_\parallel Pt^\pm\|_3)
 +\|p^\pm_\perp\|_3\|z^\mp\|_3\|\nabla Pt^\pm\|_3\big].
$$
For the second term of $R$, integrating by parts similarly puts the derivative on $Pt^\pm$, which has no parallel component. Hölder yields $|R|\le B$. Every gradient in $B$ now acts **solely on the low-pass filtered field $Pt^\pm$**, bounded at the fixed inertial-range filter scale $\ell$ independently of the Reynolds number $\mathrm{Re}$, while unfiltered fields enter only through undifferentiated $L^3$ norms (which remain bounded uniformly as $\mathrm{Re}\to\infty$ when outer-scale third moments are finite). Consequently
$$
 \Pi-\Pi_T=I_p-D_p+R,\qquad
 \max(0,|I_p-D_p|-B)\le|\Pi-\Pi_T|\le |I_p-D_p|+B.
$$
Thus even for order-one parallel increments, toroidal transfer is leading along any inertial-range family with $B+|I_p-D_p|=o(|\Pi|)$, with a bound $B$ that does not blow up with unfiltered small-scale gradients as $\mathrm{Re}\to\infty$. If only the prediction is available, a bound by $\delta|\Pi_T|$ for $\delta<1$ gives relative error at most $\delta/(1-\delta)$. Conversely a net poloidal input exceeding $B$ forces a discrepancy of at least the difference. The global $L^3$ norms remain conservative unless perpendicular poloidal amplitudes and filtered parallel gradients are small relative to $|\Pi|$.

For exactly perpendicular spatial dependence with means removed, $p$ is axial and $B=0$. The two signed contributions then equal the respective injections less resolved dissipation exactly. In particular, below forcing scales with negligible resolved dissipation, a finite fraction of input into the axial variables persists as a finite fraction of the total flux. For magnetic fluctuations preserving magnitude, $p_b=(p^+-p^-)/2$ is the required solenoidal completion of $t_b$ once the parallel component and the mean field are specified (on nonaxial modes). Velocity polarization can also contribute, so the budget is for the completed fields and does not ascribe every poloidal contribution to magnetic geometry. Stationarity and the measured inputs are substantive hypotheses. This does not predict these joint moments from field strength or establish that a specific forced ensemble realizes them.

The added check manufactures stationary Galerkin fields by balancing the projected Fourier nonlinearity, linear propagation and diffusion mode by mode with forcing. It compares the total flux, the toroidal flux, input less dissipation for $p$, and the two cross terms for three tilts and three filters, verifies the integration-by-parts identity $F(p^\mp,t^\pm,t^\pm)=-\langle t^\pm\cdot(p^\mp\cdot\nabla Pt^\pm)\rangle$, and confirms the revised bound $B$ is strictly invariant under adding fixed-amplitude high-$|k|$ toroidal modes ($k_{\rm hi}\in\{10,100,1000\}$) above the filter cutoff (whereas the previous unfiltered-gradient bound grew linearly in $k_{\rm hi}$). It replaces each $L^3$ norm by the upper bound given by the sum of Fourier coefficient magnitudes. The forcing serves only to check the budget. These nine cases are not a simulation of developed turbulence.
