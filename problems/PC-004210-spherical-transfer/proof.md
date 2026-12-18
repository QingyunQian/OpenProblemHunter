# A flux comparison and a constant-strength example

Use incompressible MHD at constant density, magnetic field in velocity units, and a periodic volume or homogeneous average. Resolve $z^\pm=v\pm b$ into toroidal $t^\pm$ along $B_0\times k$ and the remaining solenoidal polarization $p^\pm$. On axial modes count both transverse directions as toroidal. Remove means. Use a fixed low pass $P$ at a scale in the inertial range. For an orthogonal spectral filter define
$$F(a,b,c)=\langle Pc\cdot P(a\cdot\nabla b)\rangle.$$
The outward total energy flux is $\Pi=\frac12\sum_\pm F(z^\mp,z^\pm,z^\pm)$ by the two Elsasser equations. Pressure and linear propagation integrate to zero. The toroidal prediction $\Pi_T$ replaces all three entries by $t$. The signed correction consists, for each sign, of
$$ F(p,t,t)+F(t,p,t)+F(t,t,p)+F(p,p,t)+F(p,t,p)+F(t,p,p)+F(p,p,p) $$
with the first index carrying the opposite sign. This is a closed diagnostic from third moments, allowing imbalance and phase cancellations. In particular $F(t,p,p)$ can be leading even for strictly perpendicular gradients. Small parallel derivatives only suppress advection by a purely parallel **first** entry.

Here is a sufficient test requiring no third moments of the omitted polarizations. For a smooth convolution with kernel $G_\ell$ instead measure filtered resolved energy ($P$ on both contributing factors). Write $a_3=\sup_{r\in\mathrm{supp}\,G_\ell}\|\delta_r a\|_3$ with normalized spatial norms, using a smooth compact kernel of unit mass, nonnegative. Integration by parts gives $F=-\langle\nabla Pc:[P(a\otimes b)-Pa\otimes Pb]\rangle$ with the advective index contracted against the derivative. Subtracting resolved advection costs zero. The bracket is a covariance of increments and has norm at most $2a_3 b_3$ in $L^{3/2}$ by Hölder. Thus with $T=\max t_3^\pm$, $U=\max p_3^\pm$,
$$|\Pi-\Pi_T|\le 2\|\nabla G_\ell\|_1[(T+U)^3-T^3].$$
A small right side compared to measured $|\Pi_T|$ suffices. In a scale family with toroidal efficiency $|\Pi_T|\ell/T^3$ bounded below, $U/T=o(1)$ suffices. Weak efficiency from alignment demands a stronger check. At finite amplitude one should use the signed seven-term sum if the bound fails. Near constant strength imposes $2B_0\delta b_\parallel=\delta|B|^2-\delta|b|^2$ with scalar $B_0$ the mean magnitude of the reference vector. Thus small fluctuations of strength alone give no small increment parameter.

## A strict failure at finite amplitude

On a $2\pi$ torus independent of $z$ set
$$ B=(a\cos2y,a\cos x,c),\quad c=\sqrt{1-a^2(\cos^2 x+\cos^2 2y)},\quad v=V(2,-1,0)\sin(2x+4y),$$
with $0<a<1/\sqrt2$, $V>0$. Both are divergence free, $|B|=1$, and the mean field is axial. Both Elsasser signs are present. Use the sharp cutoff $|k|\le2$. Velocity is entirely outside, transverse magnetic modes entirely inside. Their instantaneous contribution to the resolved energy derivative vanishes since no sum of two such magnetic wavevectors can reach $|(2,4)|>4$. Thus $\Pi_T=0$. In contrast $Pc=\bar c+A\cos2x$ with $A=2\langle c\cos2x\rangle<0$. Induction gives
$$\partial_t\langle(Pc)^2/2\rangle=\langle c\,v\cdot\nabla Pc\rangle=-4VA\langle c\sin^2(2x)\cos4y\rangle<0.$$
The odd cross term vanishes by reflection. Both strict signs follow by conditioning on the other coordinate, since the square root decreases strictly with the corresponding cosine of double argument and that cosine has zero mean. The whole forward flux here is due to the mandatory parallel component. Rescaling both coordinates by an integer moves the example to arbitrarily high wavenumber. This instantaneous transfer example is not a claim of a stationary cascade or of universal flux fractions. The statistical comparison above is what applies to a stationary ensemble.

The check computes the signed integral by two independent trigonometric forms.
