# PC-2460 · A harmonic rest-frame horizon charge and a leading spin-orbit matching test for precessing binaries

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Matching precessing black-hole spin directions between post-Newtonian theory and numerical relativity](https://openrsi.foundation/openrsi-physics/commons/p/PC-002460/)

**Partial result**

For data already in the specified inner chart, slices and triad, I map the rotation integral to the covariant-SSC spin in harmonic PN variables at the displayed order. The two-body precession comparison is an internal consistency check with the same transport metric, without independent horizon data.

This is an analytic test at the continuum level on the matched inner and outer expansion, without a numerical simulation. I work on bounded numbers of orbits at fixed mass ratio, away from extremality and free transients. A spin direction requires nonzero spin. No accuracy claim is made in other NR gauges without reconstructing the specified frame, over a radiation-reaction time, or for higher spin couplings. The test answers the accuracy question by independent analytic expansions. The suggested public-simulation comparison would additionally test implementation and gauge reconstruction.

## Order of the statement

Set $G=c=1$. Take a slow, well separated vacuum inspiral with $M=m_1+m_2$, separation $b$, $\epsilon=(M/b)^{1/2}$ and velocities of order $\epsilon$. Work in the ordinary matched PN expansion with fixed positive mass fractions, settled inner holes, no independent incoming disturbance of the inner metrics and spins bounded away from extremality. An axis test assumes $|J_a|/m_a^2$ bounded below by a positive constant. Errors below are in spin units $m_a^2$ on any fixed number of orbits, with eccentricity bounded away from one. I retain relative order $\epsilon^2$ in the map and the leading spin-orbit azimuth of order $\epsilon^2$ per orbit (the coupling called 1.5PN in the orbital dynamics). I allow $O(\epsilon^3)$ errors, including spin-spin and spin-induced quadrupole precession per orbit.

This prescription requires access to the metric in the inner and overlap regions. A file of spin components with unknown coordinates is insufficient.

## Frames and the horizon measurement

The inner harmonic coordinates, constant-T sections and transported triad are inputs to the map. The calculation does not infer them from a numerical lapse, shift or coordinate horizon. A generic simulation time section need not agree with the section used here.

Use asymptotically inertial barycentric harmonic coordinates $t,x^i$ with axes fixed at infinity. Use the Tulczyjew–Dixon centre $p_\mu S^{\mu\nu}=0$. In the local momentum rest frame it is the point of vanishing mass dipole. In matching, fix its translation by setting the decaying mass dipole in the rest buffer expansion to zero. The PN spin four-vector $S^\mu$ is the dual of the spin tensor with $p^\mu/m$ and has spatial sign chosen to agree with positive Kerr angular momentum. Use the regular external metric at the centre, i.e. omit the self field. To the accuracy needed for transport it has
$$g_{00}=-1+2U+O(\epsilon^4),\quad g_{ij}=(1+2U)\delta_{ij}+O(\epsilon^4),\quad g_{0i}=-4V_i+O(\epsilon^4),$$
where $U=m_2/|x-x_2|,\ V=U v_2$ for hole 1 and the labels reverse for hole 2.

Use the orthonormal spatial triad from the positive symmetric square root on the harmonic slice, together with its future normal. Make the rotation-free boost into the rest frame of hole 1. Call its spatial legs $E_i$. Spatial spin components in these legs are denoted by $s$. Relative to these legs let $R^i{}_A$ give a Fermi–Walker triad $F_A=E_iR^i{}_A$, with $R=I$ at the initial matching event. Equivalently, integrate the regular metric connection along the mass centre, keeping the triad comoving and without proper spatial rotation. The centre's nongeodesic spin acceleration affects this rotation only beyond our order. This procedure uses no fit of a spin direction.

Near each hole use comoving horizon-penetrating harmonic coordinates $T,X^A$ with leading affine rest axes $F_A$ in the buffer $m_1\ll |X|\ll b$. Match $T$ to centre proper time, and give its constant cuts the common label $t$ of that centre event. In particular $dT/dt=1-U-v_1^2/2+O(\epsilon^4)$ at the centre in the regular metric. Use slices of constant $T$ at the horizon and constant barycentric time far from each hole, joined by smooth cutoffs in disjoint buffers. The relative slope due to simultaneity is $O(\epsilon)$ there, the Kerr time correction has vanishing slope at large radius and a cutoff across a comparable radial width keeps the join spacelike. Fix the additive time offsets on each slice by the centre event. Identify affine coefficients by expansion in both $m_1/|X|$ and $|X|/b$, without interpreting a finite-radius coordinate basis as the regular tetrad.

Use adiabatic harmonic coordinates with no free gauge wave. Through the required orders the inner problem in a freely falling nonrotating chart is stationary Kerr at each slow time. The constant external field and its first derivatives are removed by the tetrad and local inertial construction. The dimensionless tidal field at the hole is $m_1^2 m_2/b^3=O(\epsilon^6)$. A torque on a Kerr moment of order $m_1^3$ due to this curvature is at most $O(m_1\epsilon^6)$, hence $O(m_1^2\epsilon^3)$ over an orbital time $O(M/\epsilon^3)$. This is the usual isolated inner limit of the matched expansion, with the mass and spin zero modes kept as parameters. It excludes junk radiation. In particular to the retained order the spin is constant in the $F$ frame. No PN spin precession equation is imposed on the horizon.

For clarity, in axes temporarily aligned with Kerr parameter $a$ the frozen coordinates are
$$X+iY=(r-m_1+ia)e^{i\tilde\varphi}\sin\theta,\quad Z=(r-m_1)\cos\theta,\quad
T=t_{\rm BL}+2m_1 r_+\int_\infty^r\frac{dr'}{\Delta(r')},$$
where $\Delta=r^2-2m_1r+a^2$, $\tilde\varphi=\varphi_{\rm BL}+\int_\infty^r a\,dr'/\Delta(r')$ and $r_+$ is the outer root. These are the regular Cook–Scheel coordinates. Their leading axes must be those fixed in the buffer. They can also be obtained by solving the stationary scalar harmonic equations with that growing part, prescribed origin and smooth future-horizon behavior. This latter definition avoids using the unknown axis as an input. Indeed the difference of two such solutions decays. For azimuthal number $k$ and degree $\ell$ its Boyer–Lindquist radial equation is
$$(\Delta f')'+[a^2 k^2/\Delta-\ell(\ell+1)]f=0.$$
The conserved flux $\operatorname{Im}(\bar f\Delta f')$ vanishes at infinity. At the future horizon the regular solution is a smooth amplitude times $\exp(ik\int a\,dr/\Delta)$, so the flux is $ka$ times the squared modulus of its leading amplitude. For $ka\ne0$ this forces the regular branch to vanish by the radial indicial equation. For $ka=0$ integration against $\bar f$ gives the vanishing of the radial derivative and of the angular energy, and the constant is fixed. Thus even a twist that dies at large radius cannot be freely inserted.

On the individual apparent horizon $\mathcal H$ take the map $N=X/|X|$ to the unit sphere. It is a diffeomorphism on the Kerr cut, since the cut in these coordinates is a centred ellipsoid with nonzero polar radius $r_+-m_1$, and remains so for small smooth perturbations. For each fixed unit coordinate direction $e_A$ take
$$Y_A=(dN)^{-1}(e_A\times N),\qquad J_A=\frac{1}{8\pi}\int_{\mathcal H}K_{ij}\nu^iY_A^j\,dA.$$
Here $\nu$ is the outward spatial normal and $K=-{\cal L}_{n}\gamma/2$ with future slice normal $n$. The slice fixes the normal gauge also for the transverse fields. With an axis along $Z$, $Y_Z=\partial_{\tilde\varphi}$. The momentum constraint and the axial Killing equation make its integral equal to the angular momentum on a large sphere in the isolated inner solution, namely $m_1 a$. The two transverse charges vanish since they transform as a planar vector under the exact axial symmetry of all the cut data. Rotation covariance proves the vector statement for every tilt. The smooth subextremal horizon branch and the integral admit the same order expansion. The first instantaneous tidal deformation is beyond the claimed precision.

Independently, the decaying current dipole of the rest buffer has
$$g_{TA}=-2(\mathbf J_{\rm buf}\times X)_A/|X|^3+\text{gradient and other multipoles}.$$
For Kerr, $g_{t\varphi}=-2m_1 a\sin^2\theta/r+O(r^{-2})$ gives $\mathbf J_{\rm buf}=m_1a\,\hat z$. An additive radial time gauge affects only the gradient at this order. The PN pole-dipole field has the same coefficient with the rest spin, as follows by differentiating the $1/r$ Green function for a point angular momentum current $T^{0i}=-\tfrac12\epsilon^{ijk}S^j\partial_k\delta$. This fixes the normalization independently of the cut integral. The mass dipole convention prevents a translation contribution.

## Map and a two-body consistency check

The horizon vector is assumed fixed to the stated order in a frame transported with the same PN metric that enters the comparison. The agreement below checks frame conversion and order counting only. Independent simulation spin and gauge-matching data would be needed for a physical validation.

The answer for the constant-norm PN spin is $s=R J+O(\epsilon^3)$. For the contravariant spatial components $\mathbf S$ in barycentric coordinates the answer is
$$\mathbf S=(1-U)RJ+\tfrac12 v_1(v_1\cdot RJ)+O(\epsilon^3),\qquad S^0=v_1\cdot RJ+O(\epsilon^3). \tag{1}$$
The spatial factors come from the inverse spatial scale and the rotation-free Lorentz boost. In particular $S^\mu S_\mu=(1+2U)|\mathbf S|^2-(v_1\cdot\mathbf S)^2=|J|^2+O(\epsilon^3)$ to the displayed accuracy. As $b\to\infty$ in the barycentric rest limit the factors become unity and the rotation per orbit vanishes. The charge reduces to the isolated Kerr spin.

Here is a continuum analytic test using the two sides separately. For a vector carried by the horizon frame write $w$ for its spatial coordinate representation. The regular connection, expanded from the metric above using $w^0=v_1\cdot w$ at lowest order, gives
$$\dot w=-\dot U w+2(v_1\cdot w)\nabla U-v_1(w\cdot\nabla U)+2(\nabla\times V)\times w.$$
The dot on $U$ is along the centre. Corrections here and in the next precession equations integrate to $O(\epsilon^3)$ in spin units per orbit. Transforming back to $s=(1+U)w-v_1(v_1\cdot w)/2$ and using $\dot v_1=\nabla U$ gives
$$\dot s=\Omega_F\times s,\qquad \Omega_F=\tfrac32 v_1\times\nabla U+2\nabla\times V.$$
Thus for $r=x_1-x_2,\ v=v_1-v_2$, the horizon measurement carried into the asymptotic axes predicts
$$\Omega_F=\frac{m_2}{b^3}r\times(\tfrac32v_1-2v_2)
=\left(2+\frac{3m_2}{2m_1}\right)\frac{L_N}{b^3},\qquad L_N=\frac{m_1m_2}{M}r\times v.$$
This agrees, including the mass-ratio dependence, with the independent leading PN spin Hamiltonian $H_{\rm SO}=b^{-3}L_N\cdot[(2+3m_2/(2m_1))s_1+(2+3m_1/(2m_2))s_2]$ and its angular momentum brackets. There is no tilt or phase fit after the initial match.

For example take a quasicircular segment, $f$ the orbital phase from the initial cut, $\lambda=(-\sin f,\cos f,0)$, $\alpha=m_2/M$, $\eta=m_1m_2/M^2$ and $h$ an arbitrary initial spin unit vector. Both calculations give
$$\hat s=h+\eta(2+3m_2/(2m_1))\epsilon^2 f\,\hat z\times h+O(\epsilon^3),\quad |s|/|J|=1+O(\epsilon^3).$$
The coordinate quantities tested by (1) obey
$$\frac{|\mathbf S|}{|J|}=1-\alpha\epsilon^2+\tfrac12\alpha^2\epsilon^2(\lambda\cdot h)^2+O(\epsilon^3),$$
$$\widehat{\mathbf S}=\hat s+\tfrac12\alpha^2\epsilon^2(\lambda\cdot h)[\lambda-(\lambda\cdot h)h]+O(\epsilon^3).$$
The longitudinal and perpendicular residuals cancel separately under the inverse map. For $h=\hat x$ the spurious transverse term is $-\alpha^2\epsilon^2\sin(2f)\hat y/4$, so even an aligned initial comparison and an end-of-orbit check would miss this order of error. For a tilted orbit the leading change in the orbital normal itself is $O(\epsilon^3)$ per orbit and cannot alter the displayed coefficients. The test checks a time-dependent axis as well as the invariant length. It does not validate untransformed production-coordinate spins or infer higher-order accuracy from a finite simulation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002460/)

- [Official expert statement, shard 123, PC-002460](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/123.json). The suggested simulation is an entry point. The requested test here compares analytic coefficients.
- [Black Hole Spin Axis in Numerical Relativity](https://arxiv.org/abs/1708.07325), [Finding black hole spins efficiently during a numerical binary evolution](https://arxiv.org/abs/2608.12211) and the [PN/NR precession comparison](https://arxiv.org/abs/1502.01747) for axis and gauge issues.
- [Cook and Scheel](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.56.4775), [Ireland et al., Appendix B](https://arxiv.org/pdf/1512.05650#page=17) and [precessing asymptotic matching](https://arxiv.org/abs/1608.01033) for the harmonic inner chart and matched framework.
- [Kidder](https://arxiv.org/abs/gr-qc/9506022) for the independent leading spin-orbit equation and [Faye, Blanchet and Buonanno](https://arxiv.org/abs/gr-qc/0605139) for the covariant spin formalism.
