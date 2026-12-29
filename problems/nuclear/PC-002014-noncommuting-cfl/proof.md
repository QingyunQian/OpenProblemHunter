# A noncommuting spatial gluon phase in a matched three-flavor Landau theory

I give an existence construction in a specified effective theory. It is a family of high-density Landau completions with **matching through fourth order in homogeneous spatial color potentials**, and the ordinary non-Abelian magnetic energy. Its higher-order Wilson coefficients are specified below. The answer in this theory is affirmative, with nonzero color magnetic curvature and no negative fluctuation eigenvalue. The construction also identifies what it would take to infer such a phase in microscopic QCD. Matching the screening tensor alone would not suffice.

## Matched input and degrees of freedom

Work at cold neutral gapless CFL stresses in the interior of a regular branch. Gauge color, keep electric charge as a neutralized global charge (no propagating photon), and use local neutral equilibrium for the temporal variables. The EFT is for the locked color order and its spatial currents. Singlet superfluid motion can be included with a separate positive acoustic action.

Here is a prescription for the matching, including the variables eliminated below. Write $\xi$ for the three gaps, any other retained massive gap components, the electric chemical potential and the eight color chemical potentials in the locked frame. The reference function $W(\xi,A)$ is the homogeneous grand potential of dense three-flavor matter in constant spatial color sources, without the pure spatial Yang–Mills energy. One may use the dense mean-field matching of [Fukushima, especially Eqs. (69)–(72) and Figs. 14–17](https://arxiv.org/pdf/hep-ph/0506080). Namely use the diquark cost, electron grand potential and Nambu–Gor'kov determinant with the antisymmetric gaps $\sum_{I=1}^3\Delta_I\epsilon_{Iab}\epsilon_{Ifg}$, chemical shifts $-Q_f\mu_e+\mu_aT_a-\delta_{fs}M_s^2/(2\mu)$, and the spatial source inserted as in Eq. (70) with the conjugate coupling on the hole block. Use a fixed regulator and the normal-state magnetic subtraction of that prescription. Equivalently the construction takes the corresponding renormalized static vertices as input. Use the same scheme throughout. The proof is uniform in their values, including the quartic coefficients.

Write $A_i$ for the locked-frame connection, absorbing the color coupling and multiplying the whole static energy, including $W$, by $g^2$ so that the Yang–Mills coefficient below is canonical. With a color frame $U$ of the nonsingular CFL order, $A_i=U^\dagger g{\cal A}_i U+iU^\dagger\partial_iU$ in a convention where $D_i=\partial_i-ig{\cal A}_i$. Equivalently use the conjugate of the antitriplet frame. This definition keeps spatially varying gap orientation. Local color transformations cancel in $A$. The fixed flavor axes are selected by the mass and chemical stress. Parity implies $W(\xi,-A)=W(\xi,A)$ for scalar gap variables, with parity-related auxiliary components transformed as appropriate.

The matching conditions used are the following.

* $\xi_0$ solves all gap and neutrality equations $W_\xi(\xi_0,0)=0$. The susceptibility block is nonsingular on the neutralized charges and the neutral massive-gap Hessian is positive. Remove exact symmetry directions before this test. Work away from singular gap thresholds, with smooth static vertices through the indicated orders. At nonzero cold temperature the regulated fermionic determinant has a smooth expansion. At strictly zero temperature the same construction applies on smooth branches. It makes no Taylor expansion at the threshold singularity.
* Compute the static color matrix as $\frac13\sum_i W_{A_i^a A_i^b}(\xi_0,0)$ in this normalization. In the conventional color basis $T_a=\lambda_a/2$ the $1,2$ pair is an unmixed degenerate block $-m^2 I$ with $m^2>0$. This is the gCFL instability of Fig. 14 of the cited calculation, for example at cold stresses beyond the onset on its unstable side. Other blocks may be negative, including the mixed Cartan block. No sign is assumed for them.
* Match **all** zero-momentum vertices of $W$ through degree four in $A$ at nearby $\xi$, before solving for $\xi$. More precisely take
$$
 W_4(\xi,A)=W(\xi,0)+\tfrac12W_{AA}(\xi,0)[A,A]
            +\tfrac1{24}W_{AAAA}(\xi,0)[A,A,A,A].
$$
These are simultaneous color and space derivatives of the same potential. An equivalent determinant prescription for a source variation $V$ linear in $A$ in the inverse quark propagator is to expand $-\frac T2\operatorname{Tr}\log(1+S_0 V)$, with $\operatorname{Tr}$ per volume including frequency, internal and momentum sums. Its even terms are $T\operatorname{Tr}(S_0 V)^2/4$ and $T\operatorname{Tr}(S_0 V)^4/8$ before the prescribed subtractions. This includes noncommuting insertions. More microscopic matching data can replace this prescription without changing the argument.

These are local constitutive and regularity conditions, not assumed signs of the nonlinear response. In particular the solution does not require taking an unpaired pressure as the gapless reference. At small $A$ solve
$$
 (W_4)_\xi(\xi(A),A)=0,\qquad W_N(A)=W_4(\xi(A),A).
 \tag{1}
$$
This is a local implicit function with the gap-minimum and charge-stationarity signatures just stated. For instance its leading displacement is $-\tfrac12 W_{\xi\xi}^{-1} W_{\xi AA}[A,A]+O(|A|^4)$ at the original state. This feeds back into the quartic vertex, even in the channels that have no linear charge response. Below all added terms are independent of $\xi$, so (1) remains the **exact** self-consistency prescription of the model. The neutral-gap signature persists by continuity. In the spatial EFT (1) is applied locally, a static local-density truncation.

## An explicit completion and stationary point

Use $\langle B,C\rangle=2\operatorname{tr}(BC)$ on Hermitian color matrices and the bracket $[B,C]_c=-i(BC-CB)$. Write $A=P+Q$ where
$$
 P_i=u_i T_1+v_i T_2,\qquad Q_i\perp T_1,T_2,\qquad
 L=|u|^2+|v|^2,\quad D=(|u|^2-|v|^2)^2+4(u\cdot v)^2 .
$$
Here $Q$ denotes the other color fields, not electric charge. Put $C(A)_{ij}=[A_i,A_j]_c$, $(dA)_{ij}=\partial_i A_j-\partial_j A_i$, with two-form norm summed over $i<j$. The energy is
$$
 \int d^3x\left\{
 W_N(A)+\tfrac12|dA+C(A)|^2+\tfrac12|\nabla A|^2
 +\tfrac{\lambda}{6}L^3+\tfrac{\eta}{4}LD+
 \tfrac{c}{2}L^2|Q|^2+\tfrac16 c_Q |Q|^6
 \right\} . \tag{2}
$$
Here $\nabla$ is an ordinary gradient of the invariant locked variable. Use periodic boundary conditions or compactly supported variations. The extra gradient stiffness is a medium term. The conservative time-derivative completion for these slow variables is $\frac12\sum_i|\dot A_i|^2$ in the locked frame. They describe the spatial gauge polarizations after temporal and gap variables have been eliminated. This is a medium EFT with a preferred rest frame.

For an arbitrarily small fixed scale $r>0$ set
$$
 P^0_1=\frac r{\sqrt2}T_1,\quad P^0_2=\frac r{\sqrt2}T_2,\quad
 P^0_3=0,\quad Q^0=0,\qquad
 F(r)=W_N(P^0)+r^4/8 .
$$
Specify
$$
 \lambda=-F'(r)/r^5,\quad \eta=2m^2/r^4,\quad
 c=(M_-+300r^2)/r^4,\quad c_Q=m^2/r^4,
$$
where $M_-\ge0$ bounds the magnitude of the negative part of the $Q$ Hessian of $W_N$ at this point, for example its operator norm. These are constants in (2), without further field dependence. Since $F'(r)=-m^2r+O(r^3)$, $\lambda>0$ at sufficiently small $r$. In particular this is a choice of sixth-order interactions in a matched EFT. They can be large and are not inferred from the quadratic or quartic matching.

The residual diagonal relabeling about $T_3$ is a simultaneous color and flavor phase in the diagonal CFL frame. It rotates $(u,v)$, and (1) preserves this symmetry. Together with spatial rotations it makes the equal orthogonal frame stationary in every shape direction: a gradient at this frame must be fixed by the diagonal planar rotation, hence lies in the span of the radial and in-plane rotational directions, and the latter derivative vanishes. The $Q$ derivative at every $P$ vanishes as well. A $2\pi$ internal rotation changes sign on $4,5,6,7$ alone. A $\pi$ internal rotation followed by spatial inversion leaves $P$ fixed and changes sign on the two Cartan components. Thus no $P,Q$ mixed Hessian occurs in the homogeneous part. These symmetries also hold for the magnetic commutator norm.

Now $|C(P)|^2=(L^2-D)/4$. At $P^0$ the radial equation is exactly $F'(r)+\lambda r^5=0$. Terms with derivatives give no additional first variation at a constant field after integration. This proves stationarity in all directions with (1) imposed. The condensation energy is $-m^2r^2/3+O(r^4)$ relative to the gapless state. In the unitary color frame these are stationary spatial gluons. Invariantly $C_{12}=r^2 T_3/2$ and $2\operatorname{tr}C_{12}^2=r^4/4$. Thus the phase cannot be unwound into a pure-gradient Goldstone current. It has a selected spatial plane, with an unbroken combined planar rotation.

## Stability including spatial variations

At $Q=0$ the six $P$ components split into the three rotations of the frame and three normal directions. The rotation Hessian and its mixed entries vanish by invariance and stationarity. For the other three rescale $P=r\,p$ and the energy by $r^{-2}$ after subtracting the zero-current constant. Its homogeneous restriction converges in $C^2$ near the unit frame as $r\to0$ to
$$
 -\tfrac12m^2 L(p)+\tfrac16m^2 L(p)^3+\tfrac12m^2 L(p)D(p).
$$
The first two terms have positive second derivative in $L$ at 1. The last is a positive sum of two squares to second order. The three differentials of $L$, $|u|^2-|v|^2$ and $2u\cdot v$ are independent at the equal orthogonal frame. Thus for sufficiently small fixed $r$ there are exactly three rotation zeros and three positive shape eigenvalues. This reasoning retains any finite matched quartic vertex.

For a fluctuation $x+y$, with $x$ in the first two colors and $y$ in the other six, the **quadratic energy** in $y$ from $W_N$ and the added local interactions is at least $150r^2|y|^2$. The remaining homogeneous magnetic terms are
$$
 \tfrac12|\mathcal L y|^2+\langle C(P^0),C(y)\rangle,\qquad
 (\mathcal Lw)_{ij}=[P^0_i,w_j]_c+[w_i,P^0_j]_c .
$$
The second term is bounded below by $-r^2|y|^2$. Indeed $|[B,C]_c|\le|B||C|$ by diagonalizing $B$ and using $(b_i-b_j)^2\le2\operatorname{tr}B^2$.

It remains to control the momentum-linear terms. This matters in a non-Abelian background even when the homogeneous spectrum is positive. They are the integral of
$$
 \langle dx,\mathcal L y\rangle+\langle dy,\mathcal L x\rangle+
 \langle dy,\mathcal L y\rangle,
$$
since $\mathcal L x$ is in color 3. The absolute value of the first and third integrands is bounded separately by $2r|y||\nabla(x+y)|$, using $|dw|\le\sqrt2|\nabla w|$ and $|\mathcal Lw|\le\sqrt2 r |w|$. In the second integrate by parts. The resulting contractions are those of $y_j$ with
$$
 -\sum_i\left([P^0_i,\partial_i x_j]_c+[\partial_i x_i,P^0_j]_c\right),
$$
bounded in the integral by $(1+\sqrt3)r|y||\nabla x|$. Their sum in absolute value is therefore bounded after integration by
$$
 8r |y||\nabla(x+y)|\le
 \tfrac14|\nabla(x+y)|^2+64r^2|y|^2 .
$$
Dropping the nonnegative $\tfrac12|d(x+y)|^2$, the quadratic energy still bounds
$$
 \int d^3x\left[
  \tfrac14|\nabla(x+y)|^2+85r^2|y|^2+
  c_0|x_{\rm normal}|^2\right],\qquad c_0>0 .
$$
This proves absence of any negative mode for **every** wave vector of the EFT. With the stated kinetic term the squared frequencies are the Hessian eigenvalues, bounded below by $|\mathbf k|^2/2$ at nonzero momentum. At zero momentum the 24-mode color sector has three rotational zeros and 21 positive modes. At the original uniform gapless point the matched negative $1,2$ modes and any other negative color modes are present. Thus they have all been removed. The eliminated neutral gaps are locally stable at fixed current by the signature condition, and the positive acoustic spectator has no negative mode.

## Interpretation and checks

[Earlier work on gluonic instabilities](https://arxiv.org/pdf/hep-ph/0602251) motivates looking for spatial order, and [the CFL meson-current calculation](https://arxiv.org/pdf/hep-ph/0603257) addresses a competing current resolution. The noncommuting order above has nonzero gauge curvature. The result concerns a specified completion and regular matching regime. The construction leaves the microscopic sixth-order and derivative matching open. It does not establish that this phase wins in QCD, that the order is globally preferred among other phases, or that gapless-quark transport is described by the conservative kinetic term. Spatial gradients, including those corresponding to nonuniform condensate orientation, were retained in the stability proof. Local neutrality is the stated static effective approximation.

[verify.py](verify.py) checks the commutator normalization and independently constructs the complex Hermitian 24-component Fourier Hessian for quadratic test reference potentials with all eight initial color modes negative. Its test parameter tuples are synthetic checks of the inequalities, not extracted microscopic parameters. Arbitrary regular matched vertex values are covered by the analytic small-$r$ argument.
