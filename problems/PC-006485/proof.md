# A mass-source response test for the negative-curvature part of a wall

There are two different accuracy questions. A local Markov equation with the resummed negative-mass shell does **not** reproduce the support of a local retarded response, even with perturbative collisions. This does not by itself establish an error in a smooth wall observable at the nominal transport order. Below I give an explicit hard-shell response, a resolution bound and a field-level completion through the first scattering order in a scalar quartic theory.

## 1. A stable stationary example and a local probe

Use an external smooth planar mass profile in a real scalar theory with interaction $g\varphi^4/4!$. Incorporate specified local mass shifts in the reference profile with the corresponding perturbative subtractions. Take
$$
 m^2(z)=L^{-2}(1-\tfrac54 w(z/L)),\qquad
 0\le w\le1,\quad w=1\ \text{on }[-1/4,1/4],\quad
 w=0\ \text{outside }[-1/2,1/2].
$$
Here $TL\gg1$. This is not a homogeneous tachyonic thermal state. In the normal direction, for a normalized test function,
$$
 \langle-\partial_z^2+m^2\rangle\ge
 \|u'\|_2^2+L^{-2}-\tfrac5{4L}\|u'\|_2>0 .
$$
Indeed $\|u\|_\infty^2\le\|u\|_2\|u'\|_2$ by integrating the derivative of $|u|^2$ from both ends and averaging. Thus the quadratic background supports a stationary thermal reference. Work perturbatively about it.

Couple a localized real mass perturbation $J$ to $O=\varphi^2/2$ in the Hamiltonian. Measure the response of the same renormalized local operator. Apart from contact terms its exact kernel is $-i\theta(x^0-y^0)\langle[O(x),O(y)]\rangle$, zero for spacelike separation. The real-time initial value problem has lightlike principal characteristics. Neither the background potential nor local interaction vertices change that domain of dependence.

## 2. The on-shell prediction outside the cone

In the central plateau set $M=1/(2L)$, $E=\sqrt{p^2-M^2}$, $\mathbf v=\mathbf p/E$, and take the hard equilibrium occupation $f_0(E)$ Bose–Einstein. The local on-shell rule for $O$ is the thermal integral of $f/(2E)$ in $d^3p/(2\pi)^3$. The explicit variation of the denominator is a contact term. Linearizing Hamiltonian streaming gives
$$
 (\partial_t+\mathbf v\cdot\nabla)\delta f
 =\frac{f_0'(E)}{2E}\,\mathbf v\cdot\nabla J+\mathcal C\,\delta f+\delta_J C .
$$
Here $\mathcal C$ is the linearized collision operator; the explicit collision variation is allowed. At zeroth order in the interaction, the impulse response away from the source is the divergence of
$$
 \int\frac{d^3p}{(2\pi)^3}\frac{f_0'(E)}{4E^2}\,
 \mathbf v\,\delta^3(\mathbf x-t\mathbf v).
$$
Set $\mathbf u=\mathbf x/t$, $u=|\mathbf u|>1$. The velocity map is one-to-one on the real shell, reverses radial order and has absolute inverse Jacobian $M^3/(u^2-1)^{5/2}$. The susceptibility is therefore
$$
 t^{-4}\,[3F+uF'],\qquad
 F(u)=\frac{M f_0'(M/\sqrt{u^2-1})}{4(2\pi)^3(u^2-1)^{3/2}}.
$$
For $\xi=E/T$,
$$
 3F+uF'=F\,\frac{u^2\xi\coth(\xi/2)-3}{u^2-1}.
$$
Choose the ray with $E=3T$, travelling parallel to the wall near its center. The result is strictly nonzero on an open **spacelike** set. The entire straight segment lies in the plateau. One may use arbitrarily small positive flight times and a compact neighbourhood of this ray. For hard modes the speed is bounded, so no other hard trajectory goes out to the edge of the plateau and back at such times. The calculation is local to the hard sector: a smooth hard-band multiplier equal to one there has no effect. With the uncut local dispersion the same ray selects only that hard momentum in the homogeneous patch. No claim of a physical local momentum filter is involved. A theory of the local observable must supply the missing contributions from outside the local hard-shell approximation.

For regularized hard-mode kernels of finite rate the retarded evolution has the Duhamel expansion $U_0+U_0\mathcal C U_0+\cdots$ with time integrals understood. For example the first scattering insertion is
$$
 \int_0^t ds\int dp\,dp'\,
 W_p\,\mathcal C_{pp'}\,\mathbf S_{p'}\cdot\nabla
 \delta^3(\mathbf x-(t-s)\mathbf v_p-s\mathbf v_{p'}),
$$
where $W=1/(2E)$, $\mathbf S=f'_0\mathbf v/(2E)$ and the measures include the normalization convention for $\mathcal C$. Loss alone weights the free ray by the no-collision probability, and gain concatenates rays. Both scattering and the explicit variation of the collision term start at positive coupling order. Pairing with a fixed smooth test supported inside the nonzero open set proves that no such perturbative collision correction cancels the zeroth coefficient. This is a support obstruction to treating the resummed streaming kernel as a local retarded propagator. It is not a deduction about signals from tracking a single peak.

## 3. What survives a controlled expansion?

On a hard band $E\ge cT$, the excess distance is at most
$$
 \delta x=t(\sqrt{1+M^2/E^2}-1)\le t M^2/(2c^2 T^2).
$$
For flights of order $L$ in this example it is much smaller than $T^{-1}$. More generally if a stable wall has $m^2\le-M^2$ over an interval of length $d$, the Dirichlet sine supported there gives $Md\le\pi$. One cannot take a stable, arbitrarily wide, deeply negative plateau to turn a hard normal crossing into a macroscopic advance.

For a detector test of variation scale $\ell$, translation of the streaming delta relative to a unit-speed ray costs at most $\delta x\|\nabla h\|_\infty$ in its pairing. For the differentiated source use $\|\nabla^2 h\|_\infty$. Taylor expansion of the shift through degree $j$ has remainder bounded by $(\delta x)^{j+1}\|\nabla^{j+1}h\|_\infty/(j+1)!$ for the undifferentiated ray. In a sequence of hard flights use the sum of the advances. Each finite Taylor coefficient is a derivative supported on the luminal ray, or in the closed cone for concatenated unit-speed flights. Equivalently one can expand the retarded streaming resolvent about a luminal one with local differential insertions. Thus weak causal **support** survives through every fixed order of this small-shift expansion with local collisions. This does not show that its coefficients agree inside the cone. A test resolving just the spacelike sliver violates the long-wavelength hypothesis when $\delta x\ll T^{-1}$. Conversely at secular times or with an independently large resummed curvature one must recheck $\delta x/\ell$ and the validity of a local quasiparticle description. The single inequality $TL\gg1$ is not a uniform error statement for all retarded probes.

## 4. A causal completion with collisions

For specificity, here is a prescription for the local response through order $g^2$, including the scattering cut. It specifies the missing response terms without trying to repair a streaming speed by hand. Keep the two-time contour propagator $D=\langle T_C\varphi\varphi\rangle$ with no extra factor of $-i$. Use the full wall inverse, thermal initial correlations and local renormalization. Write $D=D_0+D_0 K D$ with contour convolutions and source insertions in $K$. With these Wick conventions the skeleton insertions are
$$
 K(x,y)=-i J(x)\delta_C(x-y)
 +\frac{-ig}{2}D(x,x)\delta_C(x-y)
 +\frac{(-ig)^2}{6}D(x,y)^3+K_{\rm ct}(x,y).
$$
Include any reference-mass subtraction in the local part. Expand the solution consistently through second order, including iterated tadpoles. Vary with the physical source on the two real-time branches, initially absent. The response $R=\delta D$ obeys
$$
 R=D\left[-i\delta J\,\delta_C+
 \frac{-ig}{2}R(x,x)\delta_C(x-y)+
 \frac{(-ig)^2}{2}D(x,y)^2 R(x,y)+\delta K_{\rm ct}\right]D . \tag{3}
$$
Products inside the square brackets with two displayed spacetime arguments are pointwise. Outer products are convolutions. Take half the variation of the coincident statistical propagator, with the local composite-operator subtractions. The sunset coefficient follows from the $3!$ identical internal contractions, and its variation cuts any one of the three lines. Expanding the outer propagators as well as the bracket is essential. A width on one line omits the response vertex. A local positive-energy shell omits the other frequency sectors and unequal-time spectral response. For a localized normal perturbation one must also keep wall-mode coherences.

At zeroth order the variation is $-G_R(x,y)F_{\rm stat}(x,y)$ for $O$, with $G_R$ the retarded inverse of the wave operator and $F_{\rm stat}$ the symmetrized field covariance. This is already zero outside the cone regardless of the spatial range of $F_{\rm stat}$. Through second order (3) generates the ordinary connected Wick expansion with one mass insertion: tadpole, iterated local terms, sunset and all line variations. Its support follows directly by the closed-time-path cancellation. In the nested-commutator representation each new earlier local insertion must be timelike or null related to at least one later insertion, otherwise it commutes through the later product and drops out. Following these future-directed links from the source ends at the measurement. Such a chain cannot join spacelike separated points. Initial-state averaging and local counterterms preserve the statement. This argument applies to the **sum** at each order. It does not assign causal support to each Wightman line separately.

Thus a local retarded matching can be made by retaining the two-time propagation and the accompanying response vertices to the same collision order, or by supplementing the kinetic answer with the difference between this expansion and its own expansion to that order. The latter subtraction avoids counting the pole contribution twice. No uniqueness of the completion is required. The explicit hard-ray discrepancy concerns pointwise support. An error in a wall-averaged friction coefficient cannot be inferred from it alone. The result addresses the restoration alternative in the question, without claiming a uniform all-time accuracy theorem for a Boltzmann closure.
