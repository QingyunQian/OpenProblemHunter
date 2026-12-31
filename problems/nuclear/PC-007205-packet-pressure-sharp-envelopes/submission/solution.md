# PC-7205 · Exact wave-packet uncertainty bands for pressure and shear at fixed width and mean momentum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does a relativistic hadron have a packet-independent three-dimensional pressure profile?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007205/)

**Full solution**

For every positive Newton–Wigner rms width and prescribed mean momentum, every fixed nonzero D-stress profile has unbounded worst-case relative error over packets with no common energy cap. Even after separate moment normalizations, pressure and shear shapes can differ by arbitrarily close to one in a low-transfer test. I give sharp two-sided spectral formulas for the spread in every resolved radial bin, exact second moments for all packets, and the sharp small-width asymptotics of their upper envelopes for spin zero and spin-averaged spin one-half.

The claim concerns universality over preparations specified by width and mean momentum, without a beam-energy cut or a fixed momentum shape. As in the physical nontrivial D-term case, D is real, polynomially bounded for spacelike transfers, continuous at zero and D(0) nonzero. The uncertainty bands are functions of the input form factor and experimental resolution. They are worst-case envelopes, without a probability law on packets. The main formulas concern equal canonical spin mixtures, and §3 also gives the enlarged band allowing spin rotations. They do not rule out agreement for a specially constrained family of preparations.

## 1. Question quantified

What uncertainty should accompany a three-dimensional D-term pressure or shear if the localization width and mean momentum are specified, but the preparation is otherwise unknown? I give the sharp range of **each linear resolved reading** of the two radial profiles. This includes a profile at any radius after a specified smooth spatial resolution, and any real linear combination of bins. I also give a shape test independent of the magnitude. The result holds at **each** positive width. Thus there is no interval below the hadron size with a universal nonzero profile on this class.

Use the Newton–Wigner rms radius at time zero, in canonical spin states. In momentum space take a scalar packet $\psi$ of norm one in $L^2(d^3p)$, with
$$\langle i\nabla_p\rangle=0,\qquad\int |\nabla_p\psi|^2=R^2,\qquad\langle p\rangle=P.$$
For spin one-half average equally over the two canonical spin labels, using the same envelope. We may work throughout with smooth finite-energy preparations. No common upper bound on energy or on momentum variance is assumed. For a prescribed boost of an individual state one must of course boost its spin amplitudes too. Fixing the mean momentum does not impose such a relation between different states.

Assume mass $m>0$ and a real spacelike form factor $D$ continuous at zero with $D(0)\ne0$, locally bounded and of at most polynomial growth. This includes slow ultraviolet falloff. No unsmeared central value is required. Earlier [#8449](https://github.com/OpenRSI-Foundation/physics-commons/issues/8449) showed large numerical spreads for selected profiles and widths. The issue here is optimization over the entire class at one and the same width and mean, including the spin-averaged case.

## 2. Exact kernel

Put $q=p'-p$, $E=\sqrt{m^2+p^2}$, $E'=E(p')$, and $t=(E'-E)^2-q^2\le0$, with $q^2$ Euclidean. With relativistic momentum-state normalization, include $1/\sqrt{2E}$ in each packet coefficient. In the convention with scalar matrix element $(\Delta^\mu\Delta^\nu-g^{\mu\nu}t)D(t)/2$, the D-generated spatial stress has kernel
$$K_{ij}(p',p)=\frac{D(t)}{4\sqrt{E'E}}(q_iq_j+\delta_{ij}t)\,C(p',p),\tag{1}$$
$$C_0=1,\qquad C_{1/2}=\frac{\sqrt{(E'+m)(E+m)}}{2m}\left(1-\frac{p'\cdot p}{(E'+m)(E+m)}\right).$$
Indeed for spin one-half multiply the scalar matrix element by $\bar u(p')u(p)/(2m)$ and trace over the two equal canonical labels. The Pauli cross product has zero trace. In particular $C(p,p)=1$. The stress is the double integral of $\psi^*(p')\psi(p)K_{ij}(p',p)e^{-iq\cdot x}/(2\pi)^3$. These formulas apply throughout the intermediate regime without replacing the transfer by its Breit value.

Define radial pressure and shear by angularly averaging $T_{ii}/3$ and $\tfrac32(\hat x_i\hat x_j-\delta_{ij}/3)T_{ij}$, respectively. This projects anisotropic preparations onto the same observables used in a spherical plot. The full anisotropic stress is still given by (1). For a smooth radial reading, write its tensor test as $F_{ij}(x)$ with the corresponding projectors, regularized at zero if needed. More generally take any real even Schwartz tensor test, including a shell convolved with a Gaussian resolution function. Define $K_F$ by multiplying (1) by $\widehat F_{ij}(q)/(2\pi)^3$ and summing, with $\widehat F=\int e^{-iq\cdot x}F(x)d^3x$. The answer is $\langle K_F\rangle$.

This real symmetric operator is bounded. For the spin factor use $|\bar u(p')u(p)|\le2\sqrt{E'E}$ and for both spins use $|t|\le q^2$. Absolute row and column integrals are bounded by the same integrable function of transfer after integration. Moreover $C/\sqrt{E'E}\to0$ as $|p|\to\infty$ at fixed $q$, uniformly for $q$ on compact sets. For spin one-half this follows from the parentheses in (1). Hence two probability packets entirely at large momenta give arbitrarily small readings, by the same integral bound and a split into bounded transfers and its integrable tail.

## 3. Sharp prescription for a published uncertainty band

Set $Q=-\Delta_p$ with form domain $H^1$. For each bin or signed combination of bins compute the scalar convex minimization
$$U_R(K)=\inf_{\lambda\ge0}\left\{\lambda R^2+\sup\operatorname{spec}(K-\lambda Q)\right\}.\tag{2}$$
The exact lower and upper endpoints, understood as infimum and supremum, are
$$\boxed{[-U_R(-K_F),\ U_R(K_F)]}.\tag{3}$$
In particular the total spread is $U_R(K_F)+U_R(-K_F)$. For a published prediction $b$ the worst absolute error is $\max(|b+U_R(-K_F)|,|b-U_R(K_F)|)$. The minimax absolute prediction is the midpoint with half the spread as its error. The endpoints are independent of $P$. This last result depends essentially on allowing arbitrary shape and arbitrarily high finite energies. Different bins need not have simultaneous extremizers. Applying (2) also to signed combinations gives the support function of the joint closed convex hull. The formula can be evaluated by nested real smooth Galerkin spaces dense in $H^1$, minimizing the top matrix eigenvalue plus $\lambda R^2$ on each. Convergence follows from the primal approximation below. No preferred packet or fitted profile is an input to (2).

**Proof.** Initially relax to $\langle Q\rangle\le s$ with $s=R^2$, and drop both means. The supremum $v(s)$ is finite, nondecreasing and concave. To see concavity start with mixtures of finitely many real vectors in their finite-dimensional span. For real positive semidefinite density matrices of trace one satisfying the one cost inequality, every extreme point has rank one. Otherwise a nonzero symmetric perturbation supported on the range can preserve trace and cost (at least three symmetric entries and at most two constraints), and both sufficiently small signs preserve positivity. Thus mixtures cannot beat a real vector. The same argument covers complex vectors by taking their real and imaginary parts. Mixing approximate optimizers proves concavity. For $s>0$ there is a supporting slope $\lambda\ge0$, so for every normalized vector $\langle K\rangle-\lambda\langle Q\rangle\le v(s)-\lambda s$. The spectral variational principle proves (2), since the opposite bound is immediate. The identical argument in finite-dimensional spaces, once feasible with slack, proves the Galerkin assertion by density. Indeed continuity of $v$ on the positive axis allows strict cost slack before approximation.

It remains to restore all constraints. Choose a real compactly supported smooth near-optimizer with cost $s_0<s$ and momentum mean $P_0$. Give it probability $1-\delta$. Give two further identical real radial smooth bumps probability $\delta/2$ each. Their individual gradient costs are set to $(s-(1-\delta)s_0)/\delta$ by dilation, and their momentum centers are
$$[P-(1-\delta)P_0]/\delta\ \pm L n$$
for any unit vector $n$. Choose $L$ large enough for pairwise disjoint supports. The superposition of the three probability amplitudes with square-root weights now has exactly the required mean and width. Its position expectation vanishes by reality. The change in every fixed bounded reading is $O(\sqrt\delta)$, so all the suprema and infima are unchanged. This proves sharpness, including at exact width rather than just below a width cap.

### Allowing spin rotations across the packet

One can also ask for the sharp band when unpolarized preparations include momentum-dependent spin rotations, as encountered after a boost. Use the same quadratic position cost, now averaged over the preparation, in the observation frame. Replace the scalar $C_{1/2}$ by its full two-by-two kernel before tracing,
$
\mathcal C(p',p)=
\frac{\sqrt{(E'+m)(E+m)}}{2m}
\left[I-\frac{(p'\cdot p)I+i\boldsymbol\sigma\cdot(p'\times p)}
{(E'+m)(E+m)}\right].
$
For instance a specified spin rotation $U(p)$ of a common envelope uses $\tfrac12\operatorname{tr}(U(p')^\dagger\mathcal C(p',p)U(p))$ in the reading. The normalization of a boosted envelope is to be taken in the observation-frame measure. For fixed transfer the extra numerator is $O(|q|\,|p|)$ at large momentum, so the same boundedness and decay arguments apply.

Over the enlarged class use (2)–(3) on two-component wave functions, $Q$ acting diagonally. This gives both an upper bound for arbitrary mixtures and sharp endpoints realized in the limit by unpolarized ones. In the finite-span argument a rank-two-or-higher Hermitian density allows a nonzero Hermitian perturbation preserving the two real constraints. Thus pure spinors suffice for the relaxed problem. Use a smooth compactly supported spinor, restore the exact cost and momentum using the disjoint bumps with a fixed spin, then mix the resulting normalized spinor $\Psi(p)$ equally with $i\sigma_y\overline{\Psi(p)}$. This antiunitary operation keeps momentum and cost, reverses mean position and commutes with the reading kernel because it fixes $i\boldsymbol\sigma$ and all scalar coefficients are real. The two spinors are orthogonal pointwise with equal norms. Their mixture has zero polarization at each momentum, vanishing mean position and the same reading. Equivalently the two columns are the same envelope times a momentum-dependent spin frame up to a constant sign. This proves sharpness without imposing a specified boost from a fixed initial profile. The moments below are unchanged, since $\mathcal C(p,p)=I$, and the canonical examples proving failure of universality remain in this class.

## 4. Closed-form magnitude tests

Two particularly informative readings are second moments, defined by zero-transfer differentiation or equivalently by the corresponding position integrals whenever those converge. Write $p_{\rm rad},s_{\rm rad}$ for the pressure and shear. For either spin,
$$\begin{split}
 M_p&=\int r^2p_{\rm rad}\,d^3x=D(0)\left\langle\frac{1-|p|^2/(2E^2)}E\right\rangle,\\
 M_s&=\int r^2s_{\rm rad}\,d^3x=-\tfrac{15}4D(0)\left\langle\frac1E\right\rangle.
\end{split}\tag{4}$$
Here $p$ inside brackets is momentum. To verify this, the stress starts quadratically in $q$, so all packet overlaps and form factors may be taken at zero transfer for this coefficient. The pressure multiplier is $(p\cdot q/E)^2-2q^2/3$. Apply $-\Delta_q$. For shear the trace subtraction kills the $\delta_{ij}t$ term. Contract $-\tfrac32(\partial_i\partial_j-\delta_{ij}\Delta_q/3)$ with $q_iq_j$ to get $-15$. These identities persist after normalized isotropic spatial smearing.

For either positive weight $w$ in (4), the closure of the normalized moment range is $[0,U_R(w)]$, where $w$ acts by multiplication and the respective normalization factors are $D(0)$ and $-15D(0)/4$. Formula (2) applies because these are bounded real operators. The lower endpoint follows from equal bumps of cost $R^2$ centered at $P\pm Ln$ as $L\to\infty$. Every intermediate value is approachable by translating a real near-maximizer continuously to arbitrarily large momenta at fixed cost below $R^2$, followed by the mean and cost correction. For the upper endpoint the spectral problem reduces to a radial half-line with Dirichlet condition at zero, since the centrifugal term can only lower the spectral supremum. Explicitly use $w(u)+\lambda d^2/du^2$ on $u=|p|>0$. Thus the entire crossover for these readings needs only a one-dimensional spectral problem, even for prescribed nonzero mean momentum.

At small width, the sharp envelopes are
$$ U_R(1/E)=R+O(mR^2),\qquad U_R((1-|p|^2/(2E^2))/E)=R/2+O(mR^2).\tag{5}$$
Indeed $\langle1/u\rangle\le R$ from $\int|\nabla\psi+R\hat p\psi|^2\ge0$ and $\operatorname{div}\hat p=2/u$. Equality holds for a normalized $e^{-Ru}$. The inequality $\langle1/u^2\rangle\le4R^2$ follows likewise by completing the square with $p/(2u^2)$. Both weights differ from their massless leading terms by at most $m/u^2$ since $0\le1/u-1/E\le m/u^2$ and $m^2/E^3\le m/u^2$. This proves (5) with absolute error at most $4mR^2$. At large width both envelopes tend to $1/m$ by dilation toward zero momentum, using the constraint-restoration argument. In particular there is a factor-of-two variation in the limiting *ratio* $|M_s/M_p|$ between slow and ultrarelativistic preparations.

## 5. Relative accuracy and shape separately

At every fixed $R,P$ there are nonzero readings in (4), but both can simultaneously approach zero. The two distant bumps above also make the entire stress tend to zero in any fixed band of momentum transfers, uniformly by (1). The same applies to the $L^2$ norm after Gaussian smearing by dominated convergence and Plancherel, including to the radial projections. For each finite smooth packet both radial profiles are nonzero by (4). Thus a common nonzero prediction has **unbounded** worst error divided by the true norm. The zero prediction has relative error one. The minimax relative accuracy is exactly 100 percent error.

Normalization cannot restore a universal shape. Use the angular average of the Fourier pressure and of $\tfrac32(\hat q_i\hat q_j-\delta_{ij}/3)\widehat T_{ij}$ as the two radial transforms. The latter is the order-two spherical Bessel transform of the radial shear up to sign, by rotational projection. Divide each by $q^2$ times its own nonzero small-$q$ coefficient, making the normalized value at zero one. Fix a smooth reference packet with the required $R,P$. At any sufficiently small fixed $q_0>0$ both its normalized values are as close to one as desired.

Now take a real radial unit bump supported on $|p|<\epsilon$, of gradient cost $C/\epsilon^2$ by scaling a fixed bump. Add a pair of distant bumps of fixed individual cost $R^2/2$. Assign the central bump probability $b=(R^2/2)/(C/\epsilon^2-R^2/2)$, and the others equal parts of $1-b$, centered at $P/(1-b)\pm Ln$. This restores $R,P$ exactly. For $2\epsilon<q_0$ the central bump has no self-overlap at transfer $q_0$. The separated supports forbid cross-overlaps there too. The remaining readings are $O(1/L)$ at fixed transfer by (1), since $C_{1/2}$ is bounded at bounded $q$. Meanwhile the magnitudes of both small-transfer coefficients are at least constant times $b$ by (4). Taking $L b\to\infty$ makes the two normalized shapes tend to zero at $q_0$. Thus the normalized shape discrepancy of each profile can be at least $1-\eta$ for any $\eta>0$, even in an arbitrarily low transfer band. This avoids a comparison set by unresolved central singularities.

## 6. Relation to the transverse stress

For a fixed scaled family $\psi_\delta(p)=\delta^{3/2}f(\delta(p-P))$ with centered real smooth compactly supported $f$, the fixed-transfer Fourier stress divided by $\delta$ tends to
$$\frac14\int\frac{|f(u)|^2}{|u|}\,D(-q_\perp^2)\big(q_iq_j-\delta_{ij}q_\perp^2\big)\,d^3u,\quad q_\perp=q-\hat u(\hat u\cdot q),$$
for continuous spacelike $D$. Indeed $E'-E\to\hat u\cdot q$, $C\to1$, and after rescaling the energy factor tends to $1/|u|$. Near zero one can use $(E E')^{-1/2}\le(E^{-1}+E'^{-1})/2$ and local uniform integrability of translated inverse radii. The spin factor is bounded for fixed $q$ by rewriting its numerator as $m(E+E'+2m)-t/2$. Projecting both indices transverse to $\hat u$ gives precisely the transverse stress multiplier in [Freese and Miller, (41)](https://arxiv.org/pdf/2210.03807), averaged with a preparation-dependent measure. This explains the useful limiting shape for specific spherical families. A general packet has the full transfer and overlap in (1), and equations (2)–(5) quantify what is lost without fixing the preparation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007205/)

[PC-7205 accepted result #8449](https://github.com/OpenRSI-Foundation/physics-commons/issues/8449) studied specific packets and form factors. See also [challenge #12325](https://github.com/OpenRSI-Foundation/physics-commons/issues/12325) about unsmeared central values. [Panteleeva et al.](https://arxiv.org/pdf/2211.09596) for localized EMT states, [Freese and Miller](https://arxiv.org/pdf/2210.03807), especially (25) and (41), for the scalar convention and transverse stress, and [Miller](https://arxiv.org/pdf/2507.14388) on localization difficulties.

## Prior work on this problem

[Accepted result #8449](https://github.com/OpenRSI-Foundation/physics-commons/issues/8449) compares selected shapes and form factors numerically. I derive exact worst-case intervals at fixed width and momentum over all shapes under the stated preparation constraints. Following [challenge #12325](https://github.com/OpenRSI-Foundation/physics-commons/issues/12325) I distinguish finite-resolution stress from unsmeared values at the origin.
