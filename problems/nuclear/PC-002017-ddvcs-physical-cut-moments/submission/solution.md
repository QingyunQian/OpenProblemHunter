# PC-2017 · Sharp physical-cut stability for isovector proton moments from two DDVCS skewnesses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Model-independent extraction of the proton quark gravitational form factors A_q(t) and J_q(t)](https://openrsi.foundation/openrsi-physics/commons/p/PC-002017/)

**Full solution**

At leading twist and Born hard matching, complex proton-minus-neutron double deeply virtual Compton amplitudes on an interior physical interval control both A(u−d) and J(u−d) without a profile ansatz. With bounded momentum-weighted variation the modulus is of order the cube root of the amplitude error for my specified interval. I prove upper bounds and matching powers in the signed polynomiality class, and give a separate all-scale flavor null test.

This answers the question for a stated flavor and idealized measurement range at a common factorization scale. It is a deterministic precision theorem, not a fit or a claim of current experimental coverage. It assumes control of the complex amplitude over intervals and a variation budget. Matching, isospin and power uncertainties must enter the amplitude tolerance. Sharpness is for the stated signed class, without certifying positivity or dynamical realizability of each extremal GPD.

## A physical interval and a precision statement

Take $X=H_{u-d}$ or $E_{u-d}$, with isospin symmetry. Use the difference of proton and neutron electromagnetic double deeply virtual Compton scattering (DDVCS) vector amplitudes divided by $e_u^2-e_d^2=1/3$. This cancels isosinglet sea and gluon contributions. The measurement envisaged is helicity-resolved complex Compton amplitudes, including enough target or recoil polarization information to separate $H$ and $E$ and enough interference information to fix the phase. A lepton-pair final state permits two hard photon virtualities. Cross sections without phase information are insufficient for the estimate.

Write $\xi$ for the nucleon skewness and $w$ for the hard coefficient's pole position. Use the leading-twist, Born hard coefficient at scale $\mu$, stripping known normalizations so that
$$\mathcal F_X(w,\xi)=\int_{-1}^{1}\left(\frac1{w-x-i0}-\frac1{w+x-i0}\right)X(x,\xi,t;\mu)\,dx.$$
Take $t=-6\ {\rm GeV}^2$, $\xi_1=3/5,\ \xi_2=3/4$ and $0<w<1/2$ at both skewnesses. The leading kinematics give $w/\xi=(Q^2-Q'^2)/(Q^2+Q'^2)$ for an outgoing timelike photon of mass squared $Q'^2$ and incoming virtuality $-Q^2$. One can keep $Q^2+Q'^2$ fixed and sufficiently large, with $Q'^2/(Q^2+Q'^2)>1/12$ throughout. The transverse-transfer condition $-t\ge4m_p^2\xi^2/(1-\xi^2)$ holds strictly. This specifies an asymptotic kinematic design, not a claim of available luminosity. Neither endpoint needs to be measured as a point. Restricting to a closed subinterval costs an explicitly calculable exponent below.

Compare any two allowed solutions. Suppose the absolute difference of the complex amplitudes is at most $\delta$ on this interval and $\int |x\Delta X(x,\xi,t)|dx\le M$ at each skewness. The latter is an envelope on variation, with no chosen shape. With individual variation cap $M_0$ take $M=2M_0$. With individual experimental and matching error $\epsilon$, take $\delta=2\epsilon$. All errors are in the stripped amplitude convention.

For this experiment, put
$$B=(\delta/4)^{1/3}(3\sqrt M)^{4/3}.$$
I obtain the following simultaneous **diameter** bounds when both channels have these tolerances:
$$|\Delta A_{u-d}|\le (41/9)B,\qquad |\Delta J_{u-d}|\le B.$$
One can always take the minimum with the direct variation bounds on the underlying moments. These estimates are deliberately conservative in constants. The exponent $1/3$ is sharp under the stated signed variation and polynomiality assumptions. In particular there is uniqueness at zero error. No fit of the $x$ dependence is needed.

## Recovering the moment from a physical cut

At one skewness push the real signed measure $x\Delta X(x,\xi,t)dx$ forward by $u=x^2$ to $\mu_*$ on $[0,1]$. Its variation is at most $M$. With $s=w^2$ the difference amplitude is the lower boundary value of
$$F(s)=2\int\frac{d\mu_*(u)}{s-u}.$$
Write $s=(1+z)^2/(4z)$ on the branch mapping infinity to $z=0$. Then
$$G(z)=\frac{F(s(z))}{8z}
=\int\frac{d\mu_*(u)}{1-2(2u-1)z+z^2},\qquad G(0)=\int x\Delta X\,dx.$$
This isolates the desired moment. The coefficients of $H_*(z)=(1-z^2)G(z)$ have an especially useful property. For $\cos\theta=2u-1$ its kernel is
$$\frac12\left(\frac{1+ze^{i\theta}}{1-ze^{i\theta}}+
\frac{1+ze^{-i\theta}}{1-ze^{-i\theta}}\right).$$
Thus the two Jordan parts give analytic functions $H_+,H_-$ with positive real part and central values equal to the two masses $M_\pm$. Zero parts can be omitted.

For either part, $\Re\sqrt{H_\pm}\ge |H_\pm|^{1/2}/\sqrt2$. The mean-value property and subadditivity give, with normalized angular measure,
$$\int |H_*(re^{i\theta})|^{1/2}\frac{d\theta}{2\pi}
\le \sqrt2(\sqrt{M_+}+\sqrt{M_-})\le 2\sqrt M.$$
Hence $H_*$ belongs to Hardy space $H^{1/2}$. Its central log modulus is bounded above by the boundary average of its log modulus. This follows from subharmonicity or Hardy factorization, with possible inner factors only decreasing the central value. For a direct limit argument the displayed bound makes the positive parts of the logarithms uniformly integrable, and Fatou controls their negative parts.

On the boundary $s=\cos^2(\theta/2)$. Reality supplies the conjugate bank. The measured arc pair for $w_l<w<w_h$ therefore has normalized length
$$\alpha=\frac2\pi(\arcsin w_h-\arcsin w_l).$$
There $|H_*|\le\delta/4$. On the complement use Jensen's inequality on $|H_*|^{1/2}$. This gives
$$|G(0)|\le(\delta/4)^\alpha
\left(\frac{2\sqrt M}{1-\alpha}\right)^{2(1-\alpha)}.$$
The chosen interval has $\alpha=1/3$. This construction uses actual complex boundary values on the physical cut. Unmeasured parts of the discontinuity and any cancellations between them are allowed. An imaginary part alone gives no corresponding arc modulus bound.

## Separating the moments and evolving them

For the two $H$ moments $m_i$ the intercept is $(25m_1-16m_2)/9$, since the squared skewnesses are $9/25$ and $9/16$. This gives the first bound. At either skewness half the sum of the $H$ and $E$ moments gives $J$, because their D-terms cancel. More generally use the individual bounds in these linear combinations. A single skewness for $H$ alone permits $A$ to trade against $D$ even when its moment is precisely known.

At another scale, both nonsinglet spin-two quantities evolve by the same multiplicative moment factor. In leading-log massless QCD within a fixed flavor interval it is
$$U_2(\mu',\mu)=
\left[\frac{\alpha_s(\mu')}{\alpha_s(\mu)}\right]^{32/(9\beta_0)},\qquad
\beta_0=11-2n_f/3.$$
Indeed the second Mellin moment of the leading quark splitting function is $-4 C_F/3=-16/9$ in the $\alpha_s/(2\pi)$ convention. The same local spin-two nonsinglet operator supplies both form factors. Multiply diameters by $|U_2|$ and intersect allowed regions after evolution. Hard-kernel corrections are distinct from this moment evolution. The stated result requires the residual higher-order and power contributions to the Born-convention amplitudes to be included in the error envelope. It does not assume that arbitrarily small experimental errors control those corrections automatically.

## Sharpness in the signed class

For $0<\eta<1$ and measured conjugate arcs $E$, let
$$g(z)=\exp\left[\log\eta\int_E
\frac{e^{i\theta}+z}{e^{i\theta}-z}\frac{d\theta}{2\pi}\right].$$
It has real Taylor coefficients, modulus $\eta$ on the arcs and one off them almost everywhere, and $g(0)=\eta^\alpha$. Let $h=(1-z^2)g$. The bounded harmonic function $\Re h$ is the Poisson integral of its real boundary values. Since $h(0)$ is real, the Herglotz integral of those signed values gives $h$ itself. By evenness push the angular measure $\Re h\,d\theta/(2\pi)$ to $u=(1+\cos\theta)/2$. The symmetrized kernel above recovers $H_*=h$, hence $G=g$. Its variation is at most two. The measure has a density $r(u)$ because the pushforward is absolutely continuous. In fact $|1-e^{2i\theta}|=2|\sin\theta|$ cancels the Jacobian singularity at both ends.

Choose $\Delta X(x,\xi,t)=\mathrm{sgn}(x)r(x^2)$, independent of $\xi$, and scale it by $M/2$. Its weighted pushforward has the required normalization. All Mellin moments are constant polynomials in $\xi$ and its zeroth moment vanishes. The amplitude difference is $4M\eta$ in modulus on the measured arcs and its moment is $(M/2)\eta^\alpha$. Taking $\eta=\delta/(4M)$ for small errors establishes the power lower bound. The same deformation works at both skewnesses. Applied to $H$ alone it shifts $A$ and half as much $J$. Applied to $E$ alone it shifts $J$ independently. A factor of $t$ normalized to one at the test transfer can preserve the forward distributions at $t=0$. This extremal argument establishes conditioning in the signed class. Additional positivity, flavor, or nonperturbative input can shrink that class.

## Limits of the measurement

Ordinary DVCS locks the pole to the skewness and supplies no positive-length arc at fixed $\xi$. The zero exponent in this estimate is not by itself a proof of nonuniqueness for that experiment. There is, however, a separate exact flavor ambiguity for proton electromagnetic data alone. Opposite $d,s$ changes with equal electric charges, leaving the singlet unchanged, cancel in both amplitudes and retain this cancellation under massless flavor-blind QCD evolution. Their nonsinglet spin-two moments need not vanish. Neutron data with isospin rotate the light flavors and remove this particular obstruction for the stated $u-d$ target. Extracting all flavors needs further independent flavor information.

Finite scattered samples do not imply a uniform arc tolerance without interpolation control. For example a proven Lipschitz bound $L$ on each complex amplitude and sampling fill distance $h$ in $w$ adds $2Lh$ to the pairwise tolerance. Without such information one should not use the continuum precision estimate for a sparse scan. The role of a second photon virtuality here is precisely to create an interval whose coverage, uncertainty and hard matching can be audited separately.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002017/)

- [Official PC-002017](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/100.json), [subthreshold result #415](https://github.com/OpenRSI-Foundation/physics-commons/issues/415), [fixed-order spacelike shadows #3434](https://github.com/OpenRSI-Foundation/physics-commons/issues/3434).
- [Deja et al., DDVCS amplitudes and kinematics](https://arxiv.org/abs/2303.13668), [proton form-factor review](https://arxiv.org/abs/2303.08347), [shadow GPD phenomenology](https://arxiv.org/abs/2303.12006).

## Prior work on this problem

[Submission #415](https://github.com/OpenRSI-Foundation/physics-commons/issues/415) treats finitely many subthreshold points and a zero-skewness lattice example. [Submission #3434](https://github.com/OpenRSI-Foundation/physics-commons/issues/3434) on PC-9950 studies continuum shadows for ordinary spacelike DVCS. My measurement variable varies independently of skewness on the physical cut. I obtain a sharp noise exponent there and separate the D-term with two nonzero skewnesses. The exponent and proof do not use the finite-node subthreshold alternation formula.
