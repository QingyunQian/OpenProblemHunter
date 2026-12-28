# Contact and positive-gap hinge powers at √3 differ for a ≥ b

Subtracting the first exponent from the second gives (a−b)/2+1−γ. Equality occurs at b = a + 2(1−γ), for example a = 0, γ = 0.4, b = 1.2. For a ≥ b and γ < 1 the positive-gap exponent is strictly larger.

[Silbert, Liu and Nagel, Eqs. (14)–(18)](https://arxiv.org/pdf/cond-mat/0601012) already give the angle-to-radius Jacobian, the (b−1)/2 law at 2D and the transfer from 120 degrees to √3 D. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9873#issuecomment-8114781069).

Let $x=r/D$, $x_*=\sqrt3$ and $z=3-x^2$. Work at exact hard contact and count unordered pairs per particle. In a stationary isotropic ensemble the distance measure has density $2\pi\rho D^3 x^2g(Dx)$ with respect to $dx$, with $\rho$ the physical number density. This factor and $|dx/dz|$ are smooth and positive at the threshold. The following relations also hold for binned measures before density limits.

## Count the multiplicity before changing variables

A pair at $x$ can have common contacting neighbors only on a circle of radius $\sqrt{4-x^2}/2$ in units of $D$. Three would include two at angular separation at most $2\pi/3$, impossible for $x>\sqrt{8/3}$. There can be at most two in the region of interest and at most one above $x_*$. Write $m_j$ for the distance measures with exactly $j$ common neighbors. The count of all contact angles at all vertices per particle, pushed forward by $x=2\sin(\theta/2)$, is **exactly**
$$
 A=m_1+2m_2,\qquad m=m_0+A-m_2,\qquad m_0+A/2\le m\le m_0+A.
$$
For a normalized angle probability one must first multiply by the mean number of unordered contact pairs per vertex. At $120^\circ$ the derivative $dx/d\theta$ is $1/2$ in radians. A diverging angle density forces a divergence in the radial density at least as strong, and if $m_0$ is bounded the two have the same divergent order up to constants. A finite cusp in the angular marginal alone does not give the radial cusp. At the other endpoint $x=2$, on the other hand, $m_2=0$ and a density proportional to $(\pi-\theta)^b$ contributes $(2-x)^{(b-1)/2}$ to the radial density, without multiplicity ambiguity.

## Resolve the double-neighbor population

For $m_2$ mark the separation $1+s$ of the common neighbors and take $\pi-u$ to be the smaller angle between the original two centers around their common-neighbor axis. Nonoverlap gives $s\ge0$. Two equal circles give the exact equation
$$
 x=\sqrt{4-(1+s)^2}\cos(u/2),\qquad
 z=2s+s^2+[4-(1+s)^2]\sin^2(u/2).
$$
In particular
$$
 0\le s\le\sqrt{1+z}-1,\qquad
 \frac{\partial u}{\partial z}
 =\frac1{\sqrt{z-2s-s^2}\sqrt{3-z}}.
$$
Use the actual population measure on $(s,u)$, without further angular phase-space factors.

**Contact atom.** Suppose the part at $s=0$ has density $h(u)\sim H u^b$ as $u\downarrow0$, $H>0,b>-1$. Its density per $dz$ is asymptotic to
$$
 H (2/\sqrt3)^b z^{(b-1)/2}/\sqrt3 .
$$
A nonzero smooth endpoint value forces the inverse square root divergence. A finite radial density requires a suppression at least linear for a pure power. Without any smoothness, bounded radial density requires that the contact-atom mass in $0\le u\le t$ be $O(t^2)$, by nonnegativity and $z=3\sin^2(t/2)$ at the edge of this bin. A literal coplanar atom would instead produce a delta mass.

**Positive gaps.** Suppose the joint density for $s>0$ is uniformly asymptotic to $B s^{-\gamma}u^a$, $a>-1,\gamma<1$, in the shrinking wedge. Substituting $v=(2s+s^2)/z$ into the exact Jacobian gives
$$
 \frac{dm_{2,+}}{dz}\sim
 \frac{B\,2^{\gamma-1}}{\sqrt3}(2/\sqrt3)^a
 \mathrm B(1-\gamma,(a+1)/2)
 z^{(a+1)/2-\gamma}.
$$
Indeed $s\sim zv/2$, $ds/dv=z/(2\sqrt{1+zv})$ and $u\sim2\sqrt{z(1-v)/3}$. The limiting beta kernel is integrable and bounds the rescaled integrands up to a constant. Thus a regular conditional angle law and a gap exponent below $1/2$ give a **vanishing** one-sided term with possibly infinite derivative, even though exact contact hinges with regular angles diverge. The exponent of unconditioned gaps cannot simply be inserted for the marked one.

## A threshold test

Count pairs with two common neighbors and then record separately whether those neighbors touch. For the touching subset a small-bin mass ratio at angle widths $t$ versus $t/2$ tends to $2^{1+b}$ under the power law. A value strictly below four implies a divergence under this hypothesis. The complementary subset uses the two-variable exponent instead. For example an actual radial divergence of order 0.17 from the contact term alone would require $b=0.66$. A finite offset with a 0.17 power correction need not have this origin. [Silbert et al.](https://arxiv.org/abs/cond-mat/0601012) give finite-compression fits, including their Fig. 13. They do not fix the limiting conditional density used here. Contacts must be extrapolated separately from positive gaps before the bin width is taken to zero. The geometric dichotomy does not select the limiting ensemble exponent without those statistics.
