# A uniform channel tail for PC-9141

This supplements the [fixed argument of Qingyun Qian and Huai-Ming Yu](https://github.com/QingyunQian/OpenProblemHunter/blob/39b52a2e9efe2caa56079083b3e660c2c5069949/problems/PC-009141-normal-resonance-bands/README.md) in [#4979](https://github.com/OpenRSI-Foundation/physics-commons/issues/4979). Its listed credit covers the lower bound. I address the extra step needed for equality (1) and give a moving-edge consequence. All results here concern the same warped model.

## Setting and estimate

Let $Y^m$ be closed and negatively curved, $m\ge2$. On a rank $q\ge1$ Euclidean bundle with metric connection use the metric $dr^2+\sinh^2r\,g_{\rm vert}+\cosh^2r\, g_Y$ of the linked argument. Write $A=-\Delta_g\ge0$ and $V=0$. Fix $h>0$ small, $\rho=(m+q-1)/2$, and $z=h^2(\rho^2+\lambda^2)$ on the branch near $\lambda=\sqrt E/h$, $E>0$. We use **only the existence** of the meromorphic continuation

$$
 \mathcal R(\lambda)=(h^2 A-z)^{-1}: L^2_{\rm comp}\longrightarrow L^2_{\rm loc}
$$

from the physical side, as stipulated in [PC-9141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9141). This also follows from even asymptotically hyperbolic resolvent theory in this model, see [Datchev and Dyatlov, Section 1](https://arxiv.org/pdf/1206.2255). Its pole set and multiplicities are not assumed.

As in the original argument, the angular Hilbert space on the unit sphere bundle has an orthonormal basis indexed by the harmonic degree $\ell$ and connection Laplacian eigenvalue $\mu$, with a further basis index in each eigenspace. Denote individual channels by $\alpha$. For $q=1$ use degrees 0 and 1 for the two parities. In the radial measure $w\,dr=(\sinh r)^{q-1}(\cosh r)^m\,dr$ the operator on one channel is

$$
 A_\alpha=-w^{-1}\partial_r(w\partial_r)
     +\frac{d_\ell}{\sinh^2r}+\frac{\mu}{\cosh^2r},
 \qquad d_\ell=\ell(\ell+q-2)\ge0 .
$$

Indeed the horizontal derivative preserves degree and spherical measure, and the angular and horizontal energy forms become diagonal after integration over the sphere bundle. Projection preserves the regular condition at zero. For a smooth input its fiber Taylor terms of degree $k$ project to zero unless $k=\ell+2j$, and each surviving term is a smooth harmonic polynomial times $r^{2j}$. The same expansion with derivatives follows by projection of Taylor remainders. The form decomposition therefore extends from smooth compactly supported inputs by closure, including both parities when $q=1$. In particular the physical resolvent is diagonal. For a radial cutoff $\chi$ the same holds for the continued $K=\chi\mathcal R\chi$ by continuation of individual matrix elements.

Take $\chi$ smooth, equal to 1 near the zero section and supported in $r<b$. Let $P_{>T}$ project onto channels with $d_\ell+\mu>T$. For any compact window in the continuation region in $\Re\lambda>0$ there is $T_0$ such that for $T\ge T_0$, the tail $P_{>T} K P_{>T}$ extends holomorphically through the window with

$$
 \sup_\lambda\|P_{>T} K(\lambda) P_{>T}\|_{L^2\to L^2}
 \le \frac{C}{1+T}.
 \tag{4}
$$

The constant and threshold can depend on the window, $h$ and $\chi$. No uniformity as $h\to0$ is needed. We first identify poles at each fixed $h$ and then count them exactly.

## Proof of (4)

**Only finitely many candidate channels.** Cover the window with finitely many open disks whose closures are in the right half-plane of continuation. Choose each boundary $\Gamma$ disjoint from the discrete poles of the full continuation and the channel candidates below. On annular tests the single-channel Green formula from #4979 has regular and outgoing solutions with Wronskian proportional by a holomorphic nonzero factor to

$$
 \frac{\Gamma(c)\Gamma(-i\lambda)}{\Gamma(a_+)\Gamma(a_-)},
 \quad a_\pm=(c-i\lambda\pm iR)/2,\quad c=\ell+q/2,\quad R^2=\mu-(m-1)^2/4.
$$

This follows from the [Gauss connection formula](https://dlmf.nist.gov/15.8#E4). The outgoing hypergeometric series at $1-\tanh^2 r$ has denominator parameter $1-i\lambda$, so there are no exceptional parameters here. In this half-plane the only possible zeros occur at

$$
 \lambda=R-i(q/2+\ell+2j),\qquad R>0,\quad j\in\mathbb N_0 .
$$

Purely imaginary $R$ cannot contribute. The imaginary part bounds both $\ell$ and $j$ on the closed disks, the real part bounds $\mu$, and each fixed degree gives a compact-base elliptic spectrum. Thus only finitely many channels can occur. Take $T_0$ above all their $d_\ell+\mu$. This uses no interchange with an infinite mode sum.

**Boundary estimate.** On $\Gamma$ the full localized resolvent is uniformly bounded on $L^2$ with any fixed, slightly enlarged cutoffs. The equation $(h^2A-z)\mathcal R f=f$ holds by continuation. Interior elliptic estimates on that enlarged set give

$$
 \|K(\lambda) f\|_2+\|A K(\lambda) f\|_2\le C_\Gamma\|f\|_2 .
$$

In detail, apply the interior $H^2$ estimate to $u=\mathcal R(\lambda)\chi f$ on a compact neighborhood of the support of $\chi$, using $Au=h^{-2}(zu+\chi f)$ there. Multiplication by $\chi$ then gives the asserted graph bound. It is used solely on the boundary, so poles inside the disk cause no circularity.

For $f$ in one channel, $v=K(\lambda)f$ belongs to that channel and is supported in $r<b$. Nonnegativity of the radial form and both potentials gives

$$
 \left(1+\frac{d_\ell+\mu}{\cosh^2 b}\right)\|v\|_2^2
 \le \langle(1+A)v,v\rangle
 \le C_\Gamma\|f\|_2\|v\|_2 .
$$

Consequently the boundary norm for that block is at most $C_\Gamma\cosh^2 b/(1+d_\ell+\mu)$.

**Inside the disk.** For a high block, pair against smooth radial inputs and outputs supported away from zero in that channel. The scalar Green formula is holomorphic on the whole disk. It agrees with the continued pairing wherever regular by uniqueness of continuation. Its value inside is therefore given by the Cauchy integral of the boundary block paired against the tests. The operator-valued Cauchy integral defines a norm-holomorphic block there. By the scalar maximum principle and density the boundary norm estimate holds throughout the disk, including points where the full operator may have a pole.

There are finitely many basis channels with $d_\ell+\mu\le T'$ for each finite $T'$, also for $q=1$. Finite sums over $T<d_\ell+\mu\le T'$ converge uniformly in operator norm as $T'\to\infty$, since on an orthogonal direct sum the norm is the **supremum** of the block norms. The limit agrees with the projected continuation off its poles on all finite sums of annular tests, hence on $L^2$. This proves (4).

## Residues and count

The high tail contributes no negative Laurent coefficients. For the finitely many remaining channels each annular matrix element has at most a simple pole. At a candidate precisely one reciprocal gamma factor vanishes simply, the other argument being $-j-iR$. The two radial solutions become proportional and their nonzero product gives a rank-one residue per angular basis vector. It is detected on an open annulus where $\chi=1$, by uniqueness for the ordinary differential equation. The bounded Laurent coefficients on $L^2$ are determined by the annular pairings, since the zero section has measure zero. In particular vanishing of all higher polar terms and the rank-one assertion pass to the full block by density. Coincident residues add in mutually orthogonal channels. Allowing the cutoffs to exhaust the manifold gives the same rank for the map from compactly supported to locally square-integrable functions, since any finite set of independent images can be detected on a sufficiently large compact set. The change of parameter has $dz/d\lambda=2h^2\lambda\ne0$, so the contour rank in the problem is exactly the stated channel count.

Using the fixed-degree local frequency law (3) from [the original proof](https://github.com/QingyunQian/OpenProblemHunter/blob/39b52a2e9efe2caa56079083b3e660c2c5069949/problems/PC-009141-normal-resonance-bands/README.md#counting-in-a-fixed-width-window), this yields

$$
 \lim_{h\downarrow0} h^{m-1}N_h(\gamma)=
 \frac{m\omega_m\operatorname{vol}(Y)}{(2\pi)^m} E^{(m-2)/2}
 \sum_{t\ge0}\binom{q+t-1}{t} H(\gamma-2b_t\sqrt E),
 \qquad b_t=q/2+t ,
$$

where $H$ has values $0,1/2,1$ for negative, zero and positive arguments and $\omega_m$ is unit ball volume. Only bounded $t=\ell+2j$ enter, since the window forces $\lambda=\sqrt E/h+O(1)$. The binomial coefficient sums the harmonic ranks over these decompositions of $t$.

For a width $\gamma(h)=2b_t\sqrt E+\eta h+o(h)$ the weight of band $t$ is instead

$$
 \min\{1,\max\{0,1/2+\eta\sqrt E/(2b_t)\}\}.
$$

Indeed with $R=\sqrt E/h+u$ the real window has limiting interval $[-1/(2\sqrt E),1/(2\sqrt E)]$, and $-\Im z/h=2b_t(\sqrt E+hu)$ cuts it at $u\le\eta/(2b_t)+o(1)$. The ratio of lengths gives the displayed weight by (3), with endpoints squeezed between fixed intervals. Lower bands keep weight one and higher ones weight zero. This recovers the half-weight for fixed threshold and uses no claim about general fractal trapping.
