# PC-6098 · Continuous insertion of a single random-network layer precludes every Maxwell gap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Complete photonic gaps in infinite isotropic disordered dielectric networks](https://openrsi.foundation/openrsi-physics/commons/p/PC-006098/)

**Partial result**

If arbitrarily large patches can approximate an interface along a continuous insertion of one lattice period, every positive frequency belongs to the spectrum. This holds for the full vector Maxwell operator and separately in both planar polarizations. Only a single interface is needed, and the patches may have arbitrarily small probability. A connected random wall medium with bounded voids satisfies this obstruction at every finite contrast.

A nongapped example alone would not address the existence question. The new restriction applies to an entire class of local supports, even if the underlying periodic medium has a complete gap. No conclusion is drawn for ensembles imposing constraints that forbid such insertions.

## A restriction on the local support of a candidate network

Use $c=1$, magnetic permeability one and scalar $0<e_-\le\varepsilon\le e_+<\infty$. In dimension $d=2$ or $3$, suppose the stationary ergodic law of $\varepsilon$ has the following property. Coordinates are $(x,y)$ with $x$ the normal coordinate and $y\in\mathbb R^{d-1}$. Length units are chosen to make the normal period one. Tangential periods below can also be replaced by any fixed rectangular periods.

There is an interface family $\varepsilon_t$, $0\le t\le1$, periodic in $y$ and continuous in $L^1_{\rm loc}$ as a function of $t$. For some finite $R$ and one fully periodic background $p$ of normal period one,
$$
 \varepsilon_t(x,y)=
 \begin{cases}
 p(x,y)&x<-R,\\
 p(x-t,y)&x>R.
 \end{cases}
 \qquad \varepsilon_0=\varepsilon_1=p . \tag{1}
$$
For each $t$, every bounded box and every positive $L^1$ tolerance, the event of approximating $\varepsilon_t$ on that box has positive probability. This is a support assumption, with no lower bound on the probability. The intermediate interface need not be a sharp slip. One can build an additional layer continuously as the two sides separate.

**Theorem.** Under these hypotheses there is almost surely no gap anywhere in the positive Maxwell spectrum. This holds separately in both planar polarizations. In particular a candidate for PC-6098 must forbid at least one patch along **every** insertion (1). This obstruction applies even to a background with a complete periodic gap and does not involve unbounded uniform regions.

The strategy follows the moving-domain idea of [2]. For Maxwell fields two issues are the infinite-dimensional longitudinal kernel and the interfaces of a two-phase coefficient. We use different but equivalent formulations before and after the cutoff.

## Crossings on long tori

Take a tangential period torus and the normal interval $[-n,n+t]$ for integers $n>R+2$, with its endpoints identified. The two outer patterns match periodically there. Use the magnetic form
$$
 Q(H)=\int\varepsilon_t^{-1}|\operatorname{curl}H|^2,\qquad
 \operatorname{div} H=0,\quad \int H=0 .
$$
The Hilbert space is the indicated closed subspace of $L^2$, the form domain its intersection with $H^1$. In two dimensions take three components independent of the third coordinate, restricting either to the axial component of $H$ or to the two planar components. These spaces are invariant and give the two separate polarizations. Fourier series show that $\|\operatorname{curl}H\|_2=\|\nabla H\|_2$ on the subspace. The form therefore has discrete positive eigenvalues.

For fixed $n$ each ordered eigenvalue is continuous in $t$. Here are details to cover moving dielectric boundaries. Pull back the interval to a fixed one by an affine dilation and use the constant matrix $A=\operatorname{diag}(l,1,1)$ of that dilation, $l=(2n+t)/(2n)$. Transport a field by $H(Ay)=AH_0(y)$, suppressing the fixed shift of origin. This preserves the divergence and zero mean conditions and each polarization. The pulled-back norms depend continuously on $l$ and are uniformly equivalent. The form is the squared norm of a constant-coefficient first derivative depending continuously on $l$, times a bounded square-root weight. The weights converge in measure by (1) and continuity of affine pullback in local $L^1$, the latter following by approximation by continuous functions.

For the upper semicontinuity test a fixed finite-dimensional eigenspace sum in the min–max principle. Bounded multipliers converging in measure act strongly on each fixed $L^2$ vector, so the comparison is uniform on its unit sphere. For the reverse inequality take the first $j$ orthonormal eigenvectors along a subsequence realizing the lower limit for eigenvalue $j$. The curl identity gives a uniform $H^1$ bound. After extraction they converge strongly in $L^2$ and weakly in $H^1$, with orthonormal limits for the limiting norm. For each linear combination the weighted derivatives converge weakly by moving the multipliers onto fixed test vectors. Lower semicontinuity on this $j$-space and min–max prove the claim.

Fix any $\omega>0$. At $t=0,1$ the tori have the **same** background and normal lengths $2n,2n+1$. To include the next interval, use precisely the same construction on $[-n,n+1+t]$. Hence all successive large integer lengths are joined. The count of positive eigenvalues below $\omega^2$ at integer lengths tends to infinity. Indeed use transverse plane waves of normal wave numbers $2\pi j/L$ with $0<|2\pi j/L|<\sqrt{e_-}\,\omega$ and one fixed perpendicular polarization. Every nonzero combination has Rayleigh quotient less than $\omega^2$. In the planar cases choose the in-plane transverse or axial vector as appropriate. Thus there are arbitrarily large lengths with a crossing at $\omega^2$, by continuity. A crossing at an integer endpoint works as well.

## From one interface to the random medium

The first-order system on the torus is
$$
 i\operatorname{curl} H=\omega\varepsilon_t E,\qquad
 -i\operatorname{curl} E=\omega H .
$$
Set $E=i\varepsilon_t^{-1}\operatorname{curl}H/\omega$ at the crossing. The magnetic weak equation holds against all periodic tests because gradients and constants drop out and the two polarizations decouple. Thus both fields are in $H(\operatorname{curl})$. Their two weighted energies are equal.

To unwrap the torus we are free to choose the cut in an ordinary periodic region. More explicitly extend by normal period $L$ and choose a cut point $s$ in $[-3L/4,-L/4]$. On $[s,s+L]$ the extended coefficient agrees with the single interface (1) for large $L$, since shifting by $L$ changes the normal phase by $t$ modulo one. Average the energy in the two end strips of width $L/32$ over these cut points. Each point of the torus is counted for a fraction at most $1/8$ of the choices. Take a cut losing at most this fraction. Multiply by a Lipschitz normal cutoff vanishing at the ends and equal to one beyond those strips, with gradient $O(1/L)$. In the tangential directions repeat over order $L$ periods per axis and apply a cutoff equal to one on the central half and vanishing outside, again with gradient $O(1/L)$. Periodicity and the strip estimate retain a fixed fraction of the energy on this enlarged box. Extending by zero and normalizing gives compactly supported fields with first-order residual $O(1/L)$ in $L^2$, by the curl product rule.

For fixed such fields, replacing $\varepsilon_t$ by a bounded dielectric arbitrarily close in local $L^1$ changes the residual arbitrarily little. Indeed the only new term is $\omega(\varepsilon-\varepsilon_t)E$, which tends to zero in $L^2$ by truncating $E$ at large amplitude. For each chosen box and tolerance the existence of a suitable translate has probability one by ergodicity and positive probability at the origin. One can take a countable union over rational translations because the local $L^1$ inequality is strict and translations are continuous. Take the simultaneous probability-one event for a sequence of crossings for each positive rational frequency. Translating the fields now gives arbitrarily small relative residual in the realized medium.

For completeness the first-order generator is $W^{-1}D$, $W=\operatorname{diag}(\varepsilon,I)$ and $D$ the off-diagonal curl matrix above. It is self-adjoint in the weighted space on the two curl domains. Indeed $D$ is self-adjoint by Fourier transform, and testing the weighted adjoint gives exactly the same domain since $W,W^{-1}$ are bounded. The norms are equivalent. Longitudinal fields in the kernel cannot account for a positive-frequency approximate eigenvector, since the norm of its kernel projection is bounded by the residual divided by $\omega$. Projecting off the kernel gives the physical transverse subspace. The spectral criterion for self-adjoint operators, then closedness of the spectrum, proves the theorem.

## A mixing wall network with bounded voids

Here is one support mechanism in both dimensions. The high-index material is the connected wall region between separated low-index spherical cavities (disks in the plane). Radii and separations below are lengths. First use a stationary unit-intensity Poisson process with independent radii uniform on $(0,0.46)$, retaining only proposals separated from every other proposal by center distance greater than the two radii plus $0.02$. Next use independent unit-intensity Poisson proposals in successive integer rounds, retaining a proposal if no existing center is within distance $2$ and no other proposal of the same round is within distance $2$. Give all these extra cavities radius $0.3$. The selection is invariant under Euclidean motions. It is a translation factor of a mixing process, since finite-window events in finitely many Poisson layers are independent at large separation and approximate general events. It is therefore mixing and ergodic. Mixing precludes nonzero diffraction atoms. For example the covariance of the centered indicator tends to zero, so its spatial average against any plane wave tends to zero. In the spectral representation of the covariance this average extracts the corresponding atom by bounded convergence, and ergodicity identifies the autocorrelation with its ensemble value.

Almost surely every point is within distance $3$ of a center. Otherwise some rational point has distance greater than $5/2$ from all final centers. Each fresh round independently has positive probability to propose an isolated point within $1/4$ of that rational point, with no competitor within $2$. The supposed absence of nearby centers would force acceptance. Use countability. Thus neither phase has arbitrarily large homogeneous balls. The cavity closures are locally finite and separated by a positive wall thickness, so the exterior is connected by detouring finitely many intersections of a segment around the corresponding balls. The radii can vary continuously and entire local configurations can change.

For the support test take a reference cubic or square array of cavities of radius $0.46$ at integer points. Keep normal rows through $x=0$ fixed, translate rows $x\ge1$ by $t$, and insert a new row at $x=(1+t)/2$ with radius $0.46t$, omitting it at zero. This is (1). The surface clearance between a new and an adjacent aligned cavity is $0.04(1+t)$, and all other clearances exceed $0.02$ as well. Every point lies within distance strictly below $2$ of a positive-radius prescribed center, even ignoring the new row, since the largest normal spacing is at most two and the other spacings are one. In any fixed enlarged box the first Poisson layer can realize all these centers and radii within arbitrarily small tolerances, with no other proposals in the box and a surrounding guard region. Radii at the upper endpoint can be approximated from below. Choose the enlargement to protect first-layer retention and prevent any later insertion within reach of the test box. This has positive probability and gives the required $L^1$ support.

The argument uses the crystal only as a local support test. It covers disorder laws with a permissible extra layer regardless of how rarely such a layer occurs. It leaves open whether other amorphous networks that prohibit all these patches can have a complete gap.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006098/)

[1] [Challenge #7260 on the contrast requirement](https://github.com/OpenRSI-Foundation/physics-commons/issues/7260) and [Towards stealthy hyperuniform networks with optimal isotropic complete photonic band gaps using a novel inverse design procedure](https://arxiv.org/abs/2607.13199), for context.

[2] Hempel and Kohlmann, [A variational approach to dislocation problems for periodic Schrödinger operators](https://arxiv.org/abs/1009.3581), for the moving-box idea. The Maxwell argument below is self-contained.

## Prior work on this problem

The contrast clarification [#7260](https://github.com/OpenRSI-Foundation/physics-commons/issues/7260) discusses high-contrast planar constructions for PC-381 ([#184](https://github.com/OpenRSI-Foundation/physics-commons/issues/184), [#1854](https://github.com/OpenRSI-Foundation/physics-commons/issues/1854)). The problem already excludes unbounded homogeneous regions and identifies earlier high-contrast and cell-tiling results. I found no solution under the revised card. The proof adapts the varying-domain spectral counting idea used by Hempel and Kohlmann for periodic Schrödinger dislocations.
