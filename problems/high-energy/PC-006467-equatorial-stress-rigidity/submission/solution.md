# PC-6467 · A null-stress criterion and sharp concentration rate for the equatorial part of a rotating CFT state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Grey Galaxy dominance and equatorial stress in planar ABJM at finite coupling](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/)

**Partial result**

An exact cylinder Ward identity writes excess energy minus spin as a weighted sum of three null contractions. For uniformly bounded tensor total variation, if the excess has limiting charges E = J > 0, vanishing integrated negative parts of these contractions after angular smoothing in the stated order of limits is equivalent to a chiral equatorial delta of weight E comprising the entire excess. The finite-resolution estimate has optimal square-root scaling. No pointwise dominant energy condition or free gas description is needed.

The proof applies at fixed coupling. The hypotheses concern the difference of stress tensors, so positivity for the full state alone is insufficient. I have not established the needed inequalities or the existence and entropy dominance of the proposed core-plus-gas phase in finite-coupling ABJM.

## A test of the finite-coupling stress prediction

Use the cylinder metric $-dt^2+d\theta^2+\sin^2\theta\,d\varphi^2$. Take stationary, axially invariant one-point functions, as for a neutral density matrix diagonal in energy and axial spin. Hold the 't Hooft coupling fixed throughout. From the total stress divided by $N^2$ subtract a trial smooth, stationary, axially invariant core in the same normalization, allowing smooth convergence of the cores. The candidate core must be specified independently, for instance by continuation of the critical branch at the total twist. Require both stresses to obey the cylinder conservation and trace Ward identities. These are linear, so the difference $T_N$ obeys them. No separate microscopic gas operator is required.

Assume the excess charges obey $E_N\to D$, $J_N\to D$ with $D>0$. Thus the total and trial core have the same leading $E-J$ and differ by macroscopic spin. I give a criterion for the full excess to converge weakly to

$$D\,\ell_\mu\ell_\nu\frac{\delta(\theta-\pi/2)}{2\pi},\qquad \ell=\partial_t+\partial_\varphi\quad\text{on the equator}.\tag{1}$$

The distribution uses the unit sphere area measure. This stronger form of the prediction fixes both the integrated weight and the absence of any further diffuse excess. The test does not require a radial gas profile, dilute particle kinematics or positivity of the local energy density. It tests null projections of the *excess*. There is no general implication from positivity of an operator in each of two states to positivity of their difference.

## A positive kernel for the twist

First use a smooth tensor $T$ and drop the sequence label. Set $s=\sin\theta$, $c=\cos\theta$ and $dA=s\,d\theta\,d\varphi$. In the orthonormal frame $(\partial_t,\partial_\theta,s^{-1}\partial_\varphi)$ write

$$T_{tt}=e,\quad T_{t\hat\varphi}=-m,\quad T_{\theta\theta}=p,\quad T_{\hat\varphi\hat\varphi}=q.$$

The remaining two mixed components vanish. Conservation of the time and axial Killing currents makes $sT_{\theta t}$ and $sT_{\theta\varphi}$ constant in latitude, and smooth poles force both constants to zero. The trace and meridional equations, and the charges, are

$$q=e-p,\quad p'+\cot\theta(2p-e)=0,\quad E=\int e\,dA,\quad J=\int s m\,dA.$$

Use the three quantities

$$a=e+p,\qquad b_+=e-p/2-m,\qquad b_-=e-p/2+m.$$

They are the meridional null contraction and half the co- and counter-rotating azimuthal null contractions. The exact identity is

$$E-J=\int\!\left[w a+\frac{(1+s)^2}{4}b_++\frac{(1-s)^2}{4}b_-\right]dA,\tag{2}$$

$$w=\frac{c^2+3s c(\pi/2-\theta)}4,\qquad c^2/4\le w\le c^2.$$

To prove this, the meridional equation gives $(s^3p)'=s^2 c a$. On each hemisphere integrate inward from the nearer pole. The integral kernel taking $a$ to $p$ is nonnegative, including on the south where both the orientation and $c$ change sign. For any bounded weight $K$, the northern contribution to $\int K p\,dA$ equals the northern integral of $a$ times

$$s c\int_\theta^{\pi/2}\frac{K(u)}{\sin^2 u}\,du,$$

and the same formula works on the south. For $K=1$ this weight is $c^2$. In particular

$$\int p\,dA=\int c^2 a\,dA,\qquad \int|p|\,dA\le\int c^2 |a|\,dA.\tag{3}$$

The weighted $b$ terms in (2) sum to $(1+s^2)(e-p/2)/2-sm$. Their integrated difference from the twist, with the terms subtracted from the twist, is the integral of $c^2e/2+(1+s^2)p/4$. Using (3) and $e=a-p$ makes this $\int Kp\,dA$ with $K=(1+3s^2)/4$. The preceding kernel gives exactly $w$. The upper bound follows from $|\pi/2-\theta|\le|\cot\theta|$. Thus all three weights are between zero and one. The meridional weight is positive away from the equator. This is where conservation and the curvature of the sphere constrain the azimuthal flux.

## Quantitative stability

Let $u^- = \max(-u,0)$, $u^+=\max(u,0)$, and put

$$\eta=\int(a^-+b_+^-+b_-^-)\,dA,\qquad R=|E-J|+2\eta.$$

Replacing the three entries in (2) by their absolute values gives a weighted sum at most $R$. Consequently

$$\int c^2|a|\,dA\le4R,\quad \|p\|_1\le4R,\quad \|b_+\|_1\le4R.$$

Since $e=a-p$, $q=e-p$, $m=e-p/2-b_+$, it follows that

$$\|e-a^+\|_1\le 5R,\qquad \|q-e\|_1\le4R,\qquad \|m-e\|_1\le6R.\tag{4}$$

In particular a measurement of absolute excess energy at $|c|\ge u>0$ gives $\int_{|c|\ge u}|e|\,dA\le 4R/u^2+4R$. A broad component of fixed weight at fixed distance from the equator costs a finite violation when the excess twist vanishes.

The positive mass $\int a^+dA$ differs from $E$ by at most $5R$. Its integrated distance to the equator obeys

$$\int |\theta-\pi/2|a^+\,dA\le\pi\sqrt{R(|E|+5R)},\tag{5}$$

by $|\theta-\pi/2|\le\pi|c|/2$ and Cauchy-Schwarz. Transport it along meridians. Axial symmetry gives the uniform equatorial measure. The orthonormal azimuthal vector is parallel along a meridian, so the same estimate works against bounded Lipschitz tensor probes using parallel transport. Equations (4) and (5) bound the error from (1) with weight $E$ by a universal constant times $R+\sqrt{R(|E|+5R)}$ for probes of norm and Lipschitz constant at most one. This controls all components, including the chirality sign.

## A criterion insensitive to finite-rank short distance oscillations

Let $S_\epsilon$ average the tensor by spatial rotations with a smooth nonnegative conjugation-invariant probability kernel on $SO(3)$ supported on angles at most $\epsilon$ and approaching the identity. The tensor indices are rotated too. This preserves the Ward identities and axial symmetry. Energy is unchanged. The angular momentum vector is multiplied by $\kappa_\epsilon$, the averaged trace of the rotation divided by three, so $1-\kappa_\epsilon=O(\epsilon^2)$. Indeed the mean rotation commutes with every rotation and has trace equal to the averaged trace. Write $\eta_{N,\epsilon}$ for the preceding integrated negative parts of $S_\epsilon T_N$.

For a sequence uniformly bounded in tensor total variation, convergence to (1) is equivalent to

$$\lim_{\epsilon\downarrow0}\limsup_{N\to\infty}\eta_{N,\epsilon}=0.\tag{6}$$

For sufficiency, the smoothed twist tends to $(1-\kappa_\epsilon)D$, so (4) and (5) give the result after the indicated limits. Undoing the average costs $O(\epsilon)$ against each fixed smooth probe by the uniform variation bound. For necessity, weak convergence gives uniform convergence after any fixed smooth rotation average. This follows from smoothness of its kernel on the compact sphere and the variation bound. The average of (1) is a positive mixture of null streams and all its null contractions are nonnegative. Therefore the negative parts vanish for every fixed $\epsilon$. The coordinate frames at the poles are immaterial to the integral. If the unsmoothed smooth stresses already have $\eta_N\to0$, (4) and (5) prove the result directly and imply the variation bound.

This also gives a way to distinguish changes in the critical curve from loss of localization. One must subtract the continued core at the same twist before using (6). Applying the test to the full state with extensive twist would leave a nonvanishing error even in the Einstein example.

## The power of the bound and a failure without the sign test

The square-root dependence in (5) cannot be improved for general Ward tensors with nonnegative null contractions. Take unit energy in stationary null streams following unit-speed great circles with uniformly distributed phases. Choose their oriented unit normals with uniform azimuth and a smooth probability density supported on inclinations between $\alpha$ and $2\alpha$ to the positive axis. This defines a smooth stationary tensor by integrating a smooth function of the conserved normal $\mathbf x\times\mathbf v$ over the unit tangent circle at each point. Geodesic transport gives conservation, and each stream has zero trace and nonnegative null contractions. A stream of inclination $i$ contributes $J/E=\cos i$ and has $c=\sin i\sin u$ for uniform phase $u$ after shifting the phase origin. Thus $E-J$ is of order $\alpha^2$, while the expectation of the Lipschitz probe $|c|$ is the average of $2\sin i/\pi$, of order $\alpha$.

Finally smooth tensors satisfying the equality of charges alone need not localize. Take $e=e_0>0$, $p=q=e_0/2$, $m=3e_0 s/2$. The covariant mixed component is smooth at the poles and the Ward equations hold. The sphere average of $s^2$ is $2/3$, giving $J=E$, yet $b_+$ is negative near the equator. This is a signed Ward-tensor example, with no claim of realization as an ABJM state. Obtaining (6) dynamically for a specified ABJM core, or finding its violation in equilibrium, and deciding which phase maximizes entropy remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/)

- [PC-6467](https://openrsi.foundation/openrsi-physics/commons/p/PC-006467/) for charges and limits.
- [Grey Galaxies as an endpoint of the Kerr-AdS superradiant instability](https://arxiv.org/abs/2305.08922) for the Einstein gas calculation and competing revolving states.
- [Anand et al., Semi-universality of CFT entropy at large spin](https://arxiv.org/abs/2512.00158) for the near-light-speed canonical scaling and its microcanonical counterpart. In the one-spin scaling there the twist grows on the square-root spin scale. The argument here treats fixed nonzero total twist divided by $N^2$, subtracting a proposed core.
