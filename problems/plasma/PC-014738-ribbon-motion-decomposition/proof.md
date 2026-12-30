# PC-14738 · Kinematics and background ambiguity of flare ribbon slip

**Partial result.** A kinematic diagnostic with constructed fields. There is no data-derived background or application to a tearing simulation.

Previous work tracked spiral footprints and reported UV speeds and intervals. This gives a label-resolved velocity and voltage decomposition, a flux-weighted compensation test and explicit examples where center drift misrepresents the sign or size of slip. A compactly supported area-preserving variation now demonstrates nonuniqueness even with exterior agreement.

## What to compare

Use coordinates comoving with the ideal lower boundaries, removing measured boundary advection. Let $F_t$ map a conjugate label $a$ to the observed ribbon, $\hat s$ be a unit tangent there and $\hat n$ a perpendicular direction in the boundary, oriented so $\hat s\times\hat n$ is the chosen surface normal. Use a smooth patch of nonzero normal field away from mapping singularities. The instantaneous fixed-label velocity at $x$ is
$$
 W(x,t)=(\partial_t F_t)(F_t^{-1}x).
$$
At a fixed source label this is already the **entire** connection change, including local tearing. Adding the speed of an observed spiral on top of it double counts some motions and mixes different observables.

Fix the definition of the large-scale background independently of the kernel tracks, for example by masking identified coronal ropes and fitting a smooth flux-preserving map to adjacent lines, with a family of masks for sensitivity. Write $F_t=G_t\circ P_t$, where $G_t$ is this reference and $P_t=G_t^{-1}\circ F_t$. Then for a sequence of illuminated labels $a(t)$,
$$
 \frac{dx}{dt} =
 W_G(x,t) + DG_t(P_t a)\,\partial_t P_t(a)
 + DF_t(a)\,\dot a,\qquad x=F_t(a).
 \tag{1}
$$
Project each term on $\hat s$. The first is the background evaluated at the **same observed point**. The second is the local change of connection relative to that background. The third is illumination or feature selection. An imprint that is fixed in label space can still magnify the third term by its large mapping derivative. This differs from dynamic local slippage. A changing imprint contributes to fixed-label along-ribbon motion precisely when the tangential projection of the second term is nonzero. Its sign need not agree with the first. For the displacement of one moving label relative to a control with the same $a(t)$, the exact difference in velocities also includes $W_G(x)-W_G(G_ta)$ and $(DF_t-DG_t)\dot a$. This specifies which counterfactual is being measured.

There is no decomposition intrinsic to a photograph. For any smooth flux-preserving $H_t$ on the intermediate section, replacing $(G,P)$ by $(G H_t^{-1},H_t P)$ keeps $F$ but generally changes the two contributions. Even at fixed $F$, any measured track can be realized kinematically by $a(t)=F_t^{-1}(x(t))$. A common background rule and an independent label or energy-deposition constraint are essential. If the tangent frame itself moves, compare physical velocity projections or include the known coordinate velocity on both sides.

## A magnetic test independent of tracking spiral centers

Let $\Xi(x)$ be the signed field-line voltage $\int \mathbf E\cdot d\mathbf l$ from the fixed-label boundary to the endpoint $x$. On a regular tube define $\Phi$ by integration from zero on the starting boundary, so that $\mathbf B\cdot\nabla\Phi=\mathbf E\cdot\mathbf B$. Solve $\mathbf E+\mathbf w\times\mathbf B=\nabla\Phi$. This is possible by the parallel relation. Faraday's law gives $\partial_t\mathbf B=\nabla\times(\mathbf w\times\mathbf B)$. Choose the parallel freedom to keep the velocity tangent at the endpoints. At the starting boundary it vanishes. At the receiving ideal boundary the tangential electric field vanishes in the comoving frame. Thus
$$
 W=\frac{\hat z\times\nabla_{\!t}\Xi}{B_n},\qquad
 W_s=-\frac{\partial_n\Xi}{B_n},
 \tag{2}
$$
where $\hat z=\hat s\times\hat n$, $B_n=\mathbf B\cdot\hat z$ is signed and $\partial_n$ differentiates along the in-surface cross-ribbon direction. In particular a large but spatially uniform voltage has no local slip. When the coronal nonideal region is partitioned by a rope mask, the integrals over the masked and remaining **actual field line** add. Their gradients give a second, operational decomposition of $W$. Differentiate the whole masked integral, including any motion of its intersection with the line as the endpoint changes. This agrees with (1) for successive, separated generating layers in the example below. For overlapping structures a masked voltage contribution need not equal the effect of deleting the rope and recomputing the field.

Integrating $-B_n W_s$ along a cross-cut recovers the voltage difference. Thus a localized contribution with equal exterior voltages on both sides must have zero signed flux-weighted integral across its full width. If $B_n$ has fixed sign, uncompensated unidirectional slip across that entire cut cannot come from that isolated voltage perturbation alone. A symmetric voltage peak has opposite contributions on its two flanks even while its center moves coherently. This test uses connections, not brightness. At a true discontinuity in the map use finite flux changes instead of an infinite apparent velocity.

## Explicit field and speed separation

Use transverse coordinates $(s,n)$ in km, time in s, $J(s,n)=(-n,s)$ and two consecutive slabs along $z$. In each choose a smooth weight $g(z)$ vanishing at the faces, of integral one. Use
$$
 \mathbf B=B_0(\hat z+gJ\nabla H),\qquad
 \mathbf E=B_0 g\,\partial_t H\,\hat z
$$
in consistent length and time units. This divergence-free field satisfies Faraday's law and line tying at the faces. It gives an exact magnetic example of the mapping kinematics, with localized twist representing the imprint of a rope. No dynamical claim about how the tearing grows is required.

In the first slab take $H=-w^2 A(t)\exp[-|x-c(t)|^2/(2w^2)]$. Integrating the field-line equation produces
$$
 P(a)=c+\mathcal R_\theta(a-c),\qquad
 \theta=A e^{-|a-c|^2/(2w^2)}
$$
with $\mathcal R$ planar rotation. A straight front through $c$ acquires radius-dependent twist. In the second slab take $H=-Utn-Kn^2/2$. Then $G(x)=Sx+(Ut,0)$ with $S(s,n)=(s+Kn,n)$. Both maps preserve normal flux. Differentiating gives
$$
 \partial_tP=(I-DP)\dot c+
 \dot A\,e^{-|a-c|^2/(2w^2)}J(P-c).
$$
The first term can be large for a moving localized distortion and the second gives slip even at a stationary center.

Take $w=600$, $U=70$, $K=1.5$, $c=(100t,0)$ at $t=0$.

* At $A=\pi/2$, $\dot A=0$, the geometric center $G(c)$ moves along the ribbon at 170 km/s. A fixed label at the center has local contribution $-50$ km/s and total along-ribbon velocity 20 km/s. The missing 150 km/s is the label-selection term for following the center.
* At $A=0$, $\dot A=.3$ radians/s, a fixed label $(0,600)$ has a contribution $-109.18$ km/s. The total is **reversed** at $-39.18$ km/s. Here the instantaneous map has no twist but its derivative is nonzero.

The verifier integrates the magnetic field and voltage separately through both slabs, transforms the voltage to final coordinates, and compares its gradient with the analytic map derivative and finite-time displacements. Four cases agree to better than $2\times10^{-4}$ km/s. This includes strongly wound examples.

## Observations and a way to reject the interpretation

If deposition time $t$ maps to arrival time $t+\Delta(a(t),t)$, divide (1) by $1+d\Delta/dt$ on a locally monotone branch. An extended heating or cooling response requires forward convolution with the point spread function and temporal response. For a smooth isolated intensity maximum the actual track obeys $\dot s=-I_{st}/I_{ss}$, by differentiating $I_s=0$. At split or merging maxima and when the curvature is unresolved this estimator is unstable. A propagating ripple $n=f(s-vt)$ crossing a fixed slit can give speed $v$ without any particular field label following the slit intersection.

Chouliaras et al. found magnetic spiral drift of 10–800 km/s in field-line-length maps. Li et al. measured 20–1800 km/s kernel motions in a 31-flare IRIS survey, with widths 480–1200 km and short flashes. These are different observables and different samples. At 1800 km/s, requiring displacement below half a kernel width needs a frame interval below 0.13–0.33 s. A 2.5 s interval alone permits travel over 4500 km and hence serious correspondence ambiguity. In the no-shear, stationary-center version of the example the maximum twist-only speed is $w|\dot A|/\sqrt e$. For $w=600$ km an attribution of 1800 km/s solely to changing twist requires at least 4.95 rad/s. A measured smaller twist rate excludes that particular attribution unless mapping amplification or additional motions enter. The 21–40 km/s features reported by Chen et al. also lie within the speed overlap. Speed alone cannot identify their cause.

A discriminating analysis follows the *same* labelled lines through the coronal rope and both endpoints before, during and after the feature. Compare (1) and (2) with their smooth controls at fixed labels. Then predict conjugate tracks with the measured deposition delays and instrumental response. A coherent excess with the correct sign, cross-cut compensation when applicable, conjugate mapping and lifetime that survives the background uncertainty identifies a local contribution. If only the moving center is detected or the same motion is possible with the measured large-scale map and admissible illumination changes, attribution is undetermined. This explains how plasmoid distortion and large-scale slippage can cooperate or oppose one another without assigning an unsupported fraction to a particular observed flare.

## Sensitivity to an equally flux-preserving reference

For a constant-normal-field patch use local tangent coordinates and replace $G_t$ by $T_{\eta(t)}G_t$ for a translation in the tangent direction. Set $\eta(t_0)=0$. At that instant every reference line has the same endpoint as before, but its velocity acquires $\dot\eta\,\hat s$. The second term of (1) loses exactly the same vector, with no change in the total or label selection. This ambiguity can be localized by the divergence-free vector field generated by a Hamiltonian equal to the required linear function near the observed point and smoothly cut off inside the masked patch. Its flow preserves area, agrees outside the mask and gives the same first-order shift. Matching exterior lines alone therefore need not identify the interior split.

More generally if allowed backgrounds have tangential velocity within $\epsilon$ of a reference at the observed point, the local contribution belongs to the reference residual plus $[-\epsilon,\epsilon]$. With translations allowed both endpoints occur. Only a residual of magnitude greater than this uncertainty has a robust strict sign. No such uncertainty has been measured for a flare here.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014738/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14145#issuecomment-8209743616) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6cbf68a416c9c9983575ee6265e7c8985c411797/problems/plasma/PC-014738-ribbon-motion-decomposition) · [Sources and checks](README.md)
