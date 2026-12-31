# PC-14364 · An explicit lateral-cap identity for a product-wall turnstile

**Partial result.** Conditional geometric identity. The ambient billiard has not been shown to admit the required wall fibration. No transition out of the 22:0:7 layer is attributed to a constructed barrier.

I remove the extra half integral in the earlier check, specify the extra cap hypotheses, and withdraw the cutoff-independent and observed-transport claims. The junction mechanism and former Theorem 2 remain conjectural.

## Assumptions

Let $F=P^n$ be exact symplectic with $F^*\theta-\theta=dL$, $\omega=d\theta$. A signed outgoing lobe has oriented boundary $F(V)-V+C_b-C_a$. On the two backbone cylinders use action A and unit-period angle t with primitive $A\,dt+dg$, and return $t\mapsto t+n\nu(A)$. Orient their contributions as plus minus minus, in the order defining Δ. Use one consistent lift of the phases. On the lateral walls require a canonical product chart with $\theta=A\,dt+\lambda(z)$ in the chosen primitive, where λ is a one-form on a planar domain. Assume the side of V at each endpoint is a full angle times a joining arc. Require there that F preserves the endpoint action, acts on z by a t-independent exact reduced map f with fixed endpoints, and shifts t by a single-valued function ψ(z) whose endpoint values are the chosen lifts $n\nu$. The cap comprises the angle times the reduced signed lobe between the arc and its image. The sign is chosen so the upper cap is positive for positive reduced action difference. These conditions are stronger than having bounding invariant circles alone.

## The missing integral

On the wall, $f^*\lambda-\lambda=d(L-A\psi)$ in the fixed-A slice. Integrating this identity along the joining arc gives the oriented reduced area by planar Stokes. At the endpoints this difference equals $\Delta W$ with $W=\langle L\rangle-nA\nu$. Here the product coordinates eliminate angle-dependent endpoint gauges. In a general cylinder gauge the exact derivative of the periodic function averages out. The side of V has zero pullback of ω since dA vanishes there and z ranges along a curve.

For $\alpha=\theta\wedge\omega/2$ the pullback to the cap is $A\,dt\wedge d\lambda/2$, because $\lambda\wedge d\lambda$ vanishes in two dimensions. Integration over t gives exactly $A\Delta W/2$. On V, $F^*\alpha-\alpha=d(L\omega/2)$. The lateral term on its boundary vanishes by the previous paragraph and the cylinder terms give $\int_a^b\Delta\langle L\rangle\,dA/2$. Averaging the generating identity on either cylinder gives $\langle L\rangle'=nA\nu'$, so $W'=-n\nu$ and $\langle L\rangle=W-AW'$. Therefore
$$
\mathrm{Vol}_{\rm signed}=\tfrac12\int_a^b(\Delta W-A\Delta W')\,dA+
\tfrac12[A\Delta W]_a^b=\int_a^b\Delta W\,dA .
$$
There is no further half integral. This concerns one oriented return lobe. Intersections, sign reversals and converting return volume to a per-iterate transport rate require additional geometry.

## Billiard evidence

In Section 6 of the archived output each branch has 46 tori. The common interval is approximately [−1.69425,0.86787]. The code integrates the absolute difference of local quadratic action interpolants by 1000 midpoint cells. It reports a peak .00032559 near −.24281. The reviewer finds a gap near .000094 at the lower endpoint, so the integral cannot be presented as a completed channel. The hypotheses above are not verified by this numerical continuation. Neither a complete dividing surface nor a flux-controlled escape time follows.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014364/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15349#issuecomment-8230398344) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c14f84c6e9b105b290ca0201930465ae01d543e7/problems/nonlinear-dynamics/PC-014364-paraboloid-billiard-partial-barriers) · [Sources and checks](README.md)
