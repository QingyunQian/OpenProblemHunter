# Sufficient transmission conditions for null gluings with a common smooth background

The background Weyl scalar has a common smooth limit. Pullback preserves its scalar values, and the conformal rescaling of the squared Weyl tensor multiplies by the common continuous inverse fourth power. On a Schwarzschild side the invariant is 48M²/r⁶, whereas on the flat side it is zero. Thus that example fails the hypotheses on the open radial interval.

Here are sufficient conditions. The conclusion is existence of a local distribution extending the separately renormalized stress. There is no unique prescription for a surface stress in this argument.

## Geometry and matching

Use signature $(-+++)$ and $P_g=\Box_g-m^2$, $m\ge0$. Suppose there is a smooth globally hyperbolic four-manifold $(M_0,g_0)$ with a future null cone $N$ and a time-orientation-preserving identification $F$ of the glued manifold with $M_0$, locally bi-Lipschitz, a smooth diffeomorphism on each side. Require smooth one-sided extensions with nonsingular differential, also near any included tip, agreeing pointwise on the cone. In the resulting continuous coordinates require
$$
 g=F^*(\Omega^2 g_0),\qquad
 V=\Omega^{-1}\Box_0\Omega + m^2\Omega^2\quad\text{smooth on }M_0 .
$$
Here $\Omega>0$ is continuous, locally Lipschitz and smooth up to each side with local smooth extensions. The condition on $V$ uses the distributional wave operator. It can be tested by equality of all jets of the indicated side potentials. Away from the vertex the gradient jump of a continuous such factor is conormal, so the singular divergence coefficient vanishes by nullity. A bounded flux through a small coordinate sphere about a tip gives a vanishing boundary integral. The two tangential pullbacks agree even when the transverse derivatives of $F$ jump.

Use finite-energy weak transmission without an independent field on the surface. More explicitly put $u=\phi\circ F^{-1}$ and require $\psi=\Omega u$ to be in the usual local energy class with continuous Cauchy evolution in $H^1\oplus L^2$ locally in smooth auxiliary coordinates. Impose the divergence-form weak equation on the whole gluing. For piecewise smooth data this requires continuity of $u$ and continuity of the densitized conormal flux $\sqrt{|g_0|}\,\Omega^2 n_\mu g_0^{\mu\nu}\partial_\nu u$ across a defining surface with conormal $n$. This is not a prescription of two independent Cauchy data on a characteristic surface. Initial data are given on spacelike Cauchy surfaces. No point source at the tip is allowed.

In the continuous coordinates the exact identity is
$$
 \partial_\mu(\sqrt{|g_0|}\Omega^2 g_0^{\mu\nu}\partial_\nu u)
 -\sqrt{|g_0|}m^2\Omega^4u
 =\sqrt{|g_0|}\Omega(\Box_0-V)\psi .
$$
Indeed the differentiated flux is the divergence of $\Omega\nabla\psi-\psi\nabla\Omega$. The mixed terms cancel. The weak identity follows first on smooth $\psi$ and then by local energy approximation, since the prescribed $\Box_0\Omega$ is locally bounded and multiplication by a Lipschitz function preserves local $H^1$. The bi-Lipschitz change of variables in the weak form uses first derivatives only. This uses minimal coupling and does not add a curvature delta potential.

## Dynamics, algebra and states

The smooth operator $P_0=\Box_0-V$ is normally hyperbolic. Its smooth-background Cauchy and advanced/retarded theorems give uniqueness, existence and causal support after the transformation. For $P_g\phi=f$, solve $P_0\psi=\Omega^3(f\circ F^{-1})$ and pull back $\Omega^{-1}\psi$. Conformality preserves cones and the piecewise identification transports the causal relation. Equivalently define causality in the glued chart by these transported curves. Bounded one-sided derivatives and inverse derivatives preserve local finite energy on the transported surfaces.

For spatially compact solutions take the real symplectic space of smooth auxiliary solutions transported by this rule. The current density is preserved because
$\Omega^2(u_1\nabla u_2-u_2\nabla u_1)=\psi_1\nabla\psi_2-\psi_2\nabla\psi_1$.
Use the Weyl CCR algebra of this space. A convenient local source space consists of $f$ for which $\Omega^3(f\circ F^{-1})$ is smooth compactly supported. Quotient by the kernel of the transported causal propagator. This realizes the same space and includes all compactly supported smooth tests strictly on either side. One may also smear with arbitrary smooth compactly supported chart sources in the energy completion where their transformed sources are compact $L^2$. For example on a compact time slab these are integrable in time with values in spatial $L^2$, and the inhomogeneous energy estimate applies. The basic algebra construction does not require pairing an arbitrary distribution with a discontinuous test.

Transport smooth-background quasifree Hadamard states of $P_0$ on the specified source space. Positivity, CCR and causality follow by transport. For tests strictly on smooth patches the two-point kernel relative to physical volume is
$$
 W_g(X,Y)={W_0(FX,FY)\over\Omega(FX)\Omega(FY)}.
$$
Use causally convex smooth neighbourhoods for the local Hadamard condition. The wavefront set is the Hadamard one since smooth diffeomorphisms transport it, multiplication by smooth nonzero factors preserves it, and null bicharacteristics on the characteristic set are unchanged up to reparametrization under a smooth conformal change. This makes no global wavefront claim in a discontinuous atlas.

## The extension of the stress

An interior Hadamard property alone would not control approach to the surface. Here the following local argument gives that extra control. Smoothly extend the positive factor from one side across the point, calling it $\omega$, and likewise extend the corresponding chart map. Use the **same** smooth $P_0$ and its state in a small causally convex neighbourhood. The transformed two-point function is locally Hadamard for the smooth metric $\omega^2g_0$ with smooth potential
$$
 m_{\rm ext}^2=\omega^{-2}(V-\omega^{-1}\Box_0\omega).
$$
On the physical side this is precisely the constant $m^2$. Thus the local point-splitting subtraction for a smooth normally hyperbolic operator, including the finite local terms in a fixed prescription, has smooth diagonal derivatives up to the cone from that side. Indeed one uses the Hadamard coefficients for this extended potential and the minimal stress bidifferential operator with the corresponding local coefficients. Their restrictions to the open physical side are the required ones. This proves one-sided local boundedness without taking a pullback of a singular two-point distribution by a nonsmooth map on the front. The argument also works at a tip with the stated one-sided extension hypotheses.

In the original smooth gluing chart, pair the two smooth-side tensors with a compactly supported test tensor density by integrating separately over the two open sides and adding. The bounds prove continuity of order zero locally. Values on the cone are immaterial. This regular distribution is local and independent of the auxiliary extensions by almost-everywhere equality. Terms supported on the cone are not fixed by matching away from it. I do not assert a canonical distributional covariant conservation law involving products with a discontinuous connection.

## Examples and limits

On Minkowski space change the time coordinate inside the future cone by adding $\delta(t^2-r^2)$ times a smooth compactly supported cutoff, using identity outside. For small $\delta$ the map is globally bi-Lipschitz (a Lipschitz perturbation of identity of constant below one), with a jump of its derivative on the cone where the cutoff is nonzero away from the tip. With $\Omega=1$ this gives actual jumps of chart coefficients including at nonzero mass. This example is geometrically removable by the prescribed change of regularity.

There is also a physical conformal kink. On a globally hyperbolic diamond of Minkowski space crossing a regular piece of the cone, bounded away from $r=0$, put $m=0$ and $\Omega=1+\epsilon(t-r)_+/r$ with $\epsilon>0$. The radial wave identity reduces the wave equation for $\Omega-1$ to the one-dimensional wave equation for $\epsilon(t-r)_+$, so $V=0$ even weakly. The two sides have different normal derivatives. The singular Ricci term contains $-2\epsilon\,d(t-r)\otimes d(t-r)\,\delta(t-r)/r$ since the singular trace vanishes. The chart jump of the first example can be superimposed locally with compact support in the diamond. This second example concerns a cone patch, without a claim of regular extension of that particular kink through its vertex.

These hypotheses leave out general null shells with no smooth auxiliary potential. The smooth analytic inputs are the standard normally hyperbolic Cauchy theorem, existence of Hadamard states on smooth globally hyperbolic spacetimes, and the local equivalence of the Hadamard microlocal condition and point-splitting form.
