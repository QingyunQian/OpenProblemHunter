# Relativistic order and the diffeomorphism proposal

I obtain an obstruction for local spacetime actions and for the standard class of fluid label actions. It matters whether the proposed group is the full group of spacetime diffeomorphisms, a group of relabelings, or only an isometry group. To show what the obstruction excludes I also give a two-vacuum nonlinear comparison theory with a target metric. The obstruction answers the alternative in the question.

## Assumptions and obstruction

Consider a classical, local, finite-derivative matter EFT on a four-dimensional globally hyperbolic background. Take compactly supported transformations in the interior, with no boundary charges, and a regular covariant solution space near the vacuum modulo its null directions. A genuine continuous global symmetry must act nontrivially on physical bulk data. Spacetime symmetries of a vacuum may be accompanied by internal compensations. The spacetime isometry group includes full connected Lorentz isotropy at each point, as on de Sitter or Minkowski space.

The following two standard realizations of the proposed matter symmetry fail for distinct reasons.

**1. Spacetime diffeomorphisms.** Suppose at fixed background the decoupled matter action admits infinitesimal transformations $R[\xi]$ linear and differential in an arbitrary compactly supported spacetime vector field $\xi$, without transforming prescribed sources. They are already gauge directions. Indeed, writing $E$ for the Euler expression, invariance gives $R^\dagger E=0$ off shell by integrating against arbitrary $\xi$. More directly, on a solution, $R[\xi]$ is a linearized solution. For any other linearized solution $v$ the conserved presymplectic pairing
$$
 \Omega_\Sigma(v,R[\xi])=\int_\Sigma\omega(v,R[\xi])
$$
vanishes on an earlier Cauchy surface disjoint from the support. Conservation follows by antisymmetrizing two variations of the local Lagrangian, since the two linearized Euler expressions vanish. Compact support removes spatial flux. Thus the pairing vanishes on every slice. Localization in time also tests an arbitrary local generator on a given slice. These directions vanish upon physical reduction and have no bulk order parameter on which to act. If instead the background is pulled along, one has covariance between different sources, with only source-preserving maps acting at a fixed source. Neither interpretation supplies a broken global copy of full spacetime Diff.

**2. Fluid or material labels.** Assume the order is a smooth map $X:M\to N$ into a finite-dimensional label space with the group acting by $X\mapsto F\circ X$. Neutral scalar spectators are constant in the vacuum. Consider either all smooth relabelings, or the usual volume-preserving internal relabelings in the dimension of the label space. In the latter four-label case assume the coupled theory retains the relabeling symmetry, as for ordinary covariant fluid coupling. The usual three-label setting is exemplified by [Ballesteros and Bellazzini](https://arxiv.org/abs/1210.1561). No extra tensor order or independently transforming background is allowed to cancel a broken Lorentz direction.

For every spacetime isometry $h$ of the physical vacuum there must be a relabeling $F_h$ with
$$
 X\circ h=F_h\circ X .
$$
In particular $\ker dX_p$ is invariant under the full proper connected Lorentz isotropy at $p$. Its real vector representation has no nonzero proper invariant subspace. Spatial rotations split it into time and the irreducible spatial three-space, and boosts mix these two. Hence the only possible ranks are **zero and four**. This argument also excludes null or singular intermediate ranks. In particular a nonzero three-label perfect fluid cannot meet the vacuum requirement, even if its stress tensor happens to be proportional to the metric. Its worldline direction would survive as an invariant line.

At rank zero everywhere, homogeneity gives constant labels. Their linearized spacetime gauge variation $\xi^\mu\partial_\mu X$ vanishes. On a stationary background the metric Hessian must still annihilate $\mathcal L_\xi \bar g$ by the linearized diffeomorphism identity, with the matter perturbations fixed. An Einstein kinetic term plus a nonzero Fierz–Pauli mass fails this identity. A cosmological term shifts the background equation and is already included in the gauge-invariant Einstein Hessian about the solution. It supplies no such mass.

At rank four the usual four labels are local coordinates. Suppose first that the decoupled theory has full internal Diff. Work in a sector with invertible labels on the region of interest and no multiple covering of that image by other sheets, for example an invertible clock map. For any compactly supported tuple $\eta^A(x)$ in this region choose the target vector field $\zeta=\eta\circ X^{-1}$ there and extend it by zero. The induced perturbation $\delta X=\zeta(X)$ equals $\eta$. Since it is a symmetry for every such $\zeta$, the off-shell Euler derivative in the labels vanishes identically on the open regular sector. This argument chooses the test generator separately at each configuration and never differentiates a field-dependent parameter. There are no dynamical label Goldstones for a genuine global relabeling group in that sector. The same local argument works for full target Diff on an embedded rank-four image of higher codimension by extending a vector field along the embedded sheet in a tubular neighborhood. For clarity the volume-preserving variant below concerns four labels.

Even restricting to **volume-preserving** four-label maps cannot produce a relativistic spin-two mass by covariant coupling that preserves the internal symmetry. Fix unitary coordinates $X=x$. The residual metric symmetry contains spacetime diffeomorphisms preserving the pulled-back volume, accompanied by the inverse target relabeling. In an isometric vacuum the volume is a constant multiple of the metric volume by transitivity. Thus the metric Hessian must annihilate $\mathcal L_\xi\bar g$ for every divergence-free compactly supported $\xi$. Such vectors have nontrivial shear jets. In local volume coordinates take $\sqrt{|\bar g|}\,\xi^\mu=\partial_\nu B^{\nu\mu}$ with a compactly supported antisymmetric $B$ and a quadratic off-diagonal shear-generating jet at the chosen point, for example $B^{12}=(x^1)^2/2$ times a bump equal to one there. The Fierz–Pauli Hessian acts on this traceless perturbation by a nonzero multiple of the shear. This contradicts the identity for an Einstein kinetic term plus mass. Equivalently, at zero derivative order the four-volume provides only a determinant ratio and no shear modulus. Scalar trace adjustments cannot fix the traceless test.

Together these results exclude both a genuine full spacetime Diff bulk charge and the standard fluid-label route to a relativistic Higgs phase under the stated assumptions. They do not exclude boundary groups, nonlocal representations, independent tensor order or exotic realizations of an abstract group on additional species. The rank argument uses the vacuum itself and is independent of perfect-fluid energy conditions.

## A nonlinear control example and the hypothesis it relaxes

To distinguish the obstruction from the mere coexistence of massive and massless phases, consider a generally covariant mass-varying model with a **fixed target metric** $\gamma$ isometric to de Sitter of radius $H^{-1}$. In the regular sector near an isometry put
$$
 f=X^*\gamma,\quad K=1-\sqrt{g^{-1}f},\qquad
 e_2(K)=\tfrac12[(\operatorname{tr}K)^2-\operatorname{tr}K^2].
$$
Use the branch of the square root near the identity. With signature $(-+++)$ take
$$
 \frac{\mathcal L}{\sqrt{-g}}=
 \frac{M_P^2}2(R-6H^2)
 -\frac12(\partial\rho)^2-\lambda\rho^2(\rho-v)^2
 +M_P^2 m^2\,s(\rho/v)\, e_2(K),
 \qquad \lambda,v>0,\quad m^2>2H^2 .
$$
Here $s(u)=b(u-1/3)/[b(u-1/3)+b(2/3-u)]$ with $b(x)=e^{-1/x}$ at $x>0$ and zero otherwise. This smooth switch has open constant regions. A zero of a mass coefficient at just one point could hide strong coupling of absent quadratic fields, which is why an open massless region is used.

Both $\rho=0$ and $\rho=v$ have zero potential and first derivative. Choose $\bar g$ de Sitter and $X$ an isometry, so $K=0$. Since $e_2$ is at least quadratic there, all background equations hold, including the label equations. The order distinguishing the vacua is the scalar value. In the massive vacuum the locked map preserves the diagonal isometries, with no preferred rest frame. In the massless neighborhood $X$ drops out to all orders. Thus its arbitrary value is redundant, and there are two graviton polarizations plus a canonical scalar of mass squared $2\lambda v^2$.

In the massive neighborhood fix $X$ to its background. For $h=\bar g^{-1}\delta g$, $K=h/2+O(h^2)$, giving
$$
 \delta^{(2)}\mathcal L_{\rm mass}
 =\sqrt{-\bar g}\,\frac{M_P^2m^2}{8}
 [(\operatorname{tr}h)^2-\operatorname{tr}(h^2)].
$$
There is no quadratic scalar mixing. This is Fierz–Pauli with five polarizations above the de Sitter Higuchi threshold, plus the same healthy scalar. The interaction is nonlinear in the metric and uses the dRGT potential. This example is a specialization of [mass-varying massive gravity](https://arxiv.org/pdf/1206.5678). Other phase-transition proposals include [this electroweak construction](https://arxiv.org/pdf/2512.20672). No assertion about evolution through the switching region, quantum protection of the switch, or the strong-coupling scale is needed for the two fluctuation calculations.

The fixed $\gamma$ leaves only target isometries as active internal symmetries in the condensed regime. Coordinate reparametrizations transforming $\gamma$ are passive. This supplies precisely the shear information absent in the fluid argument. Consequently the example illustrates a stable two-phase spectrum, while the literal global-to-gauged Diff proposal in [Hinterbichler and Rosen's outlook](https://arxiv.org/pdf/2507.15932) encounters the stated obstruction.

The [script](verify.py) checks a stronger matrix-span form of the Lorentz irreducibility test, the mass expansion and traceless shear examples. The local symmetry argument above is analytic.
