# PC-2451 | A residual end frame precludes the proposed fold

**Answer for the specified quotient: no, even for a single path.** There is a distinction between fixing the frame at infinity and dividing out changes of that frame. I use the boundary-fixing, asymptotic-to-identity condition in the question, explicitly (2.4) of [Anderson, arXiv:2308.01202v1](https://arxiv.org/pdf/2308.01202). In particular a map with a nonidentity limiting rotation is excluded. The distinction affects the hypothesis about the starting solution as well as the proposed endpoint of the lift.

## Residual paths in every fiber

Let $`(g,u)`$ be any of the exteriors in the question. Work in an asymptotically Cartesian chart $y$ on the end. For $`B\in\mathfrak{so}(3)`$ and $a\in\mathbb R^3$, use the vector field

$$
 X_{B,a}=\chi(|y|)(By+a)
$$

with $\chi$ zero on an inner collar of the chart and one sufficiently far out. Extend it by zero to the rest of the exterior. Its flow $`F_\tau`$ is complete, fixes a neighborhood of the boundary and for bounded times sufficiently far out coincides with a Euclidean rigid motion. In particular

$$
 (g_\tau,u_\tau)=(F_\tau^*g,F_\tau^*u)
$$

is static vacuum with the same normalization, decay rate, induced metric and oriented mean curvature. It stays in the same component. The metric decay is preserved since the rigid motion preserves the Euclidean leading term. There is no need for a global isometry of the solution.

These solutions really are distinct modulo the group in the question. If an allowed $\psi$ identifies two pullbacks, composing with the two flows gives an isometry of $g$ fixing the boundary pointwise. Such an isometry fixes all tangential vectors at a boundary point and also the inward unit normal, since it preserves the interior. It is the identity by the normal exponential map and connectedness. Thus the rigid motions must agree at infinity. In particular a small open ball of rotations embeds set-theoretically in the fiber. This works even for an exactly spherical solution; a global rotation of a Schwarzschild metric does **not** fix its boundary pointwise.

## Tangent calculation in the weighted topology

For clarity one can perform the construction in an end chart with two spare derivatives, avoiding any differentiation of translations acting on rough top-order Hölder data. Here are details of why this is harmless.

Let $x$ be the initial AF chart of weight $`\delta\in(1/2,1)`$. One can take $`y=x+O_{m+1,\alpha}(r^{1-\delta})`$ harmonic for $\bar g=u^2g$ on a smaller end. Indeed $`\Delta_{\bar g}x=O_{m-1,\alpha}(r^{-1-\delta})`$. For the flat inverse on this weight, extend the source across the inner ball with a cutoff and convolve with the Newton kernel with its value at $x=0$ subtracted. Splitting the integral at $`2|x|`$ gives growth $`O(r^{1-\delta})`$ because the far difference is $`O(r/|z|^2)`$ and $`0<\delta<1`$. Rescaled annular Schauder estimates give the derivative bounds. Extending the coefficient perturbation by cutoff at sufficiently large radius gives a small operator from weight $1-\delta$ to $-1-\delta$ relative to this bounded right inverse (use the corresponding inner radius as unit). The Neumann series solves the harmonic correction. Its derivative tends to zero so these are coordinates sufficiently far out.

The static equations in three dimensions give
$`\operatorname{Ric}_{\bar g}=2\,d\log u\otimes d\log u`$ and $`\Delta_{\bar g}\log u=0`$. In the harmonic chart this is an elliptic system with principal part the scalar metric Laplacian on the components and lower terms quadratic in first derivatives. Interior Schauder estimates on nested rescaled annuli bootstrap $\bar g-I,\log u$ to $`O_{m+2,\alpha}(r^{-\delta})`$ on the smaller end. Construct the flow there. Parameter differentiation up to twice preserves the required weight since each factor of $y$ from a rotation is paired with a derivative, and the flat part is invariant outside the transition annulus. Pullback by the fixed chart change is bounded at the original metric regularity. Thus the curves have the asserted first derivatives even when the input chart itself is rough. The end chart is used to construct tensor variations, with no assumption that the chart change is an allowed gauge transformation.

The variations

$$
 (h,v)=(\mathcal L_{X_{B,a}}g,X_{B,a}u)
$$

are in the kernel of the boundary derivative. If a linear combination is zero modulo infinitesimal allowed gauge, $`X_{B,a}-Y`$ is Killing for some $Y$ vanishing at the boundary and decaying at infinity. A Killing field zero on the boundary has zero tangential derivatives there, and skew symmetry then forces all its derivatives there to vanish. Killing transport gives $`X_{B,a}=Y`$ throughout. But in $x$ coordinates the rotation has leading term $`Bx+O(r^{1-\delta})`$ and for $B=0$ the translation tends to $a$. Thus $B=a=0$. The kernel has dimension at least six with (2.4), and rotations alone give at least three even if bounded translations were allowed.

## Consequence and scope

The one-dimensional kernel requirement fails everywhere. Moreover every nonzero frame direction integrates to a boundary-data-constant curve, so its second derivative contribution projects to zero in any cokernel by twice differentiating that curve. Precompactness up to the first turning time cannot repair either issue. If regularity at the Schwarzschild end means local invertibility on this quotient it is itself impossible. If it means surjectivity only, the kernel argument still rules out the proposed fold. The set of paths in the question is empty.

There is an important caveat when using this observation. [An and Huang, Definition 2.1](https://arxiv.org/pdf/2206.00079) explicitly allow an asymptotic rigid motion with a sublinear remainder. A gauge-fixed extension problem can likewise remove the residual freedom, as illustrated by the gauge discussion in [local theory near Schwarzschild spheres](https://arxiv.org/pdf/2509.03478). One cannot transfer local uniqueness for that convention to the literal decay condition above. This result resolves the framed formulation and leaves the geometric continuation and compactness problem on the larger quotient open.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
