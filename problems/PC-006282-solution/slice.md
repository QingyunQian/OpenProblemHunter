# PC-6282 · Restricting the surgery to a slice knot

The level-three reduction in [the main proof](proof.md) can have either of the following additional promises. The framing is fixed before the reduction and does not depend on the decision bit.

* For either prescribed sign of unit surgery, there is one smoothly slice knot. The manifold is an **integral homology sphere bounding a smooth contractible four-manifold**. It is BQP-hard to distinguish $`|Z|>0.65`$ from $`|Z|<0.002`$.
* For zero surgery, again on a single smoothly slice knot, $`Z`$ itself is real and nonnegative. It is BQP-hard to distinguish $`Z>0.9`$ from $`Z<0.002`$.

In both cases the promise uses the exact cap-dependent normalization of the question. The construction doubles the computation and shares a single pair. It never asks for an exponentially precise estimate.

## 1. A plat with specified framing

Use the knot braid $`\beta`$ of the main proof, on $`h=2n`$ strands, $`n\ge11`$. Denote its knot by $`K`$ and the spin-one vacuum cap matrix element by $`z`$. That proof gives $`\big||z|-p\big|\le 0.02`$ where $`p`$ is the amplified acceptance probability. Use top-to-bottom words. Form $`\gamma`$ from $`\beta^{-1}`$ by replacing every generator index $`i`$ by $`h-i`$, retaining the exponent in the inverse word.

On $`2h-2`$ strands perform, in order,

1. $`\beta`$ on strands $`1,\ldots,h`$,
2. $`\sigma_{h-1}^e`$ on the last pair of that block, $`e=1`$ or $`-1`$,
3. $`\gamma`$ on strands $`h-1,\ldots,2h-2`$.

There are $`m=2n-1`$ pairs at each end. The same construction works without making any assumptions on the braid sign convention beyond using the same convention for both blocks.

To see the knot type, reflect the first block by interchanging top and bottom, then rotate by a half-turn about the vertical braid axis. Reflection produces the inverse braid, and rotation reverses the strand indices and preserves crossing signs. The bottom right pair of the original becomes the top left pair of the image with reversed order. Close all pairs except this pair in each block. The idle strands merely lengthen the other closing arcs, which can be slid up or down outside the active block on their side. Each block with the indicated closing arc missing is a knotted arc in a ball. The middle crossing matches each endpoint to its own reflected image. The two choices of crossing differ by a full twist of the joining pair, removable as an unframed knot by rotating one ball. Equivalently, a half rotation of a ball absorbs the joining crossing and puts the endpoints in corresponding positions.

Thus the knot is the connected sum of $`K`$ with its orientation-reversed mirror. With the first arc oriented, the second is traversed oppositely to its transported orientation. In particular the sum is smoothly slice. If $`\alpha`$ is the arc obtained by deleting the closing arc from $`K`$, take $`\alpha\times[-1,1]`$ in $`B^3\times[-1,1]`$ and round corners. The two end balls of the boundary have opposite orientations and the two straight joins match corresponding endpoints, exactly the described sum.

The two block writhes cancel since the second block is a mirror and reversing all its orientations does not alter crossing signs. The pair at the join is oppositely oriented, giving writhe $`-e`$. The Artin exponent sums of the two blocks also cancel, leaving total $`E=e`$. We thus realize either unit framing. For zero framing prepend $`\sigma_1^{-e}`$ immediately at the input cap. This curl leaves the underlying knot unchanged and gives $`w=E=0`$.

## 2. Computing the normalized matrix element

Let $`r=R^{XX}_1`$ be the scalar on the spin-one vacuum pair. First $`a_X(\gamma)=\bar z`$. Indeed the positive half twist on $`h`$ strands conjugates every generator to the one of reversed index. It preserves the cap line. One way to verify the latter assertion is that the odd-index generators each have two distinct channel eigenvalues (the squares differ by $`\theta_X`$ by balancing). Their simultaneous eigenspace with eigenvalue $`r`$ for every one is exactly the cap line, since every adjacent designated pair then has to fuse to the vacuum. The half twist permutes these odd generators. Conjugation cancels the cap-line phases, and inversion conjugates the matrix element.

In the full amplitude one may project the first $`n-1`$ pairs to vacuum just after the first block. Indeed those outputs are never used again before closure. The total charge of the first block is vacuum, so these projections force the remaining shared pair into its unique vacuum state as well. The projected vector is precisely $`z`$ times the cap vector on that block. The middle crossing contributes $`r^e`$. The second block now also sees its cap vector, so the matrix element is exactly $`r^e|z|^2`$. This is a contraction of normalized unit vectors, introducing no dimension factor. The optional initial curl cancels $`r^e`$.

Write $`R=R^{gg}_1`$ for the invertible-color scalar, so $`R^2=-1`$. Put $`Q=\varphi^{m+1}=\varphi^{2n}`$. By equation (1) of the main proof the unit-framed and zero-framed answers respectively are

```math
Z_{-e}=\frac{1+R^e}{2}\frac{1+Q r^e |z|^2}{1+Q},
 \qquad Z_0=\frac{1+Q|z|^2}{1+Q}.
```

In particular the absolute value of the first prefactor is $`1/\sqrt2`$ for either choice of braiding convention. The absolute value of the second fraction differs from $`|z|^2`$ by at most $`2/(1+Q)<10^{-4}`$. The same bound works for $`Z_0`$. In YES instances $`|z|\ge0.97`$, and in NO instances $`|z|\le0.03`$. This proves the two advertised gaps. All operations beyond the original reduction take linear time in its braid representation.

## 3. The unit-framed filling

The integral surgery matrix is $`[1]`$ or $`[-1]`$, so the oriented boundary has the integral homology of the three-sphere. Here are details of the classical slice-disk construction, also described by [Etnyre and Tosun, p. 3](https://etnyre.math.gatech.edu/preprints/papers/SmoothSymplecticEmbeddings.pdf).

Remove an open normal neighborhood of the slice disk from the four-ball, with corners smoothed. The boundary of the exterior is zero surgery, since the disk pushoff has linking number zero. The exterior has the homology of a circle generated by a meridian. Indeed gluing back the disk neighborhood, which is contractible, uses an overlap of the homotopy type of this meridian circle. Mayer–Vietoris proves the homology assertion and van Kampen shows that the meridian normally generates the fundamental group. For target surgery sign $`f=\pm1`$, attach a two-handle to that meridian with coefficient $`-f`$ in the original zero-surgery diagram. Blowing down the meridian changes the main coefficient from zero to $`0-1/(-f)=f`$. The attaching loop kills the fundamental group and the relative degree-two generator maps isomorphically to the prior first homology. The resulting simply connected acyclic smooth four-manifold is contractible by Hurewicz and Whitehead. This establishes the claimed topological restriction.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
