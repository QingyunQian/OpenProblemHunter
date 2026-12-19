# Two symmetric atoms on a connected frustrated Ising lattice

**Claim.** For the translation-ergodic, finite-range disorder allowed by [PC-3541](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3541), the answer is yes. We construct a zero-field example at inverse temperature one. The metastate has exactly two atoms. Each is the equal mixture of a distinct spin-flip pair. Even the joint law of disorder and a draw is translation ergodic.

The disorder is correlated. The bridge parameters are tuned at this temperature. This leaves the independent-bond Edwards–Anderson question open. We use the covariance definition on the card, without imposing a particular deterministic sequence of box boundary conditions.

## Disorder and cancellation

Take $\mathbb Z^2$. The cell indexed by $u=(i,j)$ contains sites $A,B,C$ at $(3i+h+r,j)$ for $r=0,1,2$, where the common offset $h$ is uniform modulo three. There is an ordinary square grid in the cell indices for A and another for B. These edges have physical lengths one or three. In each cell include all three edges of the triangle ABC. A crossing of drawn edges adds no vertex. Write the Gibbs weight as $\exp(\sum J_{xy}s_xs_y)$.

On each grid independently take iid fair site signs $\xi^D_u$, $D=A,B$, and independent edge strengths $K^D_{uv}$ uniform in $[5,6]$. Set $J_{D_u D_v}=K^D_{uv}\xi^D_u\xi^D_v$. Each cell has two further independent fair signs $p,q$, also independent across cells and of the grids. Set

$$
\tanh J_{AC}=p/2,\qquad \tanh J_{BC}=q/2,\qquad \tanh J_{AB}=-pq/4 .
$$

All other couplings vanish. The graph is connected, the bonds are bounded and centered, and each cell contains a frustrated cycle. For fixed couplings the only sitewise sign symmetries are the two simultaneous signs on the whole lattice. The random continuous grid strengths also preclude a nontrivial geometric symmetry almost surely. Translations by whole cells are ergodic conditional on the offset, by the iid construction. A unit horizontal shift cycles the offsets, proving full translation ergodicity.

For fixed endpoint spins $a,b$, the sum over $c$ of the triangle weight, after dropping the three cosh factors, is

$$
 (1-pqab/4)\sum_{c=\pm1}(1+pac/2)(1+qbc/2)
 =2(1-pqab/4)(1+pqab/4)=15/8.
$$

Thus the two grids decouple in the marginal, including for nonconstant endpoint configurations. Recover the C spins independently given the grids with probabilities proportional to $\exp(c(J_{AC}a+J_{BC}b))$. This gives an affine bijection on Gibbs simplices. Indeed the conditional laws of any finite set of C spins given the rest are precisely these products. Applying the finite Gibbs specification on unions of complete cells and summing their C spins gives the two-grid specification, and inserting the conditional products gives the inverse. Complete cells exhaust the lattice and consistency gives the specifications on arbitrary finite subsets.

## The four extremal phases

In the coordinates $\xi^D_u s_{D_u}$ each grid is ferromagnetic. Its plus and minus limits exist and differ uniformly. Here are details to fix the required input. The conditional probability of plus at one site increases with all neighbors, so a common uniform random number couples the finite single-site heat-bath updates in order. Taking the finite-volume stationary limits gives boundary monotonicity. Enlarging a plus box decreases its marginal in stochastic order. Increasing cylinder events thus have limits and determine the limit law. It satisfies the local Gibbs equations by finite range. Every Gibbs measure is dominated by this plus limit by conditioning outside boxes. The analogous minus limit is minimal.

In plus boxes a minus at a given site has a surrounding dual contour. Use a fixed resolution at fourfold vertices and take an outer contour. Flipping the inside is injective for a specified contour and improves the log weight by at least $10\ell$ at length $\ell$. For clarity, one may take the external edge boundary of the connected minus cluster with holes filled, tracing its closed dual edge trail with the inside kept on the same side. All crossed primal edges disagree. Such a trail hits a fixed ray within $\ell$ steps, has at most two traversal orientations at the selected crossing and at most three choices at each further step. Even $8\ell^2 3^\ell$ is a sufficient count. Hence the minus probability is bounded by $\sum_{\ell\ge4}8\ell^2(3e^{-10})^\ell<1/4$. This also applies in the limit. Write $m_D(u)>1/2$ for plus magnetizations in these coordinates.

Products of the two extremal sign choices are pure for the decoupled system. To see this directly, flip entire ferromagnetic grids to make both choices plus. The product is the maximal Gibbs measure by simultaneous plus boundary conditions on the grids. In any convex decomposition every component is dominated by it, hence agrees on all increasing cylinders and must be identical. Undo the flips and lift by the affine bijection. Denote these pure states by $\mu_{++},\mu_{+-},\mu_{-+},\mu_{--}$.

Let $\Gamma_+=(\mu_{++}+\mu_{--})/2$ and $\Gamma_-=(\mu_{+-}+\mu_{-+})/2$. They are individually flip invariant and their expectations of $s_{A_u}s_{B_u}$ are respectively $\pm\xi^A_u\xi^B_u m_A(u)m_B(u)$. Thus the pairs differ even on local, flip-even observables at positive density. Put half the metastate weight on each $\Gamma$. Changing either hidden grid orientation just permutes this unordered pair.

## A version covariant under all finite bond changes

For a perturbation $F$ on finitely many bonds let $L_F$ reweight a state by $\exp(\sum F_{xy}s_xs_y)$ and normalize. It bijects Gibbs measures at $J$ with those at $J+F$ by conditioning. Its inverse is $L_{-F}$ and $L_F L_G=L_{F+G}$. It preserves extremality since inverse reweighting would turn a nontrivial decomposition into another with strictly positive adjusted weights. The two members of a flip pair have identical normalizers. Reweight each metastate atom separately, keeping its outer mass fixed.

To ensure that the resulting kernel depends only on the observed couplings, consider all configurations differing on finitely many bonds from a configuration of the specified form, allowing any grid strengths in the stated interval. If two such unmodified templates differ on finitely many bonds, they have the same offset by the edge pattern. Outside a sufficiently large cell square the gauge signs on each grid agree up to a single sign, since the exterior grid is connected and the bond signs agree. Match these two orientations. Finite boxes of whole cells with the same exterior grid sign choices in the matched gauges then have identical boundary spins there, and no exterior C spin interacts across the boundary. Their laws are related exactly by the finite reweighting for every sufficiently large box. Taking limits commutes with this reweighting because the density is a bounded positive cylinder function. The corresponding unordered pairs therefore transform into each other. The composition identity proves independence of the chosen repair, including for intermediate changes that violate every bridge constraint.

For measurability, try offsets and integer square radii in a fixed enumeration. Require the exterior induced graph and couplings to have the prescribed form, including the sign product $+1$ on every finite grid cycle there. Permit arbitrary changes incident to the finite interior within the finite interaction range. These are countably many Borel tests. Choose the first successful pair. Recover exterior signs along predetermined paths from an exterior root on each grid. Fill the missing signs and bridge signs with plus and the missing strengths with five, and set grid bonds crossing the cut by the recovered endpoint signs. This produces a measurable template. Its Gibbs limits are measurable cylinder by cylinder. Reweight by the actual finite difference. The same construction works for finitely many extra bonds by enlarging the square to contain their endpoints. Independence of repair and translation covariance of the grid limits give translation covariance even though the repair itself used an origin.

Finally, the pair $(J,\Gamma_+)$ constructed using the original iid hidden signs is a translation-equivariant factor of the ergodic marked-cell process with offset. Flipping all hidden signs on grid B preserves that law and $J$ and interchanges the two atoms. Its conditional law given $J$ is precisely the displayed metastate. This proves joint translation ergodicity and in particular rules out a decomposition into distinct translation-covariant kernels for this disorder law.

## Relation to the question

Newman, Read and Stein, [§§III–IV](https://arxiv.org/pdf/2204.10345#page=9), give the covariance definitions and discuss the finite-support question on p. 15. Their symmetry convention matters here. Read, [§IV C, pp. 22–24](https://arxiv.org/pdf/2406.13071#page=22), discusses Mattis gauges, symmetry breaking boundary choices and slab examples. The construction above uses two interlaced ordered grids, frustrated triangles with exact thermal cancellation and a finite-change extension. The two atoms survive counting each global spin-flip pair only once. No independence of the original bonds or chaotic size dependence for periodic boundaries is inferred.

**Related construction.** D. Titov's [PC-3540, issue 2990](https://github.com/OpenRSI-Foundation/physics-commons/issues/2990) and [proof](https://github.com/DTitovAI/physics-commons-research/blob/c6ddf4122842da1af093fa086c655fa8c6f3c2c7/pc-3540-two-characters/proof.md) already use thermal cancellation in a connected frustrated network. That example mixes a single-pair state with one having diffuse pure-state law, and the joint law is decomposable. Here every atom is single-pair and the hidden relative orientation gives a translation-ergodic joint law with exactly two such atoms. We claim no priority for the decoration idea itself.
