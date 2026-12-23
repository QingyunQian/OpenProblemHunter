# PC-4163 | A two-point Gibbs-state overlap space from staggered order

**Claim and scope.** In every $d\ge3$, with independent continuous disorder on every finite shape and no internal Ising symmetry, the requested finite-size construction can have exactly two points. The permutation is spatial, induced by an odd translation. This answers the internal-symmetry formulation in PC-4163. The example has an underlying spatial structure, so it leaves open the broader speculation about absence of *any* microscopic explanation in [Read, pp. 64–65](https://arxiv.org/pdf/2406.13071). It is a random magnet with staggered order, with no assumption of a glassy phase.

At a common fixed positive temperature there are such models and translation-preserving changes of the one-body coupling of arbitrarily small size that yield a singleton with the very same boundary rule. The starting model may depend on the size requested. In fact the initial weak-field construction is stable on an interval. No universal instability of fixed ordered models is asserted.

## Disorder and order

Write $`H=-\sum_X J_X\sigma_X`$ with products on finite nonempty subsets of the cubic lattice. Use independent uniform variables, and anchor each translate of a shape at its lexicographically first site. Put $`\eta_i=(-1)^{\sum i_a}`$ and $`\tau_i=\eta_i\sigma_i`$. In the physical variables use fields in $`[\epsilon,2\epsilon]`$. Choose the pair coefficient **in the staggered variables** in $`[1,1+\epsilon]`$ for nearest neighbors and $`[\epsilon e^{-r},2\epsilon e^{-r}]`$ at graph distance $r\ge2$. Thus the physical pair coefficient is this variable times $`(-1)^r`$. Enumerate shapes of size at least three by $j\ge1$ and take physical coefficients uniform in $`[-a_j,a_j]`$ with

$$
a_j=\epsilon\,2^{-j-4}e^{-2\,{\rm diam}(X_j)}|X_j|^{-2}.
$$

Use graph diameter. All translate bundles are iid. Even a simultaneous flip on an arbitrary nonempty subset of sites would reverse at least one strictly positive field coefficient. It preserves neither the law nor a realization. For two spin values this exhausts nonidentity site-wise relabelings. Spatial displacements are excluded from this meaning of internal symmetry.

For each pair the sum of absolute higher coefficients containing it is bounded by $`\sum_{j:\,{\rm diam}\ge r}|X_j|a_j`$, less than the minimum staggered pair strength for small $\epsilon$. Hence every conditional pair log-odds cross difference is positive in staggered variables. The finite specifications are attractive by the lattice condition. After separating the unit nearest-neighbor term, the remaining coefficients $R$ satisfy

$$
\sum_{\text{shapes }X}|X|(1+{\rm diam}(X))\|R_X\|_\infty\le C_d\epsilon .
$$

All finite-volume energies include every term meeting the volume and use a fixed exterior. Differences below can equivalently be evaluated in the full lattice, since permuted anchors lie inside and exterior-only terms cancel.

## A shifted contour

We give the surface estimate to deal with the bias in the physical fields and the many-body tails. The method draws on [Ding and Zhuang](https://arxiv.org/abs/2110.04531) and the shifted-set argument of [arXiv:2507.11445, §6.2](https://arxiv.org/pdf/2507.11445). The disorder permutation here acts on anchored bundles, with no sign symmetry required.

In a box with plus staggered exterior, if $`\tau_0=-1`$, fill all finite holes of its nearest-neighbor minus component to obtain $D$. This is a finite connected set containing zero, inside the box, with connected complement and $n$ outgoing edges. Along every such edge the signs are minus inside and plus outside. Fix $D$. For $x\in D$ with $`x-e_1\in D`$ put $`\tau'_x=-\tau_{x-e_1}`$, put plus at the remaining sites of $D$, and leave the exterior of $D$ unchanged. Lost input sites are right endpoints of runs and have known minus sign, so this map is injective at fixed $D$.

The old plus set $E$ inside $D$ has all neighbors in $D$. The new minus set in $D$ is $`E+e_1`$. Its full edge perimeter equals that of $E$, and its exterior neighbors outside $D$ have plus sign. The old walls internal to $D$ numbered $`|\partial E|`$, with $n$ more across the boundary. The new walls meeting $D$ number exactly $`|\partial E|`$. The unit energy thus decreases by $2n$.

Move each physical disorder bundle forward along its $`e_1`$ run in $D$, wrapping the last back to the first. Call this permutation $`\pi_D`$, identical elsewhere. Away from the boundary the spin change is precisely translation of the physical spins, including for odd products. For an anchored shape with offsets $S\ni0$, compare its input energy to its output at the permuted anchor. They coincide if for every $s\in S$ the sites $`x+s,x+s+e_1`$ have the same membership in $D$ as anchor $x$. Exceptions number at most $`C n |S|(1+{\rm diam}(S))`$ by translating fixed coordinate paths from zero to each offset and its successor, counting crossings. Each error costs at most twice the coefficient bound. Consequently the probability of this contour is at most

$$
 \exp\{-\beta[(2-C_d\epsilon)n-F_D]\},\qquad
 F_D=\beta^{-1}\log\frac{Z(\pi_D J)}{Z(J)} .
$$

The opposite exterior and wrong sign work identically, with minus filling the unmatched sites.

## Simultaneous bound on the ratios

For arbitrary finite $D,D'$ use the same permutation definition, even outside the box. Changing one membership joins or splits runs and changes at most three input images. The two permutations therefore differ on at most $`3|D\triangle D'|`$ inputs. Conditional on the other inputs the differing bundles are iid and are moved to the same set of outputs in the two assignments. Thus the conditional mean of $`F_D-F_{D'}`$ vanishes. Resampling a bundle changes the difference by at most $`C_d\epsilon`$ since each log partition function divided by $\beta$ is Lipschitz in the sum of absolute energy changes. Bounded differences gives

$$
 \Pr(|F_D-F_{D'}|>u)\le 2\exp[-c_d u^2/(\epsilon^2|D\triangle D'|)]
$$

for distinct sets. The constants are independent of box and temperature.

Here are details of the finite nets used to sum this bound. Round $D$ to a union $`D_l`$ of aligned dyadic cubes of side $l$ by strict majority. Thus $`D_1=D`$. On a cube or two adjacent cubes the smaller color count is at most $`C_d l`$ times the internal cut size. Indeed route all ordered opposite pairs by coordinate paths. An edge is used by at most $`C_d l^{d+1}`$ ordered pairs, while the larger color has size at least $l^d/2$. Hence

$$
 |D_l\triangle D|\le C_d l n,\qquad
 k_l:=|\partial_{\rm coarse}D_l|\le C_d n/l^{d-1}.
$$

For the latter bound use the two-cube estimate on opposite labels and bounded multiplicity. A finite nonempty coarse set must have a boundary, so all approximants vanish beyond $`C_d n^{1/(d-1)}`$. The first such common empty scale also gives $`|D|\le C_d n^{d/(d-1)}`$.

The number of possible $`D_l`$ at fixed $n$ has logarithm at most

$$
 C_d\big[(n/l^{d-1})\log(2l)+\log(2n)\big].
$$

To see this, the fine boundary edges are connected under adjacency on unit plaquettes. Otherwise each component intersects every plaquette evenly, hence is itself a cut by path parity (unit squares generate lattice cycles). This contradicts minimality of the cut since both sides are connected. A tree tour of length $`O_d(n)`$ visits the boundary. Each coarse boundary edge can be marked at a fine cut edge in its pair of cubes. List the $k$ coarse edges in order of such marks on the tour. The first location has polynomially many choices by the volume bound and rooting. In coarse units the sum of successive distances is at most $`C_d(n/l+k)`$, including rounding. Recording signed coordinate increments by stars and bars, and orientations, costs at most $`C_d k\log(C_d+n/(lk))`$ in log count. This increases up to the stated bound using $`k\le C_d n/l^{d-1}`$, enlarging constants as needed. The finite labels are determined by the cut and the empty label at infinity. Summing over $k$, including zero, gives the estimate.

Apply the increment inequality between successive approximants, with distance in symmetric difference at most $`C_d ln`$ (here $l$ times $`n`$). By the two net counts and a union bound, with probability at least $0.99$ simultaneously for every rooted contour and scale,

$$
 |F_{D_l}-F_{D_{2l}}|
 \le B_d\epsilon\sqrt{l\,n\big[(n/l^{d-1})\log(2l)+\log(2n)\big]} .
$$

Indeed a sufficiently large $`B_d`$ leaves failure at most $`(2n)^{-6}`$ times an arbitrarily small constant per scale, with only $`O_d(\log(2n))`$ relevant scales. Summing to the empty set costs at most

$$
 C_d\epsilon\left[n\sum_{j\ge0}2^{-j(d-2)/2}\sqrt{1+j}
 +\sqrt{n^{1+1/(d-1)}\log(2n)}\right]\le C'_d\epsilon n .
$$

This is where $d\ge3$ enters. Choose $\epsilon$ small, then $\beta$ large and finite. On the good event each contour costs at least $n/2$ in the probability exponent divided by $\beta$. The $l=1$ count is at most $`\exp(C_d n)`$, so the disorder-averaged wrong-sign probability is below $1/10$ for either exterior uniformly in the box.

## Metastate, overlap and change of field

Attractiveness and absolute summability give maximal and minimal staggered Gibbs limits $`\Gamma_J^\pm`$ by monotone exhaustion. They are extreme since any Gibbs component is ordered below the maximum or above the minimum respectively and equality in the mixture forces equality on all increasing cylinders. Their averaged staggered magnetizations at zero differ by at least $1.6$. Equality of the states is invariant under even translations, whose action on the iid disorder is ergodic. Thus the states are almost surely distinct.

In $`[-L,L]^d`$ use exterior $`\sigma_i=(-1)^L\eta_i`$. This single deterministic size rule gives the NS empirical limit over all integer sizes with equal mass on the two Gibbs states. Finite changes of couplings give the usual normalized exponential tilt directly in each subsequence by bounded local reweighting. Odd translations exchange the two labels, even translations preserve each and are ergodic on the disorder. The joint law of disorder and sampled Gibbs state is therefore translation ergodic, hence indecomposable even before requiring coupling covariance of components.

For each cluster take the spatial mean of the product of its expectations in two sampled states. The two parity classes and the ergodic theorem give equal deterministic self overlaps, with the cross overlap symmetric. In the total overlap the squared distance is the weighted spatial mean of squared differences. Its singleton-cluster contribution is strictly positive by the magnetization bound and Jensen's inequality. Thus two distinct equal-norm vectors with these Gram entries and equiprobable labels give the DS law (independent draws repeat labels with positive probability). Transposition acts transitively by isometries.

Finally shift every physical field by a common $h\ge0$ **in the boxes before the limit**, keeping the random inputs and boundary rule. This respects translation invariance of the law and preserves independence and staggered attractiveness. For large $h$ the conditional physical field is uniformly at least $h-M$ with $M$ finite. The sum of single-neighbor influences is bounded by

$$
 4\beta e^{-2\beta(h-M)}\sum_{X\ni 0} (|X|-1)\|J_X\|_\infty ,
$$

by differentiating the conditional plus probability. The sum over non-singletons is fixed. Dobrushin uniqueness then gives a singleton. Let $`h_*`$ be the supremum of fields with distinct maximal and minimal states almost surely. It is finite and the set is nonempty. For any $`\delta>0`$ take a coexistence field within $\delta/2$ of $`h_*`$ and a field just above $`h_*`$ within $\delta/2$. At the former, strict separation of the singleton overlap follows from order and distinctness (equal one-site marginals everywhere would force equality by ordered coupling), with parity ergodicity as before. At the latter the extremal bounds coincide by the zero-one property. This yields the asserted arbitrarily close pair without assuming what happens at $`h_*`$. Conversely for $0\le h\le\epsilon$ the surface argument still holds after enlarging constants and choosing $\epsilon$ small initially. Thus a small uniform field change need not remove the effect at every starting point.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
