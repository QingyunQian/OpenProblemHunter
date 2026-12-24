# Uniform-lattice packet limits and a nonuniform mesh reversal with Riedel thresholds

Exact uniform-lattice asymptotics for two congruent disjoint wave packets, and a mesh-dependence example under Riedel's separate thresholds with arbitrary pairs of qubits.

For translated packets the uniform-lattice resource limits are inverse concentration lengths at the two test thresholds, with a factor of one half for distinction. The extensive reversal for nonuniform refinements uses separate thresholds. Taylor and McCulloch's common threshold gives a positive extensive gap on both indicator meshes.

## Two elementary estimates

Use a free bosonic Schrödinger field on a circle of circumference one. At fixed time its one-particle space is $`L^2`$ of the circle. A mesh uses the normalized cell indicators as orthogonal modes. Project and renormalize each packet and encode the single particle by one occupied qubit. This representation is exact on the retained one-particle space. Tests use arbitrary one- and two-qubit gates without number restrictions, as in the gate proxies.

First take normalized indicators of two disjoint intervals. With equal-size cells within each interval the vectors are uniform one-excitation states on disjoint registers of sizes $`a,b`$. For a circuit touching $`s,t`$ of their cells the trace distance on the touched qubits is $`\max(s/a,t/b)`$. Indeed the two reductions are mixtures of the common vacuum and two mutually orthogonal single-particle vectors with weights $`s/a,t/b`$. Both transition moduli are at most $`\sqrt{(s/a)(t/b)}`$ since the untouched registers must have matching occupations and the only matching sector is vacuum. These estimates allow arbitrary excursions out of the one-particle space.

With Riedel's separate normalized thresholds $`1-e`$ for distinction and $`e`$ for interference, distinguishing therefore costs exactly $`\lceil(1-e)\min(a,b)/2\rceil`$, by applying paired Z gates on the smaller register. Interference costs at least $`e^2\max(a,b)/2`$. For $`a=b`$ it costs at most $`\lceil ea\rceil`$ by swapping that many corresponding cells. For general sizes it costs $`O(a+b)`$, since successive two-mode rotations gather each packet to one site, after which one can swap and undo.

## Same physical state and cutoff size

Fix $`0<e<1/3`$. Partition the circle into at least three fixed intervals, including two equal-length ones supporting the packets. Compare meshes with precisely $`N`$ cells. In mesh I distribute equally over the intervals. In mesh II allocate asymptotic fractions $`\alpha,\beta`$ to the two packets with $`\alpha< e^2\beta/8`$, and positive fractions to all others. Round to integers preserving the total and keep cells equally spaced on each interval. In either case the maximal cell width is $`\Theta(1/N)`$, and the maximal to minimal width ratio stays bounded as $`N`$ increases.

Mesh I gives $`C_I-C_D\le(3e-1)a/2+O(1)`$, strictly negative extensively. Mesh II gives $`C_I-C_D\ge(e^2 b-a)/2-O(1)`$, strictly positive extensively. Use the equally weighted coherent superposition of the two packets, so these are tests of the very same decomposition. Both discretizations converge in the physical Hilbert space. On a single uniform mesh the first estimate already rules out general cancellation of the two divergences.

Replace the two normalized indicators by fixed smooth normalized functions compactly supported in the interval interiors, within norm $`\delta`$ of each. Projection and normalization on either mesh give distance at most $`2\delta`$ from the corresponding indicator vectors for sufficiently fine grids. This follows also from contractivity before normalization. Both circuit scores change by at most $`4\delta`$ uniformly over every gate budget. On mesh I use the swap upper bound at $`e+4\delta`$ and the distinguishability lower bound at requirement $`1-e-4\delta`$. On mesh II use the interference lower bound at $`e-4\delta`$, and distinguish by touching the full smaller register. Taking $`4\delta<\min(e/2,1/3-e)`$ keeps both signs with linear margins. The smooth states have finite kinetic energy independent of cutoff.

## Reversal of ordering

Take three equal intervals with one such packet each. Keep the second register large, and give the first very few cells and the third exactly as many as the second. Then swap the allocations of the first and third, at unchanged $`N`$. The pairs (first, second) and (third, second) reverse their strict ordering with order-$`N`$ margins. Thus even a separate increasing affine transformation of the gap on each mesh cannot produce regulator-invariant **distinct** limiting scores separating these two cases. An adjustment erasing both distinctions is possible but loses that selection information. Local geometric weights would change the resource definition.

## Common thresholds and an exact uniform-grid limit

Normalize both proxy scores by two, i.e. take half the difference modulus for distinction and half the sum of the transition moduli for interference. Riedel's convention above uses $`d=1-e`$ and $`h=e`$ respectively. Taylor and McCulloch's definitions instead permit the same $`d=h=\Delta`$. In the latter case, for the two indicator packets, the first cost is $`\lceil\Delta\min(a,b)/2\rceil`$. The touch counts obey $`st\ge\Delta^2ab`$, so the second cost is at least $`(s+t)/2\ge\Delta\sqrt{ab}`$. The gap is at least $`\Delta\min(a,b)/2-1`$ on both meshes.

Here is a uniform-lattice result at either pair of thresholds $`0<d,h<1`$. Take two disjoint copies of one normalized smooth packet, translated by half the circle, with positive separation of their supports. Use even $`N`$, spacing $`1/N`$ and the cell-mode encoding above. Their discrete weights coincide up to permutation. Let $`F_N(j)`$ be the sum of the largest $`j`$ weights of one packet and $`k_N(u)`$ the first $`j`$ attaining mass at least $`u`$. Then exactly

```math
C_D=\lceil k_N(d)/2\rceil,\qquad C_I=k_N(h).
```

For distinction the touched masses replace $`s/a,t/b`$ in the trace-distance proof, and Z gates attain the bound. For interference any $`g`$ gates give score at most $`\sqrt{F_N(s)F_N(t)}\le F_N(g)`$ by arithmetic-geometric mean, $`s+t\le2g`$ and concavity of the linearly interpolated partial sums, continued constantly after saturation. Swapping the $`g`$ largest cells with their translates attains the bound for both transition elements.

Define $`F(u)`$ as the supremum of the mass of $`|f|^2`$ on measurable sets of length $`u`$, and $`k(v)`$ as its first inverse. The normalized cell averages of $`f`$ converge in $`L^2`$, hence their densities converge in $`L^1`$. This bounds the uniform error of the corresponding concentration functions by the same $`L^1`$ error. For a step density the concentration function is exactly the linear interpolation of $`F_N(j)`$ at $`j/N`$. The limit $`F`$ is continuous and strictly increasing until it reaches one, since the decreasing rearrangement is positive up to the measure of the nonzero set. Therefore $`k_N(v)/N\to k(v)`$ for $`0<v<1`$. In particular

```math
\lim_{N\to\infty}(C_I-C_D)/N=k(h)-k(d)/2.
```

With a common threshold this is $`k(\Delta)/2>0`$. Thus there is an explicit nontrivial multiplicative renormalization for these fixed states on this uniform lattice. The different nonuniform refinements above do not refute that statement.

## Context and sources

In response to the [review of #6608](https://github.com/OpenRSI-Foundation/physics-commons/issues/6608), I separate the conventions in arXiv:2506.15663 Eqs. (3) and (4) and arXiv:2308.04494 Definitions 2 and 3, and add a positive uniform-grid theorem. The gate proxies and continuum question are from Taylor–McCulloch and Riedel. I use uniform wave packets first and then a fixed smooth approximation with strict margins.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14039) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv 2105.04545](https://arxiv.org/abs/2105.04545)
