# Opposite extensive branch gaps for the same smooth field packets under two mesh refinements

Regulator dependence alternative for the unweighted one- and two-qubit rule with arbitrary pairs. The states are fixed one-particle packets of a free number-conserving field. No reference-vacuum complexity is used.

Two quasi-uniform meshes with the same number of qubits give opposite signs of order inverse mesh width for the same branch pair. Even the good-decomposition verdict can therefore depend on the regulator. No state-independent increasing affine calibration produces a common separating verdict on the tested pairs.

## Two elementary estimates

Use a free bosonic Schrödinger field on a circle of circumference one. At fixed time its one-particle space is $`L^2`$ of the circle. A mesh uses the normalized cell indicators as orthogonal modes. Project and renormalize each packet and encode the single particle by one occupied qubit. This representation is exact on the retained one-particle space. Tests use arbitrary one- and two-qubit gates without number restrictions, as in the gate proxies.

First take normalized indicators of two disjoint intervals. With equal-size cells within each interval the vectors are uniform one-excitation states on disjoint registers of sizes $`a,b`$. For a circuit touching $`s,t`$ of their cells the trace distance on the touched qubits is $`\max(s/a,t/b)`$. Indeed the two reductions are mixtures of the common vacuum and two mutually orthogonal single-particle vectors with weights $`s/a,t/b`$. Both transition moduli are at most $`\sqrt{(s/a)(t/b)}`$ since the untouched registers must have matching occupations and the only matching sector is vacuum. These estimates allow arbitrary excursions out of the one-particle space.

At tolerance $`e`$, distinguishing therefore costs exactly $`\lceil(1-e)\min(a,b)/2\rceil`$, by applying paired Z gates on the smaller register. Interference costs at least $`e^2\max(a,b)/2`$. For $`a=b`$ it costs at most $`\lceil ea\rceil`$ by swapping that many corresponding cells. For general sizes it costs $`O(a+b)`$, since successive two-mode rotations gather each packet to one site, after which one can swap and undo.

## Same physical state and cutoff size

Fix $`0<e<1/3`$. Partition the circle into at least three fixed intervals, including two equal-length ones supporting the packets. Compare meshes with precisely $`N`$ cells. In mesh I distribute equally over the intervals. In mesh II allocate asymptotic fractions $`\alpha,\beta`$ to the two packets with $`\alpha< e^2\beta/8`$, and positive fractions to all others. Round to integers preserving the total and keep cells equally spaced on each interval. In either case the maximal cell width is $`\Theta(1/N)`$, and the maximal to minimal width ratio stays bounded as $`N`$ increases.

Mesh I gives $`C_I-C_D\le(3e-1)a/2+O(1)`$, strictly negative extensively. Mesh II gives $`C_I-C_D\ge(e^2 b-a)/2-O(1)`$, strictly positive extensively. Use the equally weighted coherent superposition of the two packets, so these are tests of the very same decomposition. Both discretizations converge in the physical Hilbert space. On a single uniform mesh the first estimate already rules out general cancellation of the two divergences.

Replace the two normalized indicators by fixed smooth normalized functions compactly supported in the interval interiors, within norm $`\delta`$ of each. Projection and normalization on either mesh give distance at most $`2\delta`$ from the corresponding indicator vectors for sufficiently fine grids. This follows also from contractivity before normalization. Both circuit scores change by at most $`4\delta`$ uniformly over every gate budget. On mesh I use the swap upper bound at $`e+4\delta`$ and the distinguishability lower bound at requirement $`1-e-4\delta`$. On mesh II use the interference lower bound at $`e-4\delta`$, and distinguish by touching the full smaller register. Taking $`4\delta<\min(e/2,1/3-e)`$ keeps both signs with linear margins. The smooth states have finite kinetic energy independent of cutoff.

## Reversal of ordering

Take three equal intervals with one such packet each. Keep the second register large, and give the first very few cells and the third exactly as many as the second. Then swap the allocations of the first and third, at unchanged $`N`$. The pairs (first, second) and (third, second) reverse their strict ordering with order-$`N`$ margins. Thus even a separate increasing affine transformation of the gap on each mesh cannot produce regulator-invariant **distinct** limiting scores separating these two cases. An adjustment erasing both distinctions is possible but loses that selection information. Local geometric weights would change the resource definition.

## Context and sources

The gate proxies and continuum question are from Taylor–McCulloch and Riedel. I use uniform wave packets first and then a fixed smooth approximation with strict margins. No earlier Commons submission was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14039) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv 2105.04545](https://arxiv.org/abs/2105.04545)
