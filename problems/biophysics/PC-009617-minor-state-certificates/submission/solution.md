# PC-9617 · Which minor states are forced by exchange averages? Sharp certificates and indistinguishable exchange paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separating exchange-averaged NMR data into distinct protein conformations and populations](https://openrsi.foundation/openrsi-physics/commons/p/PC-009617/)

**Full solution**

Neither the number of conformers, their structures nor even the presence of a specified 5% conformer is generally determined. Opposite parity ensembles have identical complete one- and two-coordinate exchange path laws. I give necessary and sufficient conditions for exact unique decomposition and a sharp lower population certificate with joint error. A synthetic contrast resolves the absent coordinate with a certified 3.65–4.35% population in a mixed example.

A negative solution to general recovery, with conditional inversion. The setting is the specified population-average model. The stronger time-dependent counterexample specifies exactly which experiments it preserves. No claim about a particular measured protein or an unrestricted complete set of joint probes.

## What can be recovered

Take the state space $X$ to be the specified admissible atomic structures modulo unobservable symmetries. A state is a distinct point, not a copy carrying another label. Assume $X$ compact and the calibrated forward vector $f:X\to\mathbb R^d$ continuous. Write $Y$ for the compact convex uncertainty region of the true mean. The forward functions can be highly nonlinear on structures. For instance one averages the postulated distance-dependent signal, before converting an average back to an apparent distance. Stack fields with common populations. Distinct temperatures with unknown populations require separate constraints, or an explicit joint thermodynamic model.

For any candidate data the full answer in this model is a set. First intersect $Y$ with $K=\operatorname{conv} f(X)$. An empty intersection rejects the model and error allowance. For each retained $y$, the following rules give both a test for a unique atomic answer and a test of which points must participate.

1. Let $G$ be the minimal face of $K$ containing $y$. Form $Z=f^{-1}(G)$. An exact decomposition at $y$ is unique **if and only if** $Z$ consists of at most $d+1$ points with affinely independent indexed images. In that case the count and structures are precisely $Z$, with weights given by solving $\sum p_i(1,f(x_i))=(1,y)$. For uncertain data, uniqueness also requires the intersection to be a singleton.
2. With ambiguity, the minimum count is the first $k=1,\dots,d+1$ for which a convex combination of $k$ images hits $Y$. To test any specified finite count, use distinct points and strictly positive weights. At exact $y$, if $Z$ is finite its cardinality is the maximum count. If it is infinite there is no finite upper bound. The set of jointly allowed structures and weights at each count is given by this same finite mixture feasibility test.
3. An exact named structure $x_*$ is necessary iff $Y$ misses $\operatorname{conv}f(X\setminus\{x_*\})$. There is deliberately no closure in this test. A stable experimental question uses a neighborhood instead, as below.

Here are proofs. Starting at $K$, if $y$ is on the relative boundary intersect with a supporting hyperplane through $y$ that is nonconstant on the current affine hull. Repeat until $y$ is relatively interior. These are faces and the last is minimal since every segment from a point in it to $y$ extends beyond $y$ in it. Equality in each supporting inequality forces any probability representation to stay there almost surely. For any finite selection from $Z$, its average image can be included with small positive weight, by this extension property. Represent the residual by at most $d+1$ points by eliminating affine dependences in a convex combination. Thus every finite selection can appear simultaneously. An affine dependence on such a selection allows a small signed perturbation preserving the observations and positivity. This proves the criterion, including coincident images. The exact-point test holds even for general probability measures. A barycenter lies in the convex hull of the set on which the law is concentrated. Indeed it lies in the closure, and if on its relative boundary, the same hyperplane argument restricts the law in lower dimension. Relative interior points of the closure belong to the convex hull, as can be seen by approximating vertices of a surrounding simplex.

## A sharp population certificate

Specify a relatively open minor basin $U$ with nonempty complement. Define
$$
h_0(a)=\max_{X\setminus U}a\cdot f,\quad
h(a)=\max_X a\cdot f,\quad
b(a)=\min_{Y}a\cdot y.
$$
For feasible data the least mass required in $U$ is exactly
$$
p_*=\max\left(0,\ \sup_{h(a)>h_0(a)}
\frac{b(a)-h_0(a)}{h(a)-h_0(a)}\right),
$$
with zero if there is no eligible direction. In particular any positive certificate is a **single contrast of measurements**. For a joint ellipsoid $Y=\hat y+L\mathbb B_2$, use $b=a\cdot\hat y-\|L^Ta\|_2$. A uniform additive forward discrepancy set can also be subtracted from $Y$ by Minkowski addition of its negative, giving a conservative allowance when the actual error is more restricted.

To prove sharpness, the attainable set with at most $t$ mass inside is exactly
$$
K_t=(1-t)\operatorname{conv} f(X\setminus U)+tK.
$$
Split off $1-t$ mass outside, or form precisely this mixture in reverse. The sets are compact. Intersection with $Y$ is equivalent by strict separation to $b(a)\le (1-t)h_0(a)+t h(a)$ for every $a$. This proves the formula and attainment of the minimum. A computation may use upper bounds on both supports to certify a proposed budget impossible, and a feasible mixture for the opposite bound. Merely maximizing over sampled structures without coverage bounds could falsely certify necessity. In a continuum a point may be required exactly while its removal can be approximated arbitrarily well. That is why the distinction between point and basin matters.

## An ambiguity surviving exchange dynamics

Consider three binary local structural coordinates $x_i=\pm1$ on a common scaffold, with all eight combinations admissible. Each sign selects one of two positions of a local group, so they encode distinct structures. Consider an ideal panel of every local and pair-dependent response. This includes any function of one or two group positions, including nonlinear intergroup distance functions. Ensemble A puts $4/5$ at $(-,-,-)$ and spreads the rest equally over the four vertices with $x_1x_2x_3=-1$. Ensemble B uses the same base mass and spreads the rest over positive parity. They have respectively four and five occupied states. The proposed $(+,+,+)$ occurs with probability zero and $1/20$. Every two-coordinate marginal agrees, since for a fixed pair there is exactly one completion of each parity. This example requires neither coincident full structural fingerprints nor errors.

At Poisson times of rate $r$ redraw the entire structure independently from the given ensemble, starting in stationarity. These are reversible finite-state dynamics and $r$ can be arbitrarily large. Project onto **any fixed pair**. Even the full path law agrees between A and B, since the projected refresh distribution and the clock agree. Consequently any separate experiment whose response functional uses just that projected history has the same distribution, for any field and with common measurement noise. Repeating such experiments on independent realizations does not break the ambiguity. Simultaneously reading several probes on the same trajectory, three-group effects on a chemical shift, or sufficiently informative constraints on the exchange network can do so. The usual mean assumption itself need not hold for nonlinear exchange-sensitive observables.

## Quantitative resolution test

The functions $\chi_S(x)=\prod_{i\in S}x_i$ form an orthogonal basis on the cube. Suppose six normalized contrasts recover the first and second moments, and a seventh reports the missing triple moment. With $m_\varnothing=1$ the inverse is
$$p(x)=\tfrac18\sum_S m_S\chi_S(x).$$
Use a synthetic mixture of one part A and four parts B. The singles are $-4/5$, pairs $4/5$ and triple $-17/25$. Allow simultaneous absolute errors $1/250$ in each nonconstant moment. This is an illustrative calibration budget in dimensionless units. The target population is $0.04\pm0.0035$. Both endpoints are feasible since each weight moves by at most $0.0035$ and the smallest nominal weight is $0.01$. Without the triple contrast the exact first six allow the full interval $[0,0.05]$ by the two mixtures and the $(+,+)$ marginal. The [exact arithmetic check](../populations.py) verifies both ensembles and every corner of the error box. The extra contrast is a specification of information, without assuming any particular NMR instrument supplies it.

Thus even complete pair information can conceal a required change in the number of occupied atomic structures. Successful decomposition depends on the joint forward map and the measured point. Parsimony alone cannot turn one of the possible ensembles into ground truth.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009617/)

- [Long-range NMR and maximum occurrence](https://pmc.ncbi.nlm.nih.gov/articles/PMC4782772/), especially the sections on occurrence and errors.
- [Conformational ensembles and regional occurrence](https://pmc.ncbi.nlm.nih.gov/articles/PMC8921464/).
- [Steady-state free precession and exchange](https://arxiv.org/abs/2605.24895), an example where the dynamics supply information beyond averages.

## Prior work on this problem

Regional minimum and maximum occurrence are established NMR methods. I give a measurement-space certificate with no fixed grid, a uniqueness criterion for the whole atomic decomposition and a counterexample preserving even separate time-dependent signal laws. No previous Commons solution was found.
