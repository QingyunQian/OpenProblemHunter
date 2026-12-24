# Jointly certifying common slit filters via an interior mixture, stability bounds, and Mayer–Knill probe reduction

Assume an operational theory with a finite-dimensional convex state space, classical randomization, a unique unit effect, tomographically complete preparations and readout effects, and repeatable use of the same devices on the same type of system without memory. Allow an independent pass flag or a calibrated unit readout of the transmitted beam. Count failures, including loss. The system is the admitted input sector of the experiment. Completeness, including absence of untested degrees of freedom, is a calibration assumption. These notions require no Hilbert-space vocabulary.

Write $`p_I` for the pass effect with open paths $`I`. The following tests characterize common projective filters in quantum realizations.

1. Require $`\sum_i p_i=1` and $`p_I=\sum_{i\in I}p_i` as effects, checked on an affine basis of preparations. Subscripts $`i` denote singletons.
2. For each nonzero $`p_i` choose a preparation $`s_i` passing with certainty. Require that some positive mixture of these preparations is interior in the whole normalized state space. A finite witness of interiority is a full-dimensional cross-polytope of available preparations about that mixture.
3. For each $`I` check that every preparation passing with certainty is returned unchanged on the pass branch, tested with a separating readout. It suffices to use an affine basis of the certain face, assuming that face is operationally characterized. An empty face needs no tests.

In step 2 the $`s_i` are allowed to be mixed. If permanently inaccessible paths are part of the admitted space, add a residual outcome with effect $`1-\sum_i p_i`, include it in step 2, and impose the subset formula only on the actual openings. No physical update for the residual outcome is needed.

## Relation to prior criteria

Step 3 is the **neutrality** condition of Ududec, Barnum and Emerson ([arXiv:0909.4787](https://arxiv.org/abs/0909.4787)) in their definition of a filter. Their formalism also requires a projection and a complement. Kleinmann ([arXiv:1402.3583](https://arxiv.org/abs/1402.3583), Definition 2) distinguishes neutrality on states from coherence on effects in the operational theory, and derives the projective Lüders compression in the quantum setting (Sec. III.1). For the reduced pure-probe update test below, Mayer and Knill, *"Quantum Process Fidelity Bounds from Sets of Input States"* (Phys. Rev. A 98, 052326, 2018; [arXiv:1805.04491](https://arxiv.org/abs/1805.04491), Theorem 1), prove that a set of pure input states identifies the identity (or any unitary) process on a $`d`$-dimensional Hilbert space if and only if the states span the space and their overlap graph is connected, using the Stinespring dilation and inner-product argument, and note that $`d`$ states suffice.

I do not claim neutrality, the uniqueness of the quantum update for an already sharp effect, or the spanning-connected pure-state identity test itself as new. My contribution here is (i) the **joint** operational certification criterion for the whole family of independently supplied slit blockers without assuming they are filters—using the interior-mixture witness to certify mutual orthogonality, sharpness, and exhaustiveness without assuming idempotence, together with the subset-additivity equalities tying every multi-slit setting to the same path projectors—(ii) applying Mayer and Knill's Theorem 1 operationally to the certified certain face $`\operatorname{ran}\Pi_I`$ of each filter, and (iii) the explicit deterministic stability bound rounding an almost-sharp blocker family to orthogonal projectors and bounding the induced map error in trace norm. No equivalence of neutral and coherent maps in a general operational theory is required.

## Sufficiency in quantum theory

Take the full finite-dimensional quantum state space and trace-nonincreasing CP pass maps. Let $`E_i` be the singleton effects and $`S_i` their eigenvalue-one spaces. Positivity implies $`s_i` is supported in $`S_i`, and $`\sum E_i=I` implies $`E_jS_i=0` for $`j\ne i`. These spaces are mutually orthogonal. An interior mixture has full rank, hence they exhaust the space. Consequently $`E_i` is precisely the orthogonal projector $`\Pi_i` onto $`S_i`. A zero effect corresponds to the zero projector.

Step 1 now fixes the effect of every filter as $`\Pi_I=\sum_{i\in I}\Pi_i`. For any Kraus list of this filter, $`\sum K_r^\dagger K_r=\Pi_I` forces $`K_r=K_r\Pi_I`. Its action therefore factors through compression by $`\Pi_I`. Step 3 makes that action the identity on all states in the compressed space, and by linearity on all its operators. The map is exactly $`\rho\mapsto\Pi_I\rho\Pi_I`, including its extension to a spectator. This also treats the zero compression.

Conversely take normalized maximally mixed states on the nonzero projectors, with strictly positive mixing weights. They witness step 2, and projective compression passes the other tests. If the operational dimension of the state space is known as $`D-1`, the quantum dimension is $`\sqrt D` under the full-state assumption. The ranks of singleton witnesses can also be certified by the dimensions of their minimal faces. In quantum theory their sum is $`\sqrt D` under step 2, so the required number of affinely independent preparations in step 3 for a subset is the square of its summed rank. The criterion itself only asks for affine spanning.

For three slits the claimed click identity follows by expanding the compression against a common downstream effect. Every diagonal path block and every pair of off-diagonal blocks cancels. Checking this single scalar identity alone cannot certify the implementation. A device that resolves and forgets the individual open paths has the same pass effects and still gives zero third-order interference, but erases a two-path superposition. The test is exact and relies on operational tomography, with no claim of device-independent certification from one detector.

## A smaller update test (applying Mayer–Knill Theorem 1)

As an operational application of Theorem 1 of Mayer and Knill (Phys. Rev. A 98, 052326, 2018; [arXiv:1805.04491](https://arxiv.org/abs/1805.04491)) to the range of each certified projector $`\Pi_I`$, step 3 can be replaced by a linear-in-rank pure-probe test. In each nonempty certain face exhibit pure preparations whose positive mixture is relatively interior in the face. Join two if they cannot be perfectly distinguished in a single shot. Require a connected graph and verify unchanged output for each of these preparations alone. Extremality, relative interior, distinguishability and equality of preparations can all be specified in terms of the calibrated convex state space and its experimental tests. Assume access to the full quantum states and effects when interpreting these properties, including the distinguishability test. This is essential. Failure to distinguish with an incomplete menu does not certify an edge.

In quantum theory, once steps 1 and 2 have certified that the filter's effect is $`\Pi_I`$, its pass map factors through compression by $`\Pi_I`$ and restricts to a CPTP map on the rank-$`r`$ subspace $`\operatorname{ran}\Pi_I`$. The pure preparations are rays spanning $`\operatorname{ran}\Pi_I`$ and edges of the operational non-distinguishability graph are precisely edges of the nonzero-overlap graph $`\langle v_i, v_j\rangle \ne 0`$. By Theorem 1 of Mayer and Knill ([arXiv:1805.04491](https://arxiv.org/abs/1805.04491))—recalled here in full for completeness—a Stinespring dilation on $`\operatorname{ran}\Pi_I`$ is an isometry, preservation of each pure probe $`v_j`$ forces its image to take the form $`v_j\otimes e_j`$ with unit environment state $`e_j`$, and inner products give

```math
\langle v_i,v_j\rangle=\langle v_i,v_j\rangle\langle e_i,e_j\rangle.
```

Every edge forces $`e_i=e_j`$, so connectivity makes the environment vector constant across the spanning set and identifies the map on $`\operatorname{ran}\Pi_I`$ as the identity. As noted in Mayer and Knill, $`r`$ probes suffice on a rank-$`r`$ face (for example an orthonormal first vector and its normalized sums with each remaining basis vector), replacing $`r^2`$ affine-basis tomography inputs once the face geometry is calibrated. For a zero effect no probes are needed.

The affine-basis version of step 3 was indeed tomography restricted to certain faces. This alternative requires just $`r` input rays instead of $`r^2` for the update, given the calibrated geometry. A trusted extremal acceptance effect uniquely identifying the desired output ray also suffices for its readout. Calibration of the state space and tests can itself be expensive. The question asks for operationally specified tests implying the implementation **if** quantum theory holds. This is why trusted preparations, known system boundaries, and the same output type are legitimate explicit hypotheses here. A single final detector with no such resources could not make these inferences. The argument gives the pass transformations, not uniqueness of an internal optical circuit.

## Stability under specified deterministic errors

For a separate quantitative version suppose the input dimension is $`d`, measured pass effects satisfy

```math
\|\sum_i E_i-I\|\le e,\quad \|E_I-\sum_{i\in I}E_i\|\le a,\quad
\operatorname{Tr}(E_i s_i)\ge1-b,\quad
\mu=\sum_i w_i s_i\ge\kappa I
```

with positive weights summing to one. Here the singleton list may include explicitly zero effects by omitting them, and the norms are operator norms. The margin on $`\mu` can be expressed by requiring that it contain every normalized preparation with mixing weight at least $`\kappa`. Effect error is a supremum of probability errors. Put $`u=(2b+e)/\kappa`. On preparation $`s_i` the own defect $`E_i(I-E_i)` has mean at most $`b` and all other defects together at most $`e+b`. Average and use the lower margin to obtain $`\sum_i\operatorname{Tr} E_i(I-E_i)\le u`.

Round each singleton at $`1/2` to a projection $`P_i`. The scalar inequality $`\min(x,1-x)\le2x(1-x)` gives $`\sum_i\|P_i-E_i\|_1\le2u`. Set $`t=e+2u` and assume $`dt<1`. Then $`S=\sum P_i` is within $`t` of identity. Its integer trace must be $`d`, so the concatenation $`V` of orthonormal column bases for these subspaces is square and invertible. Since $`VV^*=S`, its polar unitary is within $`t` of $`V`. The corresponding mutually orthogonal column-block projectors $`Q_i` thus satisfy

```math
\|E_I-Q_I\|\le a+2u+t(1+\sqrt{1+t})=:\Delta,\qquad Q_I=\sum_{i\in I}Q_i.
```

Indeed apply the two-factor perturbation bound to the whole selected column submatrix, whose norm is at most $`\sqrt{1+t}`.

For this variant assume the **subnormalized** output of the pass map differs from each input with pass probability at least $`1-\Delta` by trace norm at most $`z` (calibrated distinguishability, including the pass weight). This stronger approximate face test can be costly. For every input state $`\rho`,

```math
\|\Phi_I(\rho)-Q_I\rho Q_I\|_1\le z+2\sqrt{\Delta}+\Delta .
```

The $`Q_I` block contributes at most $`z` by the test and homogeneity. In a Kraus dilation $`K`, the complementary restriction has norm $`\|K(I-Q_I)\|\le\sqrt{\Delta}` and $`\|K\|\le1`, bounding the two cross terms and the remaining block before tracing the environment. Thus there is stability with a specified margin and uniform calibration. This estimate is for system inputs. Inferring all these uniform errors from finite counts, or an optimal robust version of the reduced pure-probe protocol, is outside the claim.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
