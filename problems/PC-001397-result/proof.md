# A finite-dimensional operational criterion

Assume an operational theory with a finite-dimensional convex state space, classical randomization, a unique unit effect, tomographically complete preparations and readout effects, and repeatable use of the same devices on the same type of system without memory. Allow an independent pass flag or a calibrated unit readout of the transmitted beam. Count failures, including loss. The system is the admitted input sector of the experiment. Completeness, including absence of untested degrees of freedom, is a calibration assumption. These notions require no Hilbert-space vocabulary.

Write $`p_I` for the pass effect with open paths $`I`. The following tests characterize common projective filters in quantum realizations.

1. Require $`\sum_i p_i=1` and $`p_I=\sum_{i\in I}p_i` as effects, checked on an affine basis of preparations. Subscripts $`i` denote singletons.
2. For each nonzero $`p_i` choose a preparation $`s_i` passing with certainty. Require that some positive mixture of these preparations is interior in the whole normalized state space. A finite witness of interiority is a full-dimensional cross-polytope of available preparations about that mixture.
3. For each $`I` check that every preparation passing with certainty is returned unchanged on the pass branch, tested with a separating readout. It suffices to use an affine basis of the certain face, assuming that face is operationally characterized. An empty face needs no tests.

In step 2 the $`s_i` are allowed to be mixed. If permanently inaccessible paths are part of the admitted space, add a residual outcome with effect $`1-\sum_i p_i`, include it in step 2, and impose the subset formula only on the actual openings. No physical update for the residual outcome is needed.

## Sufficiency in quantum theory

Take the full finite-dimensional quantum state space and trace-nonincreasing CP pass maps. Let $`E_i` be the singleton effects and $`S_i` their eigenvalue-one spaces. Positivity implies $`s_i` is supported in $`S_i`, and $`\sum E_i=I` implies $`E_jS_i=0` for $`j\ne i`. These spaces are mutually orthogonal. An interior mixture has full rank, hence they exhaust the space. Consequently $`E_i` is precisely the orthogonal projector $`\Pi_i` onto $`S_i`. A zero effect corresponds to the zero projector.

Step 1 now fixes the effect of every filter as $`\Pi_I=\sum_{i\in I}\Pi_i`. For any Kraus list of this filter, $`\sum K_r^\dagger K_r=\Pi_I` forces $`K_r=K_r\Pi_I`. Its action therefore factors through compression by $`\Pi_I`. Step 3 makes that action the identity on all states in the compressed space, and by linearity on all its operators. The map is exactly $`\rho\mapsto\Pi_I\rho\Pi_I`, including its extension to a spectator. This also treats the zero compression.

Conversely take normalized maximally mixed states on the nonzero projectors, with strictly positive mixing weights. They witness step 2, and projective compression passes the other tests. If the operational dimension of the state space is known as $`D-1`, the quantum dimension is $`\sqrt D` under the full-state assumption. The ranks of singleton witnesses can also be certified by the dimensions of their minimal faces. In quantum theory their sum is $`\sqrt D` under step 2, so the required number of affinely independent preparations in step 3 for a subset is the square of its summed rank. The criterion itself only asks for affine spanning.

For three slits the claimed click identity follows by expanding the compression against a common downstream effect. Every diagonal path block and every pair of off-diagonal blocks cancels. Checking this single scalar identity alone cannot certify the implementation. A device that resolves and forgets the individual open paths has the same pass effects and still gives zero third-order interference, but erases a two-path superposition. The test is exact and relies on operational tomography, with no claim of device-independent certification from one detector.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
