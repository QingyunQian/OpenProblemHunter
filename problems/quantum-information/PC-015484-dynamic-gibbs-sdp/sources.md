# PC-015484 · Sources, scope and verification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Prior work and contribution

* [Abbas et al., Challenges and Opportunities in Quantum Optimization](https://arxiv.org/abs/2312.02279) provides the optimization context. [Bouland et al.](https://arxiv.org/abs/2301.03763) develop dynamic Gibbs sampling for classical distributions in zero-sum games. The present construction works with general Hermitian updates and uses the expectation-test option in PC-015484.
* [Brandão et al.](https://arxiv.org/abs/1710.02581) develop fast quantum OR and quantum SDP algorithms. [Van Apeldoorn and Gilyén](https://arxiv.org/pdf/1804.05058), Sections 1.1–1.2, Lemmas 6–7 and 11, Corollary 16 and Theorem 17, give the precise output and sparse input conventions, search framework, sparse block encoding and comparison costs. The contribution here is to reduce the thermal term from fifth to fourth power in the accuracy parameter while keeping the fourth-power search term. No speedup is asserted when the latter already dominates.
* The recovery argument uses [Marriott and Watrous](https://arxiv.org/abs/cs/0506068) and the alternating-projections procedure of [Farhi et al.](https://arxiv.org/pdf/0912.3823), especially p. 8, with a single first measurement. The constant expected number of checks is established prior work. [Boyer et al.](https://arxiv.org/abs/quant-ph/9605034) give the randomized Grover calculation. For related polynomial and purification techniques see [Gilyén et al.](https://arxiv.org/abs/1806.01838) and [van Apeldoorn et al.](https://arxiv.org/pdf/1705.01843), Appendix B. The manuscript gives details of the filters and width because routing the purifications incurs gate costs.
* [Brandão, Dalzell, Gilyén and Vasconcelos](https://arxiv.org/pdf/2609.40302), p. 16, discuss a quantum analogue of their two-sided classical solver. The present solution keeps a one-sided multiplicative-weights procedure with accurate responses. Its trajectory guarantee follows by conditional error bounds, deterministic regret and a global restoration cutoff. It leaves open stronger goals such as obtaining an analogue of their particular stochastic feedback architecture.
* [Chen and Gilyén](https://arxiv.org/pdf/2603.16845), Theorem 1, reuse thermal samples to estimate a fixed collection of observables with simulation time linear in the number of observables up to logarithms. Here the search accesses constraints coherently and saves purifications across changing Hamiltonians. [Structured Goemans–Williamson relaxations](https://arxiv.org/abs/2510.08292) address special Pauli structure. No such promise is imposed here.

The proposed combination uses analytic interpolation on each completed dyadic interval, stores batches with sizes quadratic in interval length up to logarithms, and recovers them after binary tests using a recursively routed product projector. This supplies an end-to-end bound in the sparse oracle model with quantum-read classical-write memory. No independent optimality or priority claim is made. The construction requires long coherent circuits and has no hardware benchmark.

## Verification

The accompanying standard-library program was run with Python 3 on a single remote CPU core. It passed all checks.

* 384 adaptive qubit prefixes with changing Pauli directions and 192 merged outputs gave maximum Bloch-vector discrepancy $9.51\times10^{-15}$. The sum of squared retained interval lengths at creation was 36,672 in this run.
* 1,089 Grover averages and nine two-dimensional recovery calculations checked the success bounds and the unconditional recovery count.
* 486 scalar cosine-interpolation checks exercised the observable and thermal filters.
* Four noncommuting two-dimensional SDPs with 1,835 updates each passed the dual feasibility and objective checks.

Run `python3 verify.py` to reproduce the diagnostics. They exercise formulas at finite sizes. They do not simulate the full circuit or establish the theorem by experiment.

## AI assistance

OpenAI Codex (GPT-6) assisted with literature review, mathematical development, manuscript preparation and verification code. The proof and the reproducible diagnostics are provided for independent review.
