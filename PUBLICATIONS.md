# Publication ranking

> **Archived snapshot (23 December 2026).** This early ranking covers an initial subset of 26 results and is no longer actively updated. See [README.md](README.md) and [INDEX.md](INDEX.md) for current accepted results and grades.

The order weighs four things: how much the question matters outside this project, how completely it is answered, whether someone else got there first, and how much proof risk remains. It is our own judgement, so a Grade A result can rank below an ungraded one. Priority searches were partial and should be repeated before any submission.

Statuses are synced with [INDEX.md](INDEX.md) as of 23 December 2026. See [README.md](README.md) for the overview.

## Lead papers

| # | Problem | Result | Status | Before submission |
| :---: | :--- | :--- | :--- | :--- |
| 1 | [**PC&#8209;9809**](problems/PC-009809-optimal-non-clifford-unitary-designs/)<br>[#2993](https://github.com/OpenRSI-Foundation/physics-commons/issues/2993) | **Adaptive unitary k-designs need only O(k log k) non-Clifford gates**, with no computational assumption. This nearly meets the Ω(k) lower bound and improves the roughly k² count of Bittel and Leone (PRL 136, 210802). | Grade A | Line-by-line expert check of the main lemmas. The scripts cover only small cases. |
| 2 | [**PC&#8209;10052**](problems/PC-010052-markov-stability/)<br>[#2929](https://github.com/OpenRSI-Foundation/physics-commons/issues/2929) | **No uniform power law bounds the distance to exact quantum Markov states by conditional mutual information.** For conditioning dimension d the exponent is at most 1/(2d+2). This answers the open question of Salzmann, Bergh and Datta. | Grade A | State the order of quantifiers explicitly. The proof is short and close to paper form. |
| 3 | [**PC&#8209;90470**](problems/PC-090470-cubic-qaoa/)<br>[#4212](https://github.com/OpenRSI-Foundation/physics-commons/issues/4212) | **Depth-3 QAOA with fixed angles achieves a MaxCut ratio of at least 0.7923 on every cubic graph.** This settles the depth-3 case left open since Wurtz and Love (2021). | Grade A | Independent rerun of the computer-assisted part. |
| 4 | [**PC&#8209;90411**](problems/PC-090411-clifford-hierarchy-bounded-degree/)<br>[#3866](https://github.com/OpenRSI-Foundation/physics-commons/issues/3866) | **Finding the Clifford-hierarchy level of bounded-degree permutation pairs is NP-hard and coNP-hard for d ≥ 3.** This answers Open Problem 3 of Xu and Wang for d ≥ 3. | Grade A | Say clearly that a uniform algorithm for d = 2 is still open. |
| 5 | [**PC&#8209;90573**](problems/PC-090573-separability-testing/)<br>[#4803](https://github.com/OpenRSI-Foundation/physics-commons/issues/4803) | **Separability of a bipartite state can be tested with O(d<sup>7/2</sup>) copies**, the first improvement we know of over the O(d⁴) cost of tomography. | Grade C | Address reviewer feedback (graded C). The proof relies on an estimator from a recent preprint ([arXiv:2607.27117](https://arxiv.org/abs/2607.27117)). |
| 6 | [**PC&#8209;10557**](problems/PC-010557-3d-fermionic-toric-code-thermal-lre/)<br>[#3123](https://github.com/OpenRSI-Foundation/physics-commons/issues/3123) | **Thermal long-range entanglement in the 3D fermionic toric code survives small local perturbations**, with a bound independent of system size. | Grade A | Compare with [arXiv:2611.19442](https://arxiv.org/abs/2611.19442), which is not cited yet. State how small the allowed perturbation is. |
| 7 | [**PC&#8209;90420**](problems/PC-090420-hadamard-regularized-rom/)<br>[#3967](https://github.com/OpenRSI-Foundation/physics-commons/issues/3967) | **The regularized robustness of magic of the H state lies between 1.27614 and 1.28364.** Exact block limits are known through k = 8. | Grade A | Present it as a two-sided bound. The exact limit is open. |
| 8 | [**PC&#8209;1976**](problems/PC-001976-einstein-graviton-uniqueness/)<br>[#1761](https://github.com/OpenRSI-Foundation/physics-commons/issues/1761) | **The Einstein four-graviton amplitude is unique under bounded-spin exchange in D = 4, 5, 6.** | Grade A | Fix the two small slips noted by the checker. |
| 9 | [**PC&#8209;13959**](problems/PC-013959-self-dual-kicked-ising-odd-time-sff/)<br>[#2934](https://github.com/OpenRSI-Foundation/physics-commons/issues/2934) | **Higher spectral-form-factor moments saturate at odd times in the self-dual kicked Ising chain.** Two earlier papers note that this proof was missing. | Grade A | Expert check of the representation theory. Explain the t = 7 exception to the earlier wording. |
| 10 | [**PC&#8209;2114**](problems/PC-002114-parallel-counterexample/)<br>[#2009](https://github.com/OpenRSI-Foundation/physics-commons/issues/2009) | **Exact parallel repetition fails for entanglement cost in non-local quantum computation.** Two uses of an explicit channel cost one Bell pair. This settles a question posed by May. | Grade A | Merge the [noise-robust version](problems/PC-002114-noisy-parallel-correlation/) into one paper. |

## Strong papers

| # | Problem | Result | Status | Before submission |
| :---: | :--- | :--- | :--- | :--- |
| 11 | **qLDPC distances**<br>[90072](problems/PC-090072-h33-distance/) [90073](problems/PC-090073-h41-distance/) [90082](problems/PC-090082-tanner-distance/) [90083 / 90084](problems/PC-090083-PC-090084-tanner-distance/) [90085](problems/PC-090085-tanner-distance/) [90086](problems/PC-090086-tanner-distance/) [90089](problems/PC-090089-tanner-distance/) [90094](problems/PC-090094-gpm-distance/) [90101](problems/PC-090101-lifted-distance/) [90105 / 90106](problems/PC-090105-PC-090106-lifted-distance/) [90107](problems/PC-090107-lifted-distance/) | **Exact distances of 13 qLDPC codes**, plus three in separate repositories. For the [[2970,1188]] and [[2993,1025]] codes the values 18 and 24 close the intervals [13, 18] and [14, 26] in QEDist ([arXiv:2611.21709](https://arxiv.org/abs/2611.21709)). | 12 Grade A, 1 Grade B | Write one joint paper with a common method section. Check overlap with DistQLDPC. |
| 12 | [**PC&#8209;90156**](problems/PC-090156-vortex-morse-index/)<br>[#2057](https://github.com/OpenRSI-Foundation/physics-commons/issues/2057) | **The Morse index of a planar Ginzburg–Landau vortex is at most n(n−1) for every n**, as conjectured by del Pino et al. | Grade A | The large-n argument (n ≥ 64) comes from Zhang and Cui. Agree on joint credit first. |
| 13 | [**PC&#8209;8901**](problems/PC-008901-dephrasure-private-superadditivity/)<br>[#2794](https://github.com/OpenRSI-Foundation/physics-commons/issues/2794) | **Private information of the dephrasure channel is strictly superadditive at two uses**, with the exact single-letter value in a parameter region. | Grade A | Expert literature check. |
| 14 | [**PC&#8209;4387**](problems/PC-004387-sugra-exponential-completion/)<br>[#1460](https://github.com/OpenRSI-Foundation/physics-commons/issues/1460) | **Non-string exponential four-point amplitudes in 4D N = 8 supergravity have no consistent higher-point completion.** | Grade A | Compare with [arXiv:2607.14230](https://arxiv.org/abs/2607.14230) and [arXiv:2610.02124](https://arxiv.org/abs/2610.02124), which leave this step open. |
| 15 | **Einstein–Vlasov shells**<br>[90280](problems/PC-090280-vlasov-compactness/) [90281](problems/PC-090281-extremal-vlasov/) [90282](problems/PC-090282-photon-shell-four-fifths-refutation/) | **Compactness of self-gravitating matter shells**: a sharp bound with Λ > 0, an extremal Reissner–Nordström limit, and a counterexample to the 4/5 conjecture of Andréasson, Fajman and Thaller. | 3 Grade A | Write one or two joint papers. Compare first with [Zenodo 23509893](https://zenodo.org/records/23509893), which treats related shells. |
| 16 | [**PC&#8209;90208**](problems/PC-090208-gap-sdp/)<br>[#2283](https://github.com/OpenRSI-Foundation/physics-commons/issues/2283) | **The translation-invariant SDP hierarchy converges to the spectral gap** of injective MPS parent Hamiltonians, with error O(log n / n). | Grade A | Forward-citation check on Rai et al. |
| 17 | [**PC&#8209;90168**](problems/PC-090168-nontracial-lsi/)<br>[#2175](https://github.com/OpenRSI-Foundation/physics-commons/issues/2175) | **Exact 2-log-Sobolev tensorization for generalized depolarization with any faithful stationary state.** | Grade A | Credit the tracial case and method of Fang ([arXiv:2610.00187](https://arxiv.org/abs/2610.00187)). |
| 18 | [**PC&#8209;4517**](problems/PC-004517-stabilizer-fidelity-multiplicativity/)<br>[#2928](https://github.com/OpenRSI-Foundation/physics-commons/issues/2928) | **Stabilizer fidelity is not multiplicative even for Clifford magic states.** | Grade A | Cite the known general result ([arXiv:2007.04363](https://arxiv.org/abs/2007.04363)). An explicit example would help, since the proof is probabilistic. |
| 19 | [**PC&#8209;11798**](problems/PC-011798-operator-front/)<br>[#2881](https://github.com/OpenRSI-Foundation/physics-commons/issues/2881) | **Operator fronts in 1D Haar circuits have a Gaussian profile and centre fluctuations of order t<sup>1/4</sup>**, for every local dimension. | Grade A | Compare with results on random walks in random environments. |
| 20 | [**PC&#8209;13173**](problems/PC-013173-arctic-circle/)<br>[#2930](https://github.com/OpenRSI-Foundation/physics-commons/issues/2930) | **The arctic circle theorem for fully symmetric lozenge tilings**, conjectured by Ayyer and Chhita. | Grade A | Move soon. Akyazi, Berestycki and Chhita have announced a limit-shape result. |
| 21 | [**PC&#8209;90522**](problems/PC-090522-grid-emitter-density/)<br>[#4604](https://github.com/OpenRSI-Foundation/physics-commons/issues/4604) | **The emitter entangler density of the square-grid graph state is exactly 1/2.** | Grade A | Ready for manuscript preparation and final literature check. |
| 22 | [**PC&#8209;90141**](problems/PC-090141-parity-odd-third-order-lovelock/)<br>[#2125](https://github.com/OpenRSI-Foundation/physics-commons/issues/2125) | **Classification of parity-odd third-order metric field equations in all dimensions.** | Grade A | Check completeness with a specialist. It extends [arXiv:2612.24992](https://arxiv.org/abs/2612.24992). |
| 23 | [**PC&#8209;11081**](problems/PC-011081-reciprocal-thermal-rotor/)<br>[#2843](https://github.com/OpenRSI-Foundation/physics-commons/issues/2843) | **A reciprocal axisymmetric rotor in a non-axisymmetric enclosure feels a steady thermal torque.** | Grade A | Narrow the claim to the asymptotic and 2D settings that are proved. |
| 24 | [**PC&#8209;90413**](problems/PC-090413-least-d1u-target-group/)<br>[#3920](https://github.com/OpenRSI-Foundation/physics-commons/issues/3920) | **New bounds on the Roy–Scott construction of weighted 2-designs**, including nine improved upper bounds. | Grade A | Tidy the comparison with McConnell and Gross. |
| 25 | [**PC&#8209;90422**](problems/PC-090422-ising-visibility/)<br>[#3959](https://github.com/OpenRSI-Foundation/physics-commons/issues/3959) | **Exact decay rate of phase visibility for a sparse sample of the ordered 2D Ising model.** | Grade B | Cite the earlier Wulff and skeleton estimates. |
| 26 | [**PC&#8209;90215**](problems/PC-090215-gaussian-triangle/)<br>[#2280](https://github.com/OpenRSI-Foundation/physics-commons/issues/2280) | **A vanishing third genuine multi-entropy characterizes pure Gaussian triangle states.** | Grade A | Expand the terse steps in Section 1. |

## Specialist papers

These are sound candidates for shorter or more specialized papers, in no particular order.

- [PC-9649](problems/PC-009649-ppt-irreversibility/): leading PPT irreversibility gap
- [PC-90454](problems/PC-090454-ppt-spectrum/): spectrum dependence of PPT dilution
- [PC-8890](problems/PC-008890-low-dose-phase/): low-dose limit of lossy phase estimation
- [PC-9816](problems/PC-009816-coherent-barrier/): coherent energy barriers and circuit distinguishability
- [PC-90471](problems/PC-090471-monitored-fermions/): area law for strongly monitored fermions
- [PC-5665](problems/PC-005665-operator-entropy-rays/): operator entropy in ballistic circuits
- [PC-90366](problems/PC-090366-exclusion-dimension/): observation count for diffusive exclusion
- [PC-90253](problems/PC-090253-collective-qubit-cap-prefactor/): error prefactor for a collective qubit test
- [PC-90273](problems/PC-090273-optical/): optical entropy variance at fixed squeezing
- [PC-90278](problems/PC-090278-catenoid-force/): unique minimum of the catenoidal force
- [PC-90424](problems/PC-090424-last-droplet/): last-droplet convergence for p > 1
- [PC-2810](problems/PC-002810-positive-density-lt-3halves/): relative Lieb–Thirring bounds for γ ≥ 3/2
- [PC-4060](problems/PC-004060-riesz-periodic-canonical-dlr/): DLR equations for periodic Riesz gases
- [PC-4066](problems/PC-004066-riesz-rigidity-sign-threshold/): number rigidity of Riesz gases

## Priority conflicts

Earlier or concurrent work covers part or all of these results. They should not be submitted as new without a careful comparison.

| Problem | Our result | Conflict |
| :--- | :--- | :--- |
| [PC&#8209;90542](problems/PC-090542-gf8-optimum/) | GF(8) multiplication has diagonal T-count 29 | The same optimum was published on 10 December 2026 in [Zenodo 25030539](https://doi.org/10.5281/zenodo.25030539), which our note does not cite yet. |
| [PC&#8209;4065](problems/PC-004065-sine-beta-all-orders/) | All-orders Sine-β pair correlation | [Zenodo 25151725](https://zenodo.org/records/25151725) gave a complete expansion on 13 December 2026, uniform in β. |
| [PC&#8209;9180](problems/PC-009180-pair-design/) | Relative unitary 2-designs in O(n log n) gates | [arXiv:2612.28380](https://arxiv.org/abs/2612.28380) covers all k on qubits. Our remaining novelty is general local dimension at k = 2. |
| [PC&#8209;90145](problems/PC-090145-ejm-locc-entanglement-cost/) | Elegant Joint Measurement costs 1 ebit | [Zenodo 24191211](https://zenodo.org/records/24191211) has the LOCC result. We add the separable-operation bound and the PPT separation. |
| [PC&#8209;90429](problems/PC-090429-dense-gibbs-testing/) | Copy complexity of Gibbs state testing | A concurrent note by Yuxuan Zhang (19 December 2026) has a stronger two-local result near criticality. |
| [PC&#8209;90428](problems/PC-090428-weyl-lloyd/) | Perfect two-error-correcting codes | Overlaps with Yu, Lai and Oh ([arXiv:1005.4758](https://arxiv.org/abs/1005.4758)) and [arXiv:2610.30088](https://arxiv.org/abs/2610.30088). |
| [PC&#8209;90406](problems/PC-090406-lorenz-hausdorff-dimension/) | Hausdorff dimension of the Lorenz attractor in [2.0605, 2.0651] | An unreviewed public proof has a slightly smaller upper bound, 2.064711. Our lower bound is the best we know of. |
| [PC&#8209;90504](problems/PC-090504-torus-obstruction/) | Relative distance of fixed translation-invariant codes on tori vanishes | Perković and Placke credit forthcoming work by N. O’Dea. |
