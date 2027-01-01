# Research session excerpts for PC-7284

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

Built a common word test for two physical feedback architectures and checked it with an explicit plant whose open noise commutant is scalar.

## Earlier working manuscript

## Finite feedback synthesis
Specify finite feedback networks and a finite record controller. For each closed loop use the full quantum stochastic flow, test independence by displacement and span closure, and test output visibility with the tilted characteristic generator. Compare direct homodyne cancellation with a coherent cascade and give criteria in several ports.

## Recorded events in the coordinating session

**2027-01-01 03:46:37 UTC** · Problem and sources

    Read PC-007284 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/364.json. Decoupling criteria and feedback realizability in nonlinear Markovian quantum systems

**2027-01-01 03:46:38 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-7284 and PC-007284. Search hits by issue number: 7461, 10778, 11573.

**2027-01-01 03:47:35 UTC** · Literature and priority check

    nonlinear quantum Markovian coherent measurement based control decoupling QND realizability DFS | Sources requested https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevX.4.041029/fulltext https://arxiv.org/abs/0705.1372 https://borowiecki.dev/pdf/2610.30616 | Document searches

**2027-01-01 04:09:59 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 04:13:31 UTC** · Manuscript review

    Checked the order of the series product, the real displacement sign, nonzero cross-port response before wiring, cancellation of both plant Hamiltonian terms, and the distinction between a tensor algebra and a subspace.

## Revision · 2027-01-01 06:05:31 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17775#issuecomment-8273405041)

Allowed nonunital matrix-unit embeddings, proved the strict operator criterion on a corner, and fixed a single statistical visibility test including the direct-sum counterexample. Clarified prior controller-free wiring and finite hardware scope.

Existential criteria for finite-level plants with specified instantaneous homodyne gains or fixed finite coherent network and controller dimension. The unrestricted controller problem and nonlinear bosonic plants, including Kerr cavities, are open.
