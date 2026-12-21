# Do EFI pairs suffice for quantum-secure one-way puzzles in the plain model?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Can the existence of EFI pairs in the plain model be used to establish the existence of quantum-secure one-way puzzles with classical outputs? The requested result is a positive security implication. Both primitives below have uniform generators and the same security convention. There is no oracle, trusted setup, preshared state or advice to the generators.

Fix the standard uniform quantum circuit model with a fixed finite universal gate set. Let $n$ be a unary security parameter. Security is against every polynomial-size nonuniform quantum circuit family with an arbitrary polynomial-qubit advice state depending on $n$ but independent of the sampled challenge, coins and hidden bit. For each family, a negligible function is smaller than every inverse polynomial eventually.

**Hypothesis.** A uniform quantum polynomial-time generator on $(1^n,b)$ for $b\in\{0,1\}$ produces mixed states $\rho_{n,b}$ on the same polynomial number of qubits. Their trace distance $\|\rho_{n,0}-\rho_{n,1}\|_1/2$ is at least $1/p(n)$ for some polynomial $p$ for all large $n$. For every family just specified, the absolute difference of its acceptance probabilities on the two ensembles, given one challenge state and the same advice in either experiment, is negligible.

**Target.** A uniform quantum polynomial-time sampler on $1^n$ produces two polynomial-length classical strings $(X,K)$. A fixed, total, deterministic classical predicate $V(1^n,x,k)$ may take unbounded running time and uses no advice. Require
$$\Pr[V(1^n,X,K)=1]\ge1-\operatorname{negl}(n),\qquad
\Pr[V(1^n,X,A_n(X))=1]\le\operatorname{negl}_A(n)$$
for every family $A$ above with classical output. The second event tests any accepted answer. Both probabilities include the sampler randomness and the latter includes all measurements of the circuit. Reject malformed lengths.

The earlier secondary oracle question is withdrawn to keep one answer criterion. A statement confined to a relativized model does not decide the plain-model implication.

## Best known result

Khurana and Tomer (arXiv:2310.11526) obtain quantum commitments from one-way puzzles. The commitment characterization of Brakerski, Canetti and Qian (arXiv:2209.04101) places this in the direction from puzzles to EFI. The question asks for the converse. Mantri (arXiv:2609.11901) studies a separate oracle setting. The conjectural route in Conjecture 8.2 is a sufficient route in that setting and is not a criterion for a plain-model solution. We make no claim that a converse is ruled out in the plain model.

## Why it matters

A positive theorem would establish equivalence of existence under matching conventions. It would allow a quantum-state premise to support a primitive whose sampled data and verification inputs are classical. The question makes no further claim about sampling classes, classical simulation, meta-complexity, or protocols for demonstrating quantumness.

## How an answer can be checked

Give a mathematical security proof deriving the target from the hypothesis for every eligible EFI generator. Specify the sampler and predicate, any parameter changes, the resulting uniformity and the correctness and negligible-error quantifiers. An existence proof must still establish a uniform sampler and a single predicate. The security conclusion must retain quantum advice and must allow multiple valid answers. A guarantee restricted to classical circuits, a construction needing extra setup, or a theorem with oracle access alone falls outside this request.

## Sources

- Z. Brakerski, R. Canetti, and L. Qian, *On the computational hardness needed for quantum cryptography*, 14th Innovations in Theoretical Computer Science Conference (ITCS 2023), LIPIcs **251**, 24:1–24:21 (2023), https://doi.org/10.4230/LIPIcs.ITCS.2023.24, https://arxiv.org/abs/2209.04101.
- D. Khurana and K. Tomer, *Commitments from quantum one-wayness*, Proc. 56th Annual ACM Symposium on Theory of Computing (STOC 2024), pp. 968–978 (2024), https://doi.org/10.1145/3618260.3649654, https://arxiv.org/abs/2310.11526.
- A. Mantri, *EFI pairs without one-way puzzles: Oracle separations from communication complexity* (September 2026), https://arxiv.org/abs/2609.11901.

## Reproduction

Codex assisted with editorial revision and literature comparison. The small arithmetic illustration only distinguishes aggregate correctness from a unique-answer condition. The theoretical question has no numerical checker.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
