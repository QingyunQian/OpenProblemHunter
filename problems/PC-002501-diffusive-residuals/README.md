# Disentangling hydrodynamic diffusive tails from the intrinsic local equilibration time

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2501](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2501) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result (conditional)** — sharp resolution inequalities, window/order sensitivity bounds, and an onset bracket taking rigorous remainder radii $b_i$ as **given inputs**, together with derived remainder budgets for both a decoupled and a coupled **open Lindblad** (quantum Markov) model. Whether controlled hydrodynamic remainder bounds can be derived for a **closed unitary interacting quantum many-body system** (the core challenge of PC-2501) remains open and is not covered.

I give necessary and sufficient separation inequalities in a bounded-remainder model, quantify window and order sensitivity, and bracket the time at which hydrodynamics reaches a prescribed absolute accuracy (conditionally on given remainder radii $b_i$). Without remainder control the same asymptotic series does not identify the exponential attribution. Beyond the baseline decoupled two-species open Lindblad chain (where thermal resets act on an independent species), I explicitly define the equilibrium symmetrized correlator for open dynamics and derive a controlled remainder budget for a coupled single-conservation-law cross-SWAP open Lindblad chain where both the diffusive tail and the $\lambda = 2$ fast relaxation arise from the same jump operators; closed unitary interacting many-body Hamiltonians remain uncovered.

The identifiability result applies to equilibrium data given valid remainder radii $b_i$ independently of the generator. The worked examples are open Lindblad quantum Markov chains (one decoupled, one coupled). The method does not assume a universal single-exponential residual or infer omitted-order bounds from fit quality.

## Sources and relation to previous results

No earlier solution found for PC-2501. The resolution criterion concerns inference from a single correlation with uncertainty in hydrodynamic subtraction.

[Planckian dissipation](https://arxiv.org/abs/2107.07802), [diffusive fluctuation bound](https://arxiv.org/abs/2310.16948), [local equilibration time](https://arxiv.org/abs/2602.17638).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exact resolution test for exponential relaxation under diffusive tails. When extraction is possible, precise ambiguity and window sensitivity, and the relation to a tolerance-defined onset. The argument is analytic. Run `python3 check.py` (without `-O` so assertions are enabled) with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
