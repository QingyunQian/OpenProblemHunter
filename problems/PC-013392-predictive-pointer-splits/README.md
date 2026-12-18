# Partial result: Sufficient predictive-copying certificates for given candidate tensor factorizations

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13392](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13392) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (Partial result):** We give **sufficient conditions** certifying a given candidate tensor split $(V_k, Z^a, \varphi_t, w, \text{packet count}, \text{reader banks})$ against a fixed Hamiltonian $H$ and initial state $\psi$ via counterfactual propagation into redundantly written reader banks. The accumulated operator defects $\delta_k = \epsilon_0 + \sum_{l\le k} d_l$ quantitatively control branch probabilities, widths, sequential logs, and exclusion of incompatible pointer effects, illustrated on a hand-built zero-defect cyclic permutation circuit ($M=4, N=2$), while an appended pure stationary register fails the separated-weight and motion requirements.

**Open gaps (`PC-13392`):**
1. **Determining splits and ranking canonically from $(H, \psi)$ alone:** Here the macroscopic observables $Z^a$, classical flow family $\varphi_t$, width/resolution $w$, packet count, reader banks, and defect-tie-breaking rule are supplied as external operational inputs rather than fixed canonically by $(H, \psi)$ alone.
2. **Residual ambiguity beyond symmetries of $(H, \psi)$:** Symmetries of $(H, \psi)$ map a valid certificate to an equally scoring one, **but do not exhaust all equivalent factorizations**—indeed, in our own $M=4, N=2$ example, **some** basis permutations fixing the 12-dimensional reachable subspace pointwise (such as the explicit transposition $P = (z_1 \leftrightarrow z_2)$ verified in `check.py`) fail to commute with the step unitary yet still yield equally scoring zero-defect splits that are not symmetries of $H$ (whereas other reachable-fixing permutations, acting as the step on a disjoint unreachable cycle, do commute). `check.py` also directly verifies rejection of an appended decoupled stationary register.

The outputs are certified candidate splits at the supplied operational scales without assuming uniqueness.

## Sources and relation to previous results

No prior solution found for PC-13392. My #2985 tests a history family given a physical division. Here the tensor factorization varies, and the certificate constrains counterfactual input subspaces and successive copy operations.

[Mad-Dog Everettianism](https://arxiv.org/abs/1801.08132), [Quantum Mereology](https://arxiv.org/abs/2005.12938) and [A Search for Classical Subsystems in Quantum Worlds](https://arxiv.org/abs/2403.10895) for the factorization and persistence questions.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: sufficient predictive-copying certificates for given candidate tensor factorizations and operational inputs (`how (H, psi) alone fixes Z^a, flows, resolution, packet/bank structure, and a canonical ranking rule—as well as non-symmetry residual equivalence—remain open`). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks on the $M=4, N=2$ zero-defect permutation example. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
