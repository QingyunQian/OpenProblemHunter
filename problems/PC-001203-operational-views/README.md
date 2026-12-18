# Partial result: Operational conditioning rules, stochastic side-filter transfer test, and nonsignalling memory encodings

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1203](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1203) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (Partial result):** Finite-protocol operational conditioning rules with an exact two-atom stochastic side-filter transfer test, a contextual-fraction comparison, and a concrete strictly nonsignalling, spectator-safe box-world memory encoding with a decoding left inverse. **Open gap:** Formalizing a general nested-view modal reasoning language (full syntax/semantics and a general inductive soundness/completeness proof) in arbitrary operational probabilistic theories remains open. Note also that the global subdistribution program $G$ in §3 is a reformulation of the contextual-fraction linear program (`arXiv:1705.07918`), and the isotropic PR threshold $G = \min(1, 2(1-v))$ is its known local fraction.

Access is specified by the protocol. The memory update is information preserving on its image. The argument separately tests supported assignments, extension of particular records, and existence of a common probability law.

## Sources and relation to previous results

No prior solution found for PC-1203. My #2948 concerns quantum cut dependence. The global subdistribution test reformulates the contextual-fraction program (`arXiv:1705.07918`), and $G = \min(1, 2(1-v))$ is the known local fraction of an isotropic PR box. Compared with the box-world memory update of **Vilasini, Nurgalieva, and del Rio (`arXiv:1904.06247`, Sec. 3.2 & Appendix C.1–C.2)**—which uses an output-wire CNOT wiring preserving bipartite PR correlations under two-wing updates—their explicit post-update table (`eq: PSMfin`, with unspecified $X \neq X'$ entries or super-gluing) signals from $S$ to $M$ when its uniform CNOT choice is filled in for $p \neq q$, whereas our linear encoding outputs a strictly nonsignalling box-world state for **every** input gbit $(p_0, p_1)$, preserves all spectator nonsignalling equalities linearly without super-gluing, and has a spectator-valid local left inverse.

[Multi-agent paradoxes beyond quantum theory](https://arxiv.org/abs/1904.06247), [augmented circuits](https://arxiv.org/abs/2209.09281), [logical contextuality](https://arxiv.org/abs/2502.03874) and [contextual fraction](https://arxiv.org/abs/1705.07918).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: operational conditioning rules for finite protocols, two-atom stochastic side-filter transfer test, and a nonsignalling spectator-safe box-world memory encoding with explicit comparison to `arXiv:1904.06247` (`arXiv:1705.07918` contextual-fraction reformulation acknowledged; full formal nested-view reasoning language and general soundness/completeness proof remain open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
