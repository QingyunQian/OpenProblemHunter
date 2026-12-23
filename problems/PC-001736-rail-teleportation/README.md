# A fixed-depth-per-level erasure construction under ideal heralding (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1736](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1736) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result (under ideal instantaneous heralding).** Constructs a concatenated Steane teleportation circuit on dual-rail encoded wires obeying a cubic failure recursion $`p_{j+1} \le \binom{M}{3} p_j^3`$ and positive threshold $`p < \binom{M}{3}^{-1/2}`$ under **ideal, instantaneous, zero-miss total-number checks** at every slot boundary.

**Explicit limitations.** (1) The proof relies critically on zero missed flags: because resource copies are prepared by a non-fault-tolerant encoder and rejected only on flags, any nonzero missed-flag rate breaks the cubic recursion. Modeling finite-duration checks with damping, missed flags, and false flags—as in the erasure-qubit framework of **Kubica et al. (*Phys. Rev. X* **13**, 041022 (2023), `arXiv:2208.05461`, Sec. II.3)**—and proving a surviving threshold with verified resources remains open. (2) No advantage over generic single-rail fault-tolerant schemes is claimed: the comparator simply withholds erasure flags from the same dual-rail Steane circuit (restating distance-3 erasure vs. error correction under matched padded budgets).

## Sources and relation to previous results

No earlier submission found on PC-1736. Builds on:
- A. Kubica, A. Haim, Y. Vaknin, F. Brandão, and A. Retzker, *Erasure qubits: Overcoming the $`T_1`$ limit in superconducting circuits*, Phys. Rev. X **13**, 041022 (2023), [arXiv:2208.05461](https://arxiv.org/abs/2208.05461), Sec. II.3.
- [Steane / concatenated FT background](https://arxiv.org/abs/quant-ph/0504218).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result restricted to ideal instantaneous heralding, cited Kubica et al. (`arXiv:2208.05461`, Sec. II.3), and removed claims of advantage over generic single-rail FT schemes.

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
