# Partial result: Single-cut loss index and converse calibration on a fixed chiral dissipative walk class

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2239](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2239) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (Partial result):** On a **fixed chiral input/drain block class** $`H = \begin{pmatrix} 0 & A^\dagger \\ A & -i\gamma I \end{pmatrix}`$ with uniform drain rate $`2\gamma > 0`$ and singular-value margin $`\|A^{-1}\|^{-1} > \gamma/2`$, the signed integrated crossing count $`\sum_{ij}(p_i - p_j) W_{ij}`$ at **any single spatial cut** $`P`$ equals the Fredholm index $`-\mathrm{ind}(PUP|_{P\mathcal H})`$. Conversely, among bounded linear crossing counters supported on transitions across the cut, only scalar multiples $`C(p_i - p_j)`$ are locally constant throughout this class.

**Scope & open gap:** `PC-2239` asks for general conditions and obstructions across arbitrary non-Hermitian topological invariants, whereas these theorems treat one fixed chiral block structure with uniform drain loss and bounded linear crossing counters. The general question across arbitrary non-Hermitian classes and observables remains **open**.

The protocol sums independently launched input modes, taking remote boundaries away before long observation times, and the converse follows already in a flat trivial phase. Note also that our proofs are formulated for this fixed chiral block structure with $`\|A^{-1}\|^{-1} > \gamma/2`$; whether analogous single-cut quantized observables persist outside this block class or without this margin is not settled here.

## Sources and relation to previous results

No previous solution found for this card. Relative to **Rakovszky, Asbóth, and Alberti (`arXiv:1611.09670`, Eqs. (10)–(12))**—whose loss-displacement winding formula averages site displacements over all launch unit cells in the system ($`\langle\!\langle\Delta x\rangle\!\rangle = \frac{1}{NL}\sum_{x,a}\langle\Delta x\rangle_{(x,a)}`$)—summing displacements over a launch window equals summing crossing counts over cuts, so our identity is a **per-cut, no-spatial-average, no-disorder-average refinement** of their site-averaged result, analogous to the single-cut **GNVW flow index (`arXiv:0910.3675`)** for unitary quantum walks, complemented by our converse calibration theorem classifying all locally invariant linear crossing weights.

[Rudner and Levitov](https://arxiv.org/abs/0807.2048), [Rakovszky, Asbóth and Alberti (`arXiv:1611.09670`, Eqs. 10–12)](https://arxiv.org/abs/1611.09670), [index theory of quantum walks (`arXiv:0910.3675`)](https://arxiv.org/abs/0910.3675) and [Exceptional Topology of Non-Hermitian Systems](https://arxiv.org/abs/1912.10048).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: single-cut loss crossing index (per-cut refinement of `arXiv:1611.09670` Eqs. 10–12, paralleling the GNVW index `arXiv:0910.3675`) and converse linear crossing calibration on a fixed chiral input/drain block class (`general non-Hermitian topological classes remain open`). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
