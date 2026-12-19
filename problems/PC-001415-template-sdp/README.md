# Two-template fidelity SDP reducing to Forrelation (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1415](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1415) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** Evaluates the two-template common-fidelity SDP $\max\{t : X \succeq 0, \operatorname{tr} X = 1, \operatorname{tr}(PX), \operatorname{tr}(QX) \ge t\}$ for $P = |u\rangle\langle u|, Q = |v\rangle\langle v|$ via explicit Gibbs-state preparation $\rho = e^{\beta(P+Q)/2}/Z$ and constructs a query-separation instance using $u = f/\sqrt{N}, v = H^{\otimes n}g/\sqrt{N}$.

**Explicit scope & input-model caveats.** (1) The SDP optimum equals the elementary closed form $(1+|z|)/2$ of a single overlap $z = \langle u,v\rangle$, which equals the two-fold **Forrelation** quantity of **Aaronson and Ambainis (`arXiv:1411.5729`)**; therefore the query separation is a **direct corollary** of their theorem, and neither Gibbs-state preparation nor SDP structure contributes to the speedup. (2) The classical $\Omega(\sqrt{N}/\log N)$ lower bound holds because the classical solver receives the sign arrays $(f, g)$ rather than direct entries of the SDP input matrices ($v = H^{\otimes n}g/\sqrt{N}$ requires a Hadamard transform of $g$), unlike the standard matrix-entry/sparse-access and quantum-state/block-encoding input models in the SDP-solver literature. No practical motivation is claimed for this artificial promise family.

## Sources and relation to previous results

No earlier submission found on PC-1415. Builds directly on:
- S. Aaronson and A. Ambainis, *Forrelation: A problem that optimally separates quantum from classical computing*, [arXiv:1411.5729](https://arxiv.org/abs/1411.5729).
- [Quantum SDP-solver background](https://arxiv.org/abs/1609.05104).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result, stated explicitly that the speedup is a direct corollary of Forrelation (not Gibbs/SDP structure), clarified the input model vs. standard SDP-solver access models, and removed unsupported claims of practical motivation.

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
