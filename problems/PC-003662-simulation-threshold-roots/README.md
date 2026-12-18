# Optimal visibility and postselection probability for projective simulation of POVMs

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3662) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give finite root-selection formulas for both thresholds in every given dimension and algebraic selectors for the tight measurements. The auxiliary-qubit branch test uses the support size plus the rank of the failure residual and needs at most d squared plus one mixture components. A missing-label argument also gives a strict obstruction in all dimensions at least three.

An exact algorithmic determination by real algebraic cells. The construction includes an attainment test with a sharp limiting family if necessary. I prove visibility attainment separately. No tractable cost, evaluated large CAD or closed elementary formula is claimed.

## Sources and relation to previous results

No earlier submission found for PC-3662. I use standard extremal reductions and dilation theory. The selectors address the unrestricted input, including auxiliary-qubit failure rank and the identification of sharp inputs.

[Pretty-good simulation](https://arxiv.org/abs/2501.09339), [nonprojectivity and SICs](https://arxiv.org/abs/2508.03652), [certification](https://arxiv.org/abs/2511.04446), [qubit implementation](https://www.nature.com/articles/s41534-022-00589-1).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Finite algebraic root formulas for universal visibility and one-qubit success thresholds. Both universal thresholds and tight-input selection as finite functions of integer dimension. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
