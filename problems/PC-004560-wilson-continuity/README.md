# Long-distance effective field theory for the triangular-dipyramid fracton phase

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4560](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4560) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

The elementary column identity makes a translation-continuous unitary limit of the sharp Wilson lines both an involution and a cube root of identity. This destroys the mixed algebra even on a fixed anomalous subsequence. I give a finite norm obstruction and the contrasting binary row ranks.

The assumptions on operator convergence and line labels are explicit. Discontinuous labels or nonunitary distributional limits are not excluded.

## Sources and relation to previous results

No earlier issue found. The lattice algebra is from the model paper. The contribution is a local coalescence obstruction independent of finite limiting dimension or comparison of distinct sequences.

[Triangular dipyramid model](https://arxiv.org/abs/2406.19275), [fractal symmetries](https://arxiv.org/abs/2112.14717), [twisted continuum comparison](https://arxiv.org/abs/2506.10819).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A coalescing Wilson-line obstruction even along anomalous size sequences. The requested obstruction option with specified continuum operator assumptions. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
