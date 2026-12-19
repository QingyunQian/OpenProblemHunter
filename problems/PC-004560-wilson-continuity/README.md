# Long-distance effective field theory for the triangular-dipyramid fracton phase

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4560](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4560) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

On L = 2ⁿ−1 each pair of different row lines has a separating membrane. Retaining their trace correlations for every sharp continuum position requires a nonseparable cyclic representation. The obstruction also holds under uniform Gram-entry error strictly below 1/2.

The additional theorem removes the trace assumption. Anchored membranes isolate each sharp line in the strong operator topology, even with a uniform commutator gap. A separable ground sector cannot carry the resulting uncountable family. I give a nonseparable realization of the selected row algebra and a norm bound for smeared commutators. Neither is a construction of the full field theory.

The first proof assumes a continuous coalescing unitary limit. The added argument permits discontinuous, position-dependent line labels but asks for all sharp positions and the ground-trace data in one state. It does not exclude nonseparable or smeared limits. The column relation is numbered (34) in HTML and (4.2) in the PDF, where it is illustrated in Fig. 7.

## Sources and relation to previous results

No earlier issue found. The lattice algebra is from the model paper. The contribution is a local coalescence obstruction independent of finite limiting dimension or comparison of distinct sequences.

[Triangular dipyramid model](https://arxiv.org/abs/2406.19275), [fractal symmetries](https://arxiv.org/abs/2112.14717), [twisted continuum comparison](https://arxiv.org/abs/2506.10819).

[Column identity, HTML Eq. (34)](https://arxiv.org/html/2406.19275v2), [PDF p. 14, Eq. (4.2)](https://arxiv.org/pdf/2406.19275v2#page=14) and [Seiberg and Shao on exotic symmetries](https://arxiv.org/abs/2004.00015).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
