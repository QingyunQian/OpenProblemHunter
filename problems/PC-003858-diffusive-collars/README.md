# Joint thermal and spectral stability of a two-dimensional quantum memory

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3858](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3858) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

Consider the unperturbed toric code with unit hopping everywhere and ordinary pair rates in the bulk. In collars of width O(L^(3/4)) multiply both pair rates by λ_L. Even strictly positive λ_L = L^(−13/4) permits a storage time of order L^(3/2)/log L with vanishing infidelity. The static band stability statement is separate.

The proof permits all three frequencies on every edge but no size-independent positive floor on the collar pair rate. The extensive bulk thermalizes in defect density. Neither generic static perturbations of the thermal dynamics nor a homogeneous bath are covered. This does not settle criterion (iii) in the source.

## Sources and relation to previous results

No earlier solution found. A companion analysis studies a single recurrent source. Here the additional result is protection with extensive nucleation and the ordinary bath on an asymptotically full fraction of the sample.

[Local topological order](https://arxiv.org/abs/1209.5750), [Davies gap](https://arxiv.org/abs/2107.01628), [spectral stability](https://arxiv.org/abs/1001.0344).

[Landon-Cardinal et al., criteria and proposals](https://arxiv.org/abs/1501.04112) · [Companion source and passage comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/3145).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
