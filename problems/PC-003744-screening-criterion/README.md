# Relationship between the QCD moat regime and complex-phase spatial modulations near the critical endpoint

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3744](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3744) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The contribution of this submission is the contour-sheet / visible-pole criterion distinguishing a real-momentum moat from leading visible screening singularities, together with explicit separation examples in one CK-symmetric coupled effective family (including a moat with nonoscillatory leading screening, and oscillatory leading screening without a moat).

The positive-stiffness endpoint form ($z = -r/Z_* + o(r)$, nonoscillatory leading decay) is the standard Ornstein–Zernike behavior near a critical point, and the vanishing-stiffness quadratic family (stiffness $\propto \sqrt{rC}$, lengths $\propto (C/r)^{1/4}$, disorder line $d = 1$) is the known Gaussian (Landau) theory near a Lifshitz point (Hornreich, Luban, and Shtrikman, *PRL* 35, 1678 (1975); Diehl, `arXiv:cond-mat/0205284`); both are recalled as known background. The expansion around a moat giving damped oscillations is also prior work. Establishing the conditions for the actual QCD chiral, density and Polyakov-loop channel requires its momentum-dependent correlators.

## Sources and relation to previous results

No earlier issue found. I combine channel visibility and competing singularities with a common mixed family reaching a homogeneous critical endpoint.

- R. M. Hornreich, M. Luban, and S. Shtrikman, *Phys. Rev. Lett.* 35, 1678–1681 (1975), https://doi.org/10.1103/PhysRevLett.35.1678 (Lifshitz-point Gaussian theory background).
- H. W. Diehl, *Critical Behavior at M-Axial Lifshitz Points*, *Acta Phys. Slovaca* 52 (4), 271–283 (2002), https://arxiv.org/abs/cond-mat/0205284.
- [QCD moat](https://arxiv.org/abs/2412.15949), [correlations](https://arxiv.org/abs/2609.32563), [CK disorder lines](https://doi.org/10.1103/PhysRevD.91.054004).

[Dissecting the moat regime at low energies II, Sec. III, Eqs. (23)–(26)](https://arxiv.org/abs/2609.32563).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
