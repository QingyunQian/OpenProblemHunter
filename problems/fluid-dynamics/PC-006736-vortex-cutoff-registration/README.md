# PC-6736 · Two extreme-vortex scales from tail matching and a mixed-exponent cutoff

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006736/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The h = 0 cutoff pair does not describe the same finite-Reynolds-number vortex cores. A new registration of the published increment tails gives a relative inverse-width change near 2 across Taylor Reynolds numbers 140 to 1300. Gradient-tail markers give a relative rate change of 5.15–5.66. The single-exponent predictions are 3.05 and 9.29. A two-increment construction separates the strain-controlled width from the rotation time and gives a third, internal radius where the transverse local Reynolds number reaches one.

Run `python3 -B verify.py` with NumPy and SciPy, using [contours.csv](contours.csv). Optional regeneration with Poppler pdftocairo 24.02.0 and NumPy uses `python3 -B extract.py paper.pdf > reproduced.csv` with the first linked PDF. Its SHA-256 is checked by the extractor. The first ten rows are ratios to the last marker at 1300 for each of ten plotted stroke sequences. The remaining rows are horizontal coordinates at plotted log-density levels −7 to −11 for separations increasing by factors of two.

## Sources and scope

- [Buaria and Pumir, Figs. 2–4 and Eqs. (9), (12), (13), (19)](https://arxiv.org/pdf/2202.01364) supply the DNS curves, stress-vorticity scaling and local-Reynolds-number critique.
- [Buaria, Eqs. (8)–(11)](https://arxiv.org/pdf/2601.12528) develops a joint longitudinal–transverse multifractal formalism with a longitudinal cutoff.
- [Mukherjee and Mukherjee](https://arxiv.org/pdf/2607.26896) investigate the effect of filtering intense vorticity on multifractal spectra.

Text and data CC BY 4.0. Code Apache-2.0.
