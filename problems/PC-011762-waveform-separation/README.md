# PC-11762 · A catalogue-level separation certificate for gravitational-wave microlensing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11762) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

A joint network test separates covered lensed and nuisance waveform families whenever the distance left after fitting exceeds both uncertainty radii and a two-quantile noise margin. Matched null catalogues supply a finite-sample family false-positive calibration including non-Gaussian artefacts.

These are model- and population-dependent conditions, not an empirical ET false alarm rate. If allowed signals coincide there is no uniform identification, even at high SNR.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem.

[ET science case](https://arxiv.org/abs/1912.02622), [eccentric mimics](https://arxiv.org/abs/2512.02943).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
