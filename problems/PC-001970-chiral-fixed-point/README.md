# PC-1970 · A controlled chiral ultraviolet fixed point with a fundamental Higgs and two running gauge factors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1970) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

An SU(N) × SU(M) theory with a Weyl bifundamental, two anomaly-cancelling sets of antifundamentals and an auxiliary vectorlike block admits a perturbatively controlled interacting ultraviolet fixed point. A fundamental Higgs has a nonzero Yukawa to chiral matter. All four quartic equations including the portal are imposed, the potential has a strict stability margin, and a nonconstant trajectory with both gauge couplings running approaches the fixed point in the UV.

Semi-simple gauge group with additional vectorlike matter. The small parameter is 1/k along an integer rank sequence. The result is perturbative at sufficiently large ranks, with no claim of nonperturbative convergence, a simple-group example or a specified infrared completion.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for PC-1970. The semi-simple Dirac and single-node chiral precedents are compared in the proof.

[Gauge and scalar beta functions](https://arxiv.org/abs/hep-ph/0211440), [Higgs motivation and coefficients](https://arxiv.org/abs/1701.01453), [matrix screening](https://arxiv.org/abs/1406.2337), [semi-simple models](https://arxiv.org/abs/1707.04217), [chiral models](https://arxiv.org/abs/1610.03130), [Safe Pati–Salam](https://arxiv.org/abs/1807.03669).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.

### Independent numerical checks

The leading-order check.py is self-contained. The additional checks are optional.

- explore.py reproduces the initial rational screening and tuning calculation.
- finite.py reconstructs the finite-rank beta functions, solves for their zeros and measures the departure from the saddle. It uses NumPy and SciPy.
- tensor.py constructs Weyl matrices on the real scalar components for small test ranks. It compares the Yukawa contractions and gauge traces as well as the scalar mass supertrace with the finite-rank equations, away from the fixed point. It uses NumPy.

Run each with python3 -O. Recorded runs used NumPy 2.4.3 and SciPy 1.17.1 on a single CPU thread. The files with suffix .txt contain the corresponding results. See also [development runs](trace/development.jsonl). Tiny ranks in the tensor test check index contractions, without claiming a fixed point or completeness of flavour symmetries at those ranks.
