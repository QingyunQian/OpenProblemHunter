# PC-1648 · Mesh dependence and infrared scatter in a screened active nematic

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1648) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** At fixed length 111.36 the falling energy slope over q = 0.52–0.90 changes from −2.88 to −2.46 on the coarse grid to −4.98 to −4.53 at spacings 0.58 and 0.435. The three-bin infrared slopes scatter widely. A near-cubic law is not resolved.

Two seeds and both time blocks are given on the small box, with a separate refined sample at length 185.6. The exact mobility identity survives. No converged universal exponent or large-box limit has been established.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10030#issuecomment-8117322053) identified the short infrared fit and large falling-side mesh dependence.

## Reproduction

Run `python3 resolution.py 96 S SEED` for S = 3, 5, 6, 8 and SEED = 81, 227, and `python3 resolution.py 160 6 81`. The grid is round(base × S / 3). See [refined output](refined.txt). The following reproduces the earlier coarse grids and 144 control.

Run `python3 verify.py` with NumPy and SciPy. [Block slopes](trace/check.txt) give fitted bin counts, stress and energy.

## Sources

[Alert, Casademunt and Joanny](https://arxiv.org/abs/2104.02122), Sec. 4.3.1, [defect contributions](https://arxiv.org/abs/2411.18214).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10030#issuecomment-8117322053) · [Revised argument](proof.md)
