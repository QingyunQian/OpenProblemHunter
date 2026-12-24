# [PC-1944 · Dimensional interleaving conjecture for optical wave transformations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1944)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Smooth dimensional interleaving into one guided thickness profile in Maxwell theory

**Full solution.** Yes for finite channel transmission. A single smooth lossless uniaxial slab with a distributed coupling region sends a 4 by 2 product input into eight independent y modes of one guided z profile. The exact power-normalized transmission block can be a positive scalar times the eight-point Fourier matrix. No path is assigned to an input. Efficiency is strictly positive for the entire input subspace, with no claim of near-unit efficiency.

The construction uses a smooth real uniaxial dielectric. Efficiency means a strictly positive worst-case power in specified guided channels at one frequency. The proof includes the passage from infinitesimal coupling to exact scattering and finite-aperture stability.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy and SciPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

D. A. B. Miller, dimensional interleaving discussion in Roadmap on Nonlocality in Photonic Materials and Metamaterials, https://arxiv.org/abs/2503.00519.

Context on spatial channel counting, D. A. B. Miller, Why optics needs thickness, https://web.stanford.edu/group/dabmgroup/cgi-bin/dabm/wp-content/uploads/2023/01/J289.pdf.

Text and data CC BY 4.0. Code Apache-2.0.
