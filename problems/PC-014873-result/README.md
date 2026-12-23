# PC-14873 · Nearest-level intensities via a gap-weighted window at critical bandwidth

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14873) · [Proof](proof.md) · [Work log](log.md) · [Checks](check.py)

For critical bandwidth the independent shift has standard deviation σ of order N^(−3/4). The shifted-out matrix K gives an exact Gaussian-weighted Voronoi identity. Clipped box averages for the original H have total variation error at most φ(1)(w/σ)²/3 at half-width w, with φ the standard normal density. At width comparable to σ it is the two incommensurate box averages for H at all rational scaled offsets that characterize locally uniform convergence. The proposed limiting intensity law is still open.

[Patrick Lopatto, Supersymmetric Analysis of a Random Band Matrix at Criticality, Volume II](https://hexagonmath.org/pdf/2611.00367v2), Lemmas 7.1 and 7.4, already gives positivity of the Neumann profile, the diagonal lower bound, and in the complex Hermitian case the inverse-variance shift, its independence, the bound σ⁻² ≤ N√(1+4W²) and the Gaussian translation estimate (7.10)–(7.11). We use that argument as input and include a derivation for notation. The additions here are the factor two in the real diagonal variances, a matching upper estimate on the diagonal profile, clipped-cell transfer with explicit error and the two-width uniqueness test.

## Reproduction

Run **python3 -IB check.py** in this directory with Python 3.10 or later. Only the standard library is used. The [expected output](example.log) records finite checks. The general result relies on the argument in the proof. Claim for expert review — partial result.

See  [arXiv 1807.03031](https://arxiv.org/abs/1807.03031) for context.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Prepared with Codex. Original text and data are available under CC BY 4.0 and code under Apache-2.0. Earlier sources keep their respective licenses.
