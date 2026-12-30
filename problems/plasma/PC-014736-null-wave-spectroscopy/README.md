# PC-14736 · Which signatures of an oscillating null survive optically thin projection? (Partial Result)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014736/) · [Partial result proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Research log](log.md)

**Claim:** `partial result`. A height-resolved forward calculation from the published spine cuts of Schiavo et al. (Fig. 8) separates the near-null trapped \(P/2\) cavity oscillation near \(|z|\lesssim 0.5\text{–}0.65\) (flat-response median 6.2% at \(P/2\) vs 1.4% at \(P\)) from the outgoing period-\(P\) slow magnetoacoustic wave leaving the null above \(z=0.65\) (at \(z=0.70\text{–}1.00,\ t\ge 14\), flat-response median 7.3% at \(P\) with coherent outward slow speed \(0.083\approx c_s\) vs 3.3% at \(P/2\), with \(P/2\le 0.04\) across start times). Exact symmetry of the initial-value problem forces Doppler nulls for all \(xz\)-plane views along the projected \(y\) slit and opposite centroid signs across diametrically opposite pixels at all angles. Formal causal and energy-budget passivity tests are stated, while remaining a partial result because the non-uniqueness construction assumes an idealized isometric converter, no explicit incoming MHD wave simulation is shown to match these patterns, and the discrimination tests are not quantitatively evaluated on the 3D null datacube.

Run `python3 -B verify.py` using Python 3, NumPy and Poppler's `pdfimages`.

## Sources and scope

* Schiavo et al., setup and wave proxies (`https://arxiv.org/html/2601.21520v1`) and numerical source, Fig. 8 on PDF page 8 (`https://arxiv.org/pdf/2601.21520`). The script verifies the PDF SHA-256 hash. For offline use set `WAVE_DATA_DIR` to a directory containing that PDF as `wavecor.pdf`.
* Kumar et al., observed conversion (`https://arxiv.org/abs/2403.02250`) and oscillatory reconnection at a bright point (`https://arxiv.org/abs/2505.13859`). The predicted amplitudes are for the simulation and explicit response templates, not fitted solar event amplitudes.

Text and data CC BY 4.0. Code Apache-2.0.
