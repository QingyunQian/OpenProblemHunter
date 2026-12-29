# PC-15774 · A matched-redshift test of the local electron deficit in the Macquart relation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015774/) · [Solution](proof.md) · [Verifier](verify.py) · [Output](check.txt) · [Public research log](log.md)

In a common 0.023–0.71 redshift window the FRB conditional-mean scale is 69.99 ± 6.07 km/s/Mpc at fixed physical baryon density and diffuse fraction, versus 73.65, 69.08 and 68.14 for calibrated candles, rulers and clocks. The proposed 20% central electron deficit produces 3.29% excess at z = 0.3 but only 0.90% in the matched 111-burst slope after host projection. The offset is neither established nor excluded. Fitting an independent expansion profile strongly constrains a large outflow without identifying electron depth.

## Reproduction

Run `python3 -IB verify.py` with NumPy and SciPy from this directory. The included `stats.npz` stores derived normal matrices, projected distance quadratics, counts, and deletion and noise diagnostics. It contains no full light-curve or raw burst table. The script computes the profiles from these arrays. Compare [the output](check.txt).

For a raw reconstruction use the seven files listed below with the indicated names and run `python3 -IB verify.py --build` in a writable copy with Poppler pdftotext installed. The script checks every file against the SHA-256 values at its start, re-extracts the FRB table, checks the selection, rebuilds the compressed file and runs the same calculation. Source data retain their original terms.

| Local name | Original file |
|---|---|
| frbt.pdf | [FRB Table 4](https://arxiv.org/pdf/2610.15536) |
| pn.dat | [Pantheon+SH0ES measurements](https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat) |
| pn.cov | [Statistical and systematic covariance](https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/82af1443540fa9e046c317545c9b93cbbad573f8/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov) |
| bao.dat | [DESI DR2 combinations](https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt) |
| bao.cov | [DESI covariance](https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt) |
| cc.dat | [Clock data](https://raw.githubusercontent.com/brinckmann/montepython_public/3.6/data/cosmic_clocks/Hz_2016.dat) |

The radial integrals use 40-point Gaussian quadrature split at the edge for the compact terms. The Hubble and perturbation grids and the fixed nuisance weights are explicit in the script. This is a statistical analysis with observational systematics, not a certified numerical bound.

## Sources and scope

[Void proposal, Sec. 5.3](https://arxiv.org/pdf/2602.03928), [FRB data and baryon calibration](https://arxiv.org/pdf/2610.15536), [earlier 64-burst sample](https://arxiv.org/pdf/2410.01974), [prior FRB study](https://arxiv.org/pdf/2507.18946), [Pantheon+ data](https://github.com/PantheonPlusSH0ES/DataRelease), [DESI DR2](https://arxiv.org/abs/2503.14738), [chronometers](https://github.com/brinckmann/montepython_public/blob/3.6/data/cosmic_clocks/Hz_2016.dat).

This is a test with the specified diffuse fraction range, host and foreground alternatives and a triangular local profile. The uncertainties are conditional, and the candle and ruler calibrations are in tension. It gives a central velocity gradient and a profile for electron deficit. Converting to total matter depth requires additional assumptions about baryon bias and dynamics.

Text and original data CC BY 4.0. Code Apache-2.0.
