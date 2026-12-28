# PC-004384: Higher-Order Electroweak Uncertainty in the On-Peak Bhabha-Ratio Extraction of $\alpha(m_Z^2)$

Complete analytical QFT calculation and high-precision independent numerical verification for Physics Commons open problem **PC-004384** (`PC-4384`), posed in `arXiv:2501.05508` and restated as open in `arXiv:2609.18607`.

## Main Results

- **Exact $\mathcal{O}(\alpha)$ EW + QED calculation & cancellation anatomy:** Using exact on-shell SM self-energies, weak vertices, all 18 Bhabha / 9 dimuon box diagrams (validated to $\le 0.007\%$ against the published `ReneSANCe` polarized NLO EW benchmark `arXiv:2001.10755`), and $3.84 \times 10^7$ exact massive $2 \to 3$ real-photon events across 5 infrared-safe cuts ($\chi^2/\mathrm{dof} = 65.9/60 = 1.10$ slicing invariance between $\omega = 10^{-4}$ and $10^{-5}$), we quantify every cancelling and non-cancelling shift in $R_{e^-/e^+}(\theta)$ and $R_{e^-/\mu^-}(\theta)$ across all 20 Riembau bins ($\cos\theta \in [0, 0.99]$).
- **Non-cancelling higher-order QED & breakdown of $\gamma_t$–$Z_s$ orthogonality:** In the forward signal bins ($\cos\theta \in [0.80, 0.99]$), NLO QED shifts $R_{e^-/e^+}$ ($R_{e^-/\mu^-}$) by $+34.0\%$ ($+42.3\%$), Mellin-verified Skrzypek–Jadach NNLO YFS minus NLO ISR shifts the ratios by $-5.29\%$ to $-6.12\%$, light $e^+e^-$ pair radiation adds $+151\times 10^{-5}$, virtual QED $s$-$t$ phase interference (`QED_st`) peaks at $+12.05\%$ (Bin 16), non-IBA 1-loop weak corrections peak at $+465.1\times 10^{-5}$ ($R_{e^-/e^+}$) and $+623.3\times 10^{-5}$ ($R_{e^-/\mu^-}$), and running-vs-fixed $\Gamma_Z$ under ISR shifts $R_{e^-/e^+}$ ($R_{e^-/\mu^-}$) by $-404.8\times 10^{-5}$ ($-339.6\times 10^{-5}$) at Bin 20.
- **Self-Calibration Shielding Theorem & $R_{e^-/\mu^-}$ degeneracy:** Fitting $R_{e^-/\mu^-}$ alone suffers a $\rho = -0.999$ degeneracy with $\sin^2\theta_{\mathrm{eff}}^\ell$ ($\sigma_{\mathrm{stat}} = 9.29\times 10^{-5}$, requiring an external prior to reach $0.467\times 10^{-5}$) and a $-4.33\%$ bare-lepton $\ln(m_\mu/m_e)$ FSR mass log (eliminated by dressed cones $\delta_{\mathrm{rec}} = 0.05\;\mathrm{rad}$). Leaving $\sin^2\theta_{\mathrm{eff}}^\ell$ free in $R_{e^-/e^+}$ (`stat = 0.530e-5`) shields $\hat\alpha(m_Z^2)$ by **$2.5\times$–$4.6\times$** against $\gamma_t$–$Z_s$ QED/weak interference and beam-energy errors.
- **Correlated Euclidean-split HVP conversion & immunity to the $7\sigma$ Lattice-vs-$R(s)$ tension:** Because $Q^2 = -t \ge 41.58\;\mathrm{GeV}^2 \gg Q_0^2 = 9\;\mathrm{GeV}^2$ ($Q_{\mathrm{eff}}^2 = 262.5\;\mathrm{GeV}^2$), the low-$Q^2$ HVP cancels identically, suppressing the $+6\%$ $\rho$-peak tension by $>200\times$ ($|\delta\alpha/\alpha| \le 0.93\times 10^{-6}$). Full $20\times 20$ bin-to-bin covariance amplifies the HVP error by $1.35\times$–$1.52\times$ to $0.50\text{--}0.60\times 10^{-5}$ (PDG24/FLAG24) and $0.12\text{--}0.15\times 10^{-5}$ (FCC-ee $\delta\alpha_s = 10^{-4}$).
- **Theory uncertainty budget & roadmap to $\sim 10^{-5}$:** Unprofiled Stat+Theory+HVP uncertainty is $61.61\times 10^{-5}$ (`S1`, 2026 baseline), $7.29\times 10^{-5}$ (`S2`, FCC-ee Conservative), and $2.01\times 10^{-5}$ (`S3`, FCC-ee Aggressive) for $R_{e^-/e^+}$(free). A **shape-robust profiled GLS Joint fit** (allowing $+25\%$ angular tilt + $10\%$ bin floor across all 6 EW/QED modes) achieves $14.48\times 10^{-5}$ (`S1`), $2.31\times 10^{-5}$ (`S2`), and **$1.02\times 10^{-5}$ (`S3`; $0.83\times 10^{-5}$ under pure template profiling)** at optimal cutoff $c_{\max} = 0.99$ with $\delta\theta_{\min} \le 2\;\mu\mathrm{rad}$ and $\delta_{\mathrm{rec}} = 0.05\;\mathrm{rad}$.

## Contents

- `proof.md`: Complete analytical derivations, 20-bin cancellation anatomy, correlated HVP propagation, and theory uncertainty budgets.
- `verify_all.py`: Self-contained 7-suite independent verification script (`numpy`, `scipy`, `mpmath`, `sympy`).
- `verification_output.txt`: Verbatim execution log of `python3 verify_all.py`.
- `log.md`: Chronological research and verification log documenting intermediate catches and fixes.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory.
- `SHA256SUMS`: SHA-256 checksums for all tracked files.

## Reproducibility

```bash
python3 verify_all.py
```

Runs all 7 independent verification suites (Passarino–Veltman quadrature, SM UV/Ward checks, `ReneSANCe` Table 1 benchmark, $2\to 3$ Ward/CP/Berends–Kleiss + live fixed-seed MC replay, Mellin sum rule + 20-bin virtual/box/YFS computation, `AdlerPy` calibration + $20\times 20$ HVP covariance, and full Tera-$Z$ fit/budget/profiled-GLS verification) in under 2 minutes on standard multi-core Python (`numpy`, `scipy`, `mpmath`, `sympy`).
