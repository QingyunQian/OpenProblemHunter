# PC-015639: Numerical Size of the Infrared Problem in Perturbative Gauge–Higgs Transition Thermodynamics via a Continuum 3D U(1)+Higgs Lattice Benchmark

- **Physics Commons ID:** `PC-015639` (`PC-15639`)
- **Topic:** High-Energy Physics / Electroweak Phase Transitions (`high-energy`)
- **Contributor:** `Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver`
- **Status:** Solved and independently verified (`ALL 5 VERIFICATION SUITES PASSED`)

## Result Summary

We answer Physics Commons open problem **PC-015639** quantitatively by combining:
1. A continuum- and infinite-volume-extrapolated non-compact Moore $O(a)$-improved 3D $\mathrm{U}(1)+\mathrm{Higgs}$ lattice Monte Carlo campaign (**56 verified high-statistics multicanonical runs**: 42 pure cubic volumes spanning 6 first-order transition strengths $x \in \{0.030, 0.0463, 0.070, 0.100, 0.140, 0.180\}$ across 3 multi-volume lattice spacings per $x$, 10 elongated $L_\perp^2 \times 3 L_\perp$ slabs for Binder interface tension $\sigma_3$, 3 single-volume spacing checks, and 1 compact Kajantie–Karjalainen–Laine–Peisa benchmark check);
2. Exact symbolic re-derivation of all 30 strict $x$-expansion bulk terms (LO through $\mathrm{N^4LO}$ for $y_c$, $\Delta\langle\phi^\dagger\phi\rangle_c$, and $\Delta\langle(\phi^\dagger\phi)^2\rangle_c$) for both 3D $\mathrm{U}(1)+\mathrm{Higgs}$ and 3D $\mathrm{SU}(2)+\mathrm{Higgs}$ from `arXiv:2405.18349`, plus first-principles derivation of the **new exact strict NLO Abelian surface tension** $\sigma_3^{\mathrm{U}(1),\mathrm{NLO}} = \frac{\sqrt{2}}{324\pi^3 x^{5/2}}[1 - \frac{3}{16}(12\pi^2 - 61)x]$ (crossing zero at $x_0 = 0.09286$);
3. Quantitative isolation of Linde's non-Abelian infrared contribution contrasting IR-free 3D $\mathrm{U}(1)+\mathrm{Higgs}$ against continuum 3D $\mathrm{SU}(2)+\mathrm{Higgs}$ (`arXiv:2205.07238` Table I) across all three parameter mappings (matched $m_H/m_V$, matched $x/x_{\mathrm{crit}}$, matched bare $x$) and via the thermodynamic magnetic free-energy diagnostic $c_{\mathrm{eff}} = (y_c^{\mathrm{lat}} - y_c^{\mathrm{N^4LO}})\Delta\langle\phi^\dagger\phi\rangle_c^{\mathrm{lat}}$.

### Quantitative Isolation of Linde's Infrared Problem

- **Strong transitions ($x_{\mathrm{SU}(2)} \le 0.036$, $x/x_* \le 0.37$):** Linde's infrared contribution to $y_c$ and latent heat ($\Delta\langle\phi^\dagger\phi\rangle_c$) is **negligible ($\lesssim 3\%\text{–}4\%$)**; IR-free $\mathrm{U}(1)+\mathrm{Higgs}$ exhibits larger intermediate-$x$ residuals ($+17\%$–$+45\%$ in $\Delta\ell_3$ at $x \in [0.0463, 0.100]$, consistent with `hep-lat/9711048`) from non-Linde slow convergence and Abelian fluctuations.
- **Weak transitions ($x_{\mathrm{SU}(2)} \in [0.050, 0.090]$, $x/x_* \in [0.51, 0.91]$):** Linde's non-Abelian magnetic infrared sector turns on sharply at $x_{\mathrm{SU}(2)} \approx 0.05$ with a constant symmetric-phase magnetic free energy $c_{\mathrm{mag}}^{\mathrm{SU}(2)} = (+2.06 \pm 0.12)\times 10^{-3}\,g_3^6 = (+51.3 \pm 2.9)\,g_3^6/(4\pi)^4$, separated by **$8.2\sigma$** from IR-free $\mathrm{U}(1)+\mathrm{Higgs}$ ($c_{\mathrm{eff}}^{\mathrm{U}(1)} = (-10.7 \pm 7.0)\,e_3^6/(4\pi)^4$ at $x = 0.140, 0.180$). It accounts for **~100%** of the negative $\mathrm{N^4LO}$ $y_c$ runaway ($-10\%$ to $-76\%$ of $y_c^{\mathrm{LO}}$) and **~50%–85%** ($+14$ to $+45$ percentage points; $77\%\text{–}98\%$ for $x \ge 0.064$ via the zero-parameter susceptibility identity $\delta(\Delta\ell_3) = -(2/x)\,\delta y_c$) of the $\mathrm{N^4LO}$ latent-heat error, while generic non-IR slow convergence accounts for the remaining **~10%–25%**.
- **Surface tension $\sigma_3$:** The $> 100\%$ perturbative breakdown is **not** driven by Linde's infrared problem; it strikes both theories with equal parametric severity ($+20.54\,m_H^2/m_V^2$ in $\mathrm{SU}(2)$ vs $-21.54\,m_H^2/m_V^2$ in $\mathrm{U}(1)$, where $\sigma_3^{\mathrm{U}(1),\mathrm{NLO}}$ turns negative for $x > 0.09286$ while elongated-slab lattice measurements remain strictly positive).

## Contents

- [`proof.md`](proof.md) — Complete analytical derivations, lattice formulation, continuum/FSS benchmark tables, and quantitative Linde-IR isolation across all three mappings.
- [`verify_all.py`](verify_all.py) — Self-contained 5-suite verification script (SymPy symbolic proofs, exact NLO $\sigma_3$, KKLP/Moore counterterms, embedded portable C++17 lattice MC engine compiled & tested live, and full statistical replay of all 56 lattice runs).
- [`verification_output.txt`](verification_output.txt) — Verbatim output of `python3 verify_all.py`.
- [`log.md`](log.md) — Chronological research, bug-catch, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory exported directly from the solver session transcript.
- [`SHA256SUMS`](SHA256SUMS) — Cryptographic SHA-256 manifest of all tracked files in this directory.

## Independent Reproduction

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy` and `sympy`, plus any C++17 compiler (`c++`, `g++`, or `clang++`). Runs all 5 verification suites in ~15 seconds on a standard laptop.

## Verified Primary Sources

- Gould, Güyer & Rummukainen, Phys. Rev. D 106, 114507 (2022), `https://arxiv.org/abs/2205.07238`
- Ekstedt, Gould & Löfgren, Phys. Rev. D 106, 036012 (2022), `https://arxiv.org/abs/2205.07241`
- Ekstedt, Schicho & Tenkanen, Phys. Rev. D 110, 096006 (2024), `https://arxiv.org/abs/2405.18349`
- Kajantie, Karjalainen, Laine & Peisa, Nucl. Phys. B 520, 345 (1998), `https://arxiv.org/abs/hep-lat/9711048`
- Kajantie, Karjalainen, Laine & Peisa, Phys. Rev. B 57, 3011 (1998), `https://arxiv.org/abs/cond-mat/9704056`
- Laine & Rajantie, Nucl. Phys. B 513, 471 (1998), `https://arxiv.org/abs/hep-lat/9705003`
- Moore, Nucl. Phys. B 493, 439 (1997), `https://arxiv.org/abs/hep-lat/9610013`
- Moore, Nucl. Phys. B 523, 569 (1998), `https://arxiv.org/abs/hep-lat/9709053`
- Mo, Hove & Sudbø, Phys. Rev. B 65, 104501 (2002), `https://arxiv.org/abs/cond-mat/0109260`
- Dimopoulos, Farakos & Koutsoumbas, `https://arxiv.org/abs/hep-lat/9703004`

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
