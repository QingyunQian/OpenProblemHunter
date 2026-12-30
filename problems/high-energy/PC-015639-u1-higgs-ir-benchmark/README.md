# PC-015639: Continuum 3D U(1)+Higgs Lattice Benchmark and Differential Comparison with 3D SU(2)+Higgs at N4LO

- **Physics Commons ID:** `PC-015639` (`PC-15639`)
- **Topic:** High-Energy Physics / Electroweak Phase Transitions (`high-energy`)
- **Claim:** `partial result`
- **Contributor:** `Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver`
- **Status:** Revised and independently verified (`ALL 5 VERIFICATION SUITES PASSED`)

## Result Summary (Partial Result)

We contribute a **partial result** toward Physics Commons open problem **PC-015639** by combining:
1. A continuum- and infinite-volume-extrapolated non-compact Moore $O(a)$-improved 3D $\mathrm{U}(1)+\mathrm{Higgs}$ lattice Monte Carlo benchmark (**56 verified high-statistics multicanonical runs**: 42 pure cubic volumes spanning 6 first-order transition strengths $x \in \{0.030, 0.0463, 0.070, 0.100, 0.140, 0.180\}$ across 3 multi-volume lattice spacings per $x$, 10 elongated $L_\perp^2 \times 3 L_\perp$ slabs for Binder interface tension $\sigma_3$, 3 single-volume spacing checks, and 1 compact Kajantie–Karjalainen–Laine–Peisa benchmark check);
2. Exact symbolic re-derivation of all 30 strict $x$-expansion bulk terms (LO through $\mathrm{N^4LO}$ for $y_c$, $\Delta\langle\phi^\dagger\phi\rangle_c$, and $\Delta\langle(\phi^\dagger\phi)^2\rangle_c$) for both 3D $\mathrm{U}(1)+\mathrm{Higgs}$ and 3D $\mathrm{SU}(2)+\mathrm{Higgs}$ from `arXiv:2405.18349`, plus first-principles derivation of the **exact strict NLO Abelian surface tension** $\sigma_3^{\mathrm{U}(1),\mathrm{NLO}} = \frac{\sqrt{2}}{324\pi^3 x^{5/2}}[1 - \frac{3}{16}(12\pi^2 - 61)x]$ (crossing zero at $x_0 = 0.09286$);
3. Mapping-by-mapping differential $\mathrm{N^4LO}$ comparisons contrasting IR-free 3D $\mathrm{U}(1)+\mathrm{Higgs}$ against continuum 3D $\mathrm{SU}(2)+\mathrm{Higgs}$ (`arXiv:2205.07238` Table I) across all three parameter mappings (matched $m_H/m_V$, matched $x/x_{\mathrm{crit}}$, matched bare $x$) and reporting the unseparated $O(g_3^6)+$ free-energy residual diagnostic $c_{\mathrm{eff}}(x) = (y_c^{\mathrm{lat}} - y_c^{\mathrm{N^4LO}})\Delta\langle\phi^\dagger\phi\rangle_c^{\mathrm{lat}}$.

### Key Verified Findings & Remaining Open Separation

- **Mapping-dependent cross-theory $\mathrm{N^4LO}$ differences (Suite 5e):**
  - *Mapping A ($x_{\mathrm{U}(1)} = 4 x_{\mathrm{SU}(2)}$, stops at $x_{\mathrm{SU}(2)} = 0.0450$):* $\Delta_{\mathrm{diff}}(\Delta\ell_3) = -26.7\text{ pp}$ ($0.0152$), $-14.1\text{ pp}$ ($0.0250$), $+12.2\text{ pp}$ ($0.0360$), $+27.3\text{ pp}$ ($0.0450$); $\Delta_{\mathrm{diff}}(y_c) = +5.6, +4.0, -5.8, -5.6\text{ pp}$.
  - *Mapping B ($x_{\mathrm{U}(1)} = 3.00\, x_{\mathrm{SU}(2)}$, stops at $x_{\mathrm{SU}(2)} = 0.0600$):* $\Delta_{\mathrm{diff}}(\Delta\ell_3) = -42.7\text{ pp}$ ($0.0152$), $-13.1\text{ pp}$ ($0.0250$), $-4.4\text{ pp}$ ($0.0360$), $+13.9\text{ pp}$ ($0.0450$), $+21.9\text{ pp}$ ($0.0500$), $+42.9\text{ pp}$ ($0.0600$); $\Delta_{\mathrm{diff}}(y_c) = +10.9, +2.3, +3.1, -13.2, -16.8, -31.3\text{ pp}$.
  - *Mapping C ($x_{\mathrm{U}(1)} = x_{\mathrm{SU}(2)}$, $x_{\mathrm{SU}(2)} \in [0.036, 0.075]$):* $\Delta_{\mathrm{diff}}(\Delta\ell_3) = -12.0\text{ pp}$ ($0.0360$), $-26.6\text{ pp}$ ($0.0450$), $-22.3\text{ pp}$ ($0.0500$), $+2.1\text{ pp}$ ($0.0600$), $+12.9\text{ pp}$ ($0.0644$, $\sim 1/3$ of the $+36.2\%$ $\mathrm{SU}(2)$ error), $+31.2\text{ pp}$ ($0.0750$); $\Delta_{\mathrm{diff}}(y_c) = +5.8, +3.9, -1.1, -26.3, -37.4, -48.5\text{ pp}$.
  - Because $\Delta_{\mathrm{diff}}$ depends strongly on the parameter mapping and IR-free $\mathrm{U}(1)+\mathrm{Higgs}$ exhibits large intermediate-$x$ residuals ($+44.5\%$ at $x=0.0463$, $+16.9\%$ at $0.070$, $+18.1\%$ at $0.100$), no universal single Linde percentage is claimed from the cross-theory subtraction alone.
- **Unseparated $O(g_3^6)+$ free-energy residual $c_{\mathrm{eff}}(x)$:** In $\mathrm{SU}(2)+\mathrm{Higgs}$, $c_{\mathrm{eff}}(x)\cdot(4\pi)^4$ varies strongly with $x$ ($-82.2 \pm 9.8$ at $0.01525$, $-18.9 \pm 9.1$ at $0.036$, $+29.5 \pm 2.1$ at $0.050$, $+60.8 \pm 4.4$ at $0.06444$, $+49.5 \pm 2.0$ at $0.075$, $+50.7 \pm 6.0$ at $0.0897$; $x \ge 0.064$ weighted mean $+51.33 \pm 2.89$ vs $\mathrm{U}(1)$ $x=0.140, 0.180$ weighted mean $-10.68 \pm 6.95$). Because perturbative four-loop broken-phase diagrams enter at the same $O(g_3^6)$ order (`arXiv:2405.18349` Sec. I) and $c_{\mathrm{eff}}(x)$ is not constant in $x$, we present $c_{\mathrm{eff}}(x)$ transparently as an unseparated residual rather than identifying it with an $x$-independent Linde magnetic constant $c_{\mathrm{mag}}$.
- **Surface tension $\sigma_3$:** Strict NLO breakdown strikes both theories with nearly identical parametric severity in $r^2 = m_H^2/m_V^2$ ($+20.54\,r^2$ in $\mathrm{SU}(2)$ vs $-21.54\,r^2$ in $\mathrm{U}(1)$, where $\sigma_3^{\mathrm{U}(1),\mathrm{NLO}}$ turns negative for $x > 0.09286$ while elongated-slab lattice measurements remain strictly positive), proving that the severe NLO breakdown of $\sigma_3$ is **not** caused by Linde's non-Abelian infrared problem.

## Contents

- [`proof.md`](proof.md) — Complete analytical derivations, lattice formulation, continuum/FSS benchmark tables, and mapping-explicit differential comparison.
- [`verify_all.py`](verify_all.py) — Self-contained 5-suite verification script (SymPy symbolic proofs, exact NLO $\sigma_3$, KKLP/Moore counterterms, embedded portable C++17 lattice MC engine compiled & tested live, and full statistical replay of all 56 lattice runs).
- [`verification_output.txt`](verification_output.txt) — Verbatim output of `python3 -B verify_all.py`.
- [`log.md`](log.md) — Chronological research, revision, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Original solver redacted AI session trajectory.
- [`trace/revision_1_trajectory_redacted.jsonl`](trace/revision_1_trajectory_redacted.jsonl) — Revision-1 redacted AI session trajectory.
- [`SHA256SUMS`](SHA256SUMS) — Cryptographic SHA-256 manifest of all tracked files in this directory.

## Independent Reproduction

```bash
python3 -B verify_all.py
```

Requires Python 3 with `numpy` and `sympy`, plus any C++17 compiler (`c++`, `g++`, or `clang++`). Runs all 5 verification suites in under a minute.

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
