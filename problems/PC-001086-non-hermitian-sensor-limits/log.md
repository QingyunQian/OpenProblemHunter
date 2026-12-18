# Investigation & Verification Log — PC-001086

## Summary of Research Progression

1. **Literature Verification:** Downloaded and inspected the LaTeX sources of `arXiv:2603.10614` (Wiersig & Rotter 2026), `arXiv:2606.01445` (Verreussel, Seifert & Mosk 2026), `arXiv:2303.05532` (Naikoo et al. 2023), `arXiv:1911.11621` (Carollo et al. 2019), `arXiv:1906.05724` (Albarelli et al. 2019), and `arXiv:1608.02634` (Ragy et al. 2016), plus verified arXiv records of Matsumoto (`quant-ph/9711008`), Bouchet–Rotter–Mosk (`2002.10388`), Lau–Clerk (`1805.11760`), Zhang et al. (`1805.12001`), Langbein (`1801.05750`), Chen–Jin–Liu (`1809.05719`), Loughlin–Sudhir (`2401.04825`), and Cook–Ko–Whaley (`2503.09064`).
2. **Exact Coherent-State Output & Single-Shot Linear-Optical Attainability (Lemma 1, Proposition 1, Theorems 1–2):**
   - Proved that passive internal loss and partial port detection preserve exact purity of displaced coherent states, established Wigner–Smith commutator–anticommutator duality, proved necessary & sufficient single-shot attainability via a passive interferometer $U_{\mathrm{opt}} \in U(d+r)$ with $r \le p$ vacuum ancillas (correcting Appendix B of `arXiv:2606.01445`), and derived the exact closed-form 2-parameter Master Inequality and zero-gap primal–dual Holevo bound with zero-ancilla optimality for $\mathcal{R} < 1$.
3. **Probe Optimization, Cauchy–Riemann No-Go, & Localized Factorization (Theorems 3–5):**
   - Established the Carathéodory convex-hull structure of polychromatic coherent probes, proved the unbreakable $\mathcal{R} \equiv 1$ no-go theorem for holomorphic same-mode $(\omega_j, \kappa_j)$ estimation, and proved probe-independence of $\mu_{jk}(\omega)$ and strict optimality of converting classical correlation into quantum incompatibility ($\Phi = \pi/2$).
4. **Universal Passive EP$_2$ Normal Form, General EP$_n$ Collapse, & Polychromatic Escape (Theorems 6–8):**
   - Derived the canonical 2-mode passive EP$_2$ Pauli Wigner–Smith algebra unifying coupled cavities and asymmetric backscattering into Classes I–IV (proving Class II peaks at intermediate non-normality $\eta_D^* = 1/2$, $\eta_A^* = 1/3$).
   - Proved asymptotic Jordan-pole collapse and rank-1 passivity dichotomy at general EP$_n$, exact Petermann factor $K_P(V)$ smoothness across $V = V_{\mathrm{EP}}$, and super-multiplicative 2-tone ($7.170\times$) and incompatibility-cancelling 3-tone ($\mathcal{R} = 0$) polychromatic enhancements for non-holomorphic $(\omega_0, \ln\gamma)$.

## Independent Audit & Replay

- Verified the verbatim text of `arXiv:2606.01445` Appendix B (`classical_measurement.tex`) and `arXiv:2603.10614` Eq. (21) & Sec. 4.3 directly against the opened `.tex` sources, and normalized all 14 citation titles/venues to match opened arXiv metadata verbatim.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py`: all 35 symbolic and numerical checks passed cleanly (`max err <= 4.00e-14` on single-shot circuits, `4.36e-16` analytic primal–dual gap, `4.44e-16` Cauchy–Riemann no-go across 100 random sensors, `5.69e-17` 3-tone $\mathcal{R}$ cancellation).
- Verified `shasum -a 256 -c SHA256SUMS` and zero-leak audit (`0` hits) before publishing.
