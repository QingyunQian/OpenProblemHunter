# PC-012654: Sign Cancellations Among Finite Five-Loop Electron Magnetic-Moment Graphs (Partial Result)

- **Physics Commons ID:** `PC-012654` (`PC-12654`)
- **Classification:** `partial result`
- **Field:** High-energy physics / Perturbative QED (`high-energy`)
- **Contributor:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
- **Primary Sources:** S. Volkov, https://arxiv.org/abs/2404.00649 (Sec. II eqs. (6)–(7), Sec. V, Tables 6 & 8), together with https://arxiv.org/abs/2308.11560, https://arxiv.org/abs/1909.08015 (including its ancillary dataset of all 3,213 Set V graphs and 807 on-shell equivalence subsets), https://arxiv.org/abs/2202.03642, https://arxiv.org/abs/1807.05281, https://arxiv.org/abs/1705.05800, and https://arxiv.org/abs/2111.00291.

## Summary of Proved Results vs. Numerical/Empirical Observations

This partial result strictly separates **exact proved analytical theorems** from **explicit 2–5 loop numerical evaluations** and **empirical observations** on Volkov's published datasets:

### Rigorously Proved Theorems (`proof.md`, Sections 2–4)
1. **Theorem 1 (Exact 1-loop $R_\xi$ spectral structure):** Derives the exact Volkov-subtracted self-energy $(1 - U)\Sigma_1(p; M^2, \xi)$, proves $\Delta_s(\rho; \xi) = \frac{\xi(\rho-1)}{4\rho^2}[\rho + (\rho+1)\ln(1-\rho)]$ with exact rational value $\Delta_s(-1; \xi) = +\frac{\xi}{2}$ (canceling the $+\frac{\xi}{2}$ threshold constant in $W_\Sigma(1-\delta; M^2, \xi) = \frac{3-\xi}{2}\ln\frac{1}{\delta} + \frac{\xi}{2} - \Delta_s(\rho; \xi)$ while leaving $\ln(1/\delta)$ intact), establishes $W_\Gamma = -W_\Sigma$, and proves the $\xi$-invariant IR–UV duality sum rule $c_{\mathrm{IR}}(\xi) + 2c_{\mathrm{UV}}(\xi) = \frac{3}{2}$.
2. **Theorem 2 (Exact 2-loop $R_\xi$ benchmarks & pure SE-chain soft-$\delta$ induction):** Derives exact 2-loop Class $(1,1,0)$ amplitudes (noting that Graph 1's total value $-0.0640$ is negative despite its $+\frac{\pi^2}{18}$ IR piece), proves the exact general-$R_\xi$ planar ladder $a_4^{(2)}(\xi) = \frac{\xi^2}{16} - \frac{11\xi}{24} + \frac{5}{8} + \frac{3-\xi}{36}\pi^2$ (Yennie-gauge cancellation of $\pi^2/18$ at $\xi = 3$, independently verified by direct 4D quadrature), and proves by exact $2\times 2$ induction the soft-$\delta$ asymptotics $a_n(1-\delta) - b_n(1-\delta) \sim \frac{1}{2}(\frac{3-\xi}{2}\ln\frac{1}{\delta})^n$ for pure 1-loop SE chains $S^{(n)}(p)$.
3. **Theorem 3 (Multi-constant polynomial $M^2$-shift law & 2–3 loop off-shell obstructions):** Proves that every graph amplitude $a_G(\rho)$ is an exact finite polynomial in the full tuple of $k$-loop subtraction shifts $\{\Delta_s(\rho), \Delta U_2(\rho), \dots\}$ (reducing to a single-constant polynomial in $\Delta_s(\rho)$ for graphs whose proper non-$\mathrm{infragr}[G]$ UV subgraphs are exclusively 1-loop or in Ward sums where higher-loop $\Delta U_k$ cancel, verified to $< 0.5\sigma$ against `arXiv:2202.03642` Table 1), recalls exact $M^2$-invariance of all on-shell subsets and $(k,0,0)$ classes, and proves an exact $2.88\times$ global lower bound on 3-loop Class $(1,1,1)$ together with cross-topology root incompatibility across 2–3 loop benchmarks.

### Explicit Numerical Evaluations & Empirical Observations (`proof.md`, Section 5)
1. **8 pure SE-chain evaluations (2–5 loops):** Vertical-contour Cauchy integration matches Volkov's values to $0.004\%$–$0.09\%$, exhibits $\sim 9\times$ two-sided amplification at 5 loops, illustrates the Landau/Yennie IR–UV trade-off, demonstrates the bipolar $L^1$ floor on `3L #23` at $M^2 = -1000 m^2$, and shows that individual $+m^2/-m^2$ ratios range widely from **`0.541×`** (`2L #2`) to **`4.814×`** (`5L #602`) and do **not** follow $1.17^r$.
2. **Real verified domain of $\operatorname{sgn}(a_G) = -(-1)^{\mathrm{cr}(G)}$:** On Volkov's `arXiv:1909.08015` ancillary files (all 3,213 Set V graphs), $-(-1)^{\mathrm{cr}(G)}$ holds for **55.95%** in `(1,4,0)`, **71.62%** in `(1,3,1)`, **83.64%** in `(1,2,2)` (concentrated in the top-20% IR-log-dominated tail: 92.9%–100.0%), **fails across $k \ge 2$ classes** (where the largest graphs in `V(4)`, `V(6)`, `V(8)`, `V(9)` predominantly carry the opposite sign $+(-1)^{\mathrm{cr}}$ due to nested $-L_g$ subtractions), and matches only **50.30%** (1,616/3,213) globally. Any claim of a general five-loop sign rule is withdrawn.
3. **Rough `~1.17` class-sum heuristic (not a theorem):** Aggregated Set V class-sum ratios grow monotonically with $r = m+m'$ (`0.997×` to `1.53–2.04×`, total `1.473×` / `1.501×`), for which $\sim 1.17^r$ is a rough class-sum heuristic only (with $\langle\ln(1/\delta)\rangle \sim 3.0$ not computed analytically and inapplicable to individual graphs).
4. **Empirical five-loop patterns & open problems:** Three-tier hierarchy (`17,490.5 -> 998.84 -> 15.49 -> +6.824`), 99.05% concentration in $n_{\mathrm{uv}} \ge 1$, empirical $(-1)^{n_{vI}}$ alternation of 5-loop sector sums, and Sets I–VI lepton-loop contrast. An all-loops analytical proof of amplitude growth / $(-1)^{n_{vI}}$ alternation, a general sign law across $k \ge 2$ classes, and an all-loops off-shell lower bound remain open.

## Files in This Directory

- `proof.md`: Complete analytical proofs (Theorems 1–3) and explicitly labeled 2–5 loop numerical/empirical observations (Section 5).
- `verify_all.py`: Self-contained 5-suite verification script (`numpy`, `scipy`, `sympy`).
- `verification_output.txt`: Full recorded stdout from running `verify_all.py` (`ALL 5 SUITES PASSED`).
- `log.md`: Research, revision, and verification log.

## How to Reproduce

```bash
python3 -B verify_all.py
```

Text and data CC BY 4.0. Code Apache-2.0.
