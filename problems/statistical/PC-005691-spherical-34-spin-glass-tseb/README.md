# PC-005691: Critical Temperature $T_{\mathrm{SEB}}$ of the Weak-to-Strong Ergodicity-Breaking Transition in the Spherical $(3+4)$-Spin Glass

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)  
**Problem ID:** `PC-005691` (`PC-5691`)  
**Main Result:**
$$\frac{T_{\mathrm{SEB}}}{T_{\mathrm{MCT}}} = 1.03645 \pm 0.00025 \qquad \bigl([1.03620,\, 1.03670],\ \ T_{\mathrm{SEB}} = 0.83451 \pm 0.00020,\ \ T_{\mathrm{MCT}} = \frac{21}{2\sqrt{37\sqrt{37}-55}} \approx 0.80516592\bigr)$$

## Key Findings

1. **Direct Numerical-Evidence Bracket ($L = 513$, $t \le 3.2\times 10^7$) & Step-Refinement Audit:**
   - **Lower numerical evidence** $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} > 1.03620$: by $T_f = 0$ gradient-flow Lyapunov monotonicity ($dE/dt \le 0$, Theorem 3), $E(2.84\times 10^7; 1.0362) = E_{\mathrm{th}} - 1.409\times 10^{-6} < E_{\mathrm{th}} = -71/42$ at $L = 513$, $h_{\ln} = 0.030$. Under a half-step log-time check ($L = 385$, $h_{\ln} = 0.015$, `data/convergence_T10362.csv`), $E(t; 1.0362)$ shifts by $-1.31\times 10^{-7}$ at $t = 1.01\times 10^7$ — crossing **further below** $E_{\mathrm{th}}$ to $E_{\mathrm{th}} - 1.068\times 10^{-6}$ (revised conservative empirical energy discretization error $|\delta E_{\mathrm{num}}| \sim 2\times 10^{-7}$, equivalent $|\delta T_{\mathrm{num}}| < 5\times 10^{-5}\,T_{\mathrm{MCT}}$). Stated strictly as numerical evidence (assuming every $q_0 = 0$ solution relaxes to $E_{\mathrm{th}}$ and using empirical convergence checks rather than a certified interval-arithmetic bound).
   - **Upper numerical evidence** $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} < 1.03670$: directly at $L = 513$ up to $t = 3.195\times 10^7$, $\gamma_{\mathrm{eff}}(t) = -d\ln C(t,0)/d\ln t$ passes through a clean local minimum and turns upward at both $T = 1.0367$ ($0.08618 \to 0.08773$, $E > E_{\mathrm{th}}$) and $T = 1.0368$ ($0.09089 \to 0.09223 \to 0.09538$, $E > E_{\mathrm{th}}$).
   - **Full reconciliation across all nine scaling/crossing estimators:** Encompassing the $a_E(t)$ separatrix ($[1.03625, 1.03645]$), $E_{\mathrm{plat}} = E_{\mathrm{th}}$ crossing ($1.036293$), strong-side energy gap ($1.036341 \pm 0.000012$ on $[1.030, 1.0362]$; $1.036511 \pm 0.000040$ on $[1.030, 1.0358]$), strong-side correlation plateau $q_0(T)$ on $[1.030, 1.0362]$ ($1.036642 \pm 0.000024$ using $t \ge 3\times 10^5$; $1.036565 \pm 0.000024$ using $t \ge 10^6$), weak-side $t_{\min}(T)$ ($1.036251 \pm 0.000024$ incl. $L = 513$; $1.036208 \pm 0.000028$ on $L = 385$), and weak-side $\gamma_{\min}(T)$ ($1.036301 \pm 0.000007$ incl. $L = 513$; $1.036374 \pm 0.000009$ on $L = 385$) yields $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} = 1.03645 \pm 0.00025$.
2. **Exact Non-Perturbative Identity & Impossibility of Weak Long-Term Memory:** We prove $R(t,0) \equiv C(t,0) - \beta_0 \int_0^t f'(C(s,0)) R(t,s)\,ds$ for all $t \ge 0$, which proves that every strong glass with $0 < q_{12} < 0.4171$ necessarily retains permanent finite-time response memory on $s = O(1)$ (violating weak long-term memory).
3. **Complete Quantitative Resolution of All Three Literature Estimates:**
   - **Lang–Sachdev–Diehl (`arXiv:2504.06849`, $1.0377(2)\,T_{\mathrm{MCT}}$):** Overestimated by $+0.00125\,T_{\mathrm{MCT}}$ ($3.9\sigma$ combined quadrature tension; $6.25\times$ their quoted error bar) due to $t_{\max} = 10^6$ truncation; directly at $1.0377\,T_{\mathrm{MCT}}$, $\gamma_{\mathrm{eff}}(t)$ bottoms out right at $t_{\min} = 8.0\times 10^5$ and surges to $0.1574$ by $t = 1.82\times 10^7$ (verified across $L \in \{257, 385, 513\}$ and $h_{\ln} \in \{0.03, 0.015\}$).
   - **Citro–Ricci-Tersenghi (`arXiv:2504.12367`, App. B, positive intercept $0.0114(18)$ at $1.04\,T_{\mathrm{MCT}}$):** Exactly reproduced on $[10^3, 10^6]$ ($q_0 \approx 0.010\text{–}0.013$, $B \approx 0.155\text{–}0.157$) and resolved as a pre-turnaround transient ($t_{\min} = 7.9\times 10^4$, $\gamma_{\mathrm{eff}}(10^7) = 0.270$, negative window intercept $-0.153$ on $[10^4, 10^7]$).
   - **Folena–Franz–Ricci-Tersenghi (`arXiv:1903.01421`, $\approx 1.13\,T_{\mathrm{MCT}}$):** Derived exactly as $7\sqrt{22}/36 \approx 1.13272\,T_{\mathrm{MCT}}$ and refuted via both Theorem 2 and the direct breakdown of $q_{12}/q_{0,\mathrm{1RSB}} = q_{12,\mathrm{SF}}$ near $T_{\mathrm{SEB}}$.

## Files

- `proof.md`: Complete analytical derivations, Theorems 1–3, numerical method, convergence audits at $T = 1.0377$ and $T = 1.0362$, full nine-estimator $T_{\mathrm{SEB}}$ reconciliation, and resolution of all literature estimates.
- `dmfe_solver.cpp`: Drift-free C++17 split-coordinate implicit exact-Jacobian log-time Volterra DMFE solver (zero-cancellation Lambert-$W$ $\theta$/$(1-\theta)$ grid, hybrid exact-$\tau$ boundary stencils, A-stable BDF2, 4-point cubic history interpolation, blocked OpenMP LU).
- `dmfe_uniform_ref.cpp`: Completely independent uniform-grid Crank–Nicolson + Gregory-4 reference solver for cross-validation.
- `verify_all.py`: Standalone reproducible verification suite (compiles both C++ solvers, verifies analytical constants, live $p=2$, equilibrium FDT, pure $p=3$, uniform-grid cross-validation, 5-knob convergence audit at $1.0377$ + half-step $h_{\ln} = 0.015$ check at $1.0362$, $L=513$ numerical-evidence bracket, and all 9 scaling estimators & literature resolutions).
- `data/`: Clean numeric CSV outputs (`scan_L385.csv`, `tight_bracket_L513.csv`, `convergence_T10377.csv`, `convergence_T10362.csv`, `benchmarks_p2_p3.csv`).
- `verification_output.txt`: Exact captured output of `python3 verify_all.py`.
- `log.md`: Research, numerical development, and revision log.
- `trace/`: Redacted AI session trajectory logs.
- `SHA256SUMS`: Cryptographic checksums of all committed files.

## Quick Verification

```bash
python3 verify_all.py
```
Requires Python 3 (standard library only; zero third-party Python packages) plus a C++17 compiler (`g++` or `clang++`).
