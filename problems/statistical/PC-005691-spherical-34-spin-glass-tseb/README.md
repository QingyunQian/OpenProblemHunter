# PC-005691: Critical Temperature $T_{\mathrm{SEB}}$ of the Weak-to-Strong Ergodicity-Breaking Transition in the Spherical $(3+4)$-Spin Glass

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)  
**Problem ID:** `PC-005691` (`PC-5691`)  
**Main Result:**
$$\frac{T_{\mathrm{SEB}}}{T_{\mathrm{MCT}}} = 1.03635 \pm 0.00025 \qquad \bigl(T_{\mathrm{SEB}} = 0.83443 \pm 0.00020,\ \ T_{\mathrm{MCT}} = \frac{21}{2\sqrt{37\sqrt{37}-55}} \approx 0.80516592\bigr)$$

## Key Findings

1. **Rigorous Model-Free Bracket ($L = 513$, $t = 3.2\times 10^7$):**
   - **Exact lower bound** $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} > 1.03620$: by $T_f = 0$ gradient-flow Lyapunov monotonicity ($dE/dt \le 0$), $E(3.2\times 10^7; 1.0362) = E_{\mathrm{th}} - 1.439\times 10^{-6} < E_{\mathrm{th}} = -71/42$ (over $25\times$ numerical error $|\delta E_{\mathrm{num}}| < 5\times 10^{-8}$) certifies $E_\infty(1.0362) < E_{\mathrm{th}}$ with zero time extrapolation.
   - **Direct log-slope reversal upper bound** $T_{\mathrm{SEB}} / T_{\mathrm{MCT}} < 1.03670$: $\gamma_{\mathrm{eff}}(t) = -d\ln C(t,0)/d\ln t$ passes through a clean minimum and accelerates upward at $T = 1.0367$ ($L=385$) and $T = 1.0368$ ($L=513$: $0.09089 \to 0.09223 \to 0.09538$).
   - **Energy-rate separatrix** $a_E(t) = -d\ln(-dE/d\ln t)/d\ln t$ at $L = 513$: rises monotonically at $1.0362, 1.0363$, peaks and turns downward at $1.0364$ ($0.837 \to 0.830$) and $1.0365$ ($0.812 \to 0.766$), localizing $T_{\mathrm{SEB}}/T_{\mathrm{MCT}} \in [1.03625, 1.03645]$.
2. **Exact Non-Perturbative Identity & Impossibility of Weak Long-Term Memory:** We prove $R(t,0) \equiv C(t,0) - \beta_0 \int_0^t f'(C(s,0)) R(t,s)\,ds$ for all $t \ge 0$, which proves that every strong glass with $0 < q_{12} < 0.417$ necessarily retains permanent finite-time response memory on $s = O(1)$ (violating weak long-term memory).
3. **Complete Quantitative Resolution of All Three Literature Estimates:**
   - **Lang–Sachdev–Diehl (`arXiv:2504.06849`, $1.0377(2)\,T_{\mathrm{MCT}}$):** Overestimated by $\approx 6\sigma$ due to $t_{\max} = 10^6$ truncation; directly at $1.0377\,T_{\mathrm{MCT}}$, $\gamma_{\mathrm{eff}}(t)$ bottoms out right at $t_{\min} = 8.0\times 10^5$ and surges to $0.1574$ by $t = 1.82\times 10^7$ (verified across $L \in \{257, 385, 513\}$ and $h_{\ln} \in \{0.03, 0.015\}$).
   - **Citro–Ricci-Tersenghi (`arXiv:2504.12367`, App. B, positive intercept $0.0114(18)$ at $1.04\,T_{\mathrm{MCT}}$):** Exactly reproduced on $[10^3, 10^6]$ ($q_0 \approx 0.010\text{–}0.013$, $B \approx 0.155\text{–}0.157$) and resolved as a pre-turnaround transient ($t_{\min} = 7.9\times 10^4$, $\gamma_{\mathrm{eff}}(10^7) = 0.270$, negative window intercept $-0.153$ on $[10^4, 10^7]$).
   - **Folena–Franz–Ricci-Tersenghi (`arXiv:1903.01421`, $\approx 1.13\,T_{\mathrm{MCT}}$):** Derived exactly as $7\sqrt{22}/36 \approx 1.13272\,T_{\mathrm{MCT}}$ and refuted via both Theorem 2 and the direct breakdown of $q_{12}/q_{0,\mathrm{1RSB}} = q_{12,\mathrm{SF}}$ near $T_{\mathrm{SEB}}$.

## Files

- `proof.md`: Complete analytical derivations, Theorems 1–3, numerical method, convergence audit, four-diagnostic $T_{\mathrm{SEB}}$ determination, and resolution of all literature estimates.
- `dmfe_solver.cpp`: Drift-free C++17 split-coordinate implicit exact-Jacobian log-time Volterra DMFE solver (zero-cancellation Lambert-$W$ $\theta$/$(1-\theta)$ grid, hybrid exact-$\tau$ boundary stencils, A-stable BDF2, 4-point cubic history interpolation, blocked OpenMP LU).
- `dmfe_uniform_ref.cpp`: Completely independent uniform-grid Crank–Nicolson + Gregory-4 reference solver for cross-validation.
- `verify_all.py`: Standalone reproducible verification suite (compiles both C++ solvers, verifies analytical constants, live $p=2$, equilibrium FDT, pure $p=3$, uniform-grid cross-validation, 5-knob convergence audit, $L=513$ bracket, and 28-temperature scaling fits).
- `data/`: Clean numeric CSV outputs (`scan_L385.csv`, `tight_bracket_L513.csv`, `convergence_T10377.csv`, `benchmarks_p2_p3.csv`).
- `verification_output.txt`: Exact captured output of `python3 verify_all.py`.
- `log.md`: Research and numerical development log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory.
- `SHA256SUMS`: Cryptographic checksums of all committed files.

## Quick Verification

```bash
python3 verify_all.py
```
Requires Python 3 (standard library only; zero third-party Python packages) plus a C++17 compiler (`g++` or `clang++`).
