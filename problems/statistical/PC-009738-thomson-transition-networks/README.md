# PC-009738: Power-Law Degree Tails in Thomson Transition Networks

## Verdict Summary

**Negative for strict / unique scale-free behavior (with qualified finite-window power-law plausibility indistinguishable from discrete lognormal and subject to finite-size / large-tail curvature).**

Across **13 independently constructed exact Riemannian Thomson kinetic transition networks** ($N \in \{120, 132, 135, 138, 144, 150\}$, spanning **176,925 certified index-1 transition states** across three exploration protocols `uniform`, `mixed`, `funnel` and both OPTIM-style L-BFGS and strict gradient-flow IRC downhill integrators):

- **Low-energy hub & small-world structure confirmed:** All $N \in \{132, 135, 138, 144, 150\}$ networks are strongly small-world ($L < L_0$, $C \gg C_0$) with strong negative energy-degree correlation ($\rho_S(E, k) \in [-0.69, -0.60]$) and global minimum ranked #1 in degree and Brandes betweenness centrality at $N = 132, 135, 138, 144$ ($C_B = 0.696$ at $N=138$).
- **Heavy-tailed, power-law plausible at intermediate single-funnel sizes, but never uniquely power-law:** At $N = 132, 135, 138, 144$, upper degree tails decisively reject exponential decay ($p < 10^{-3}$) and pass discrete Clauset–Shalizi–Newman goodness-of-fit ($2.25 \le \hat\alpha \le 2.61$, $p_{\mathrm{CSN}} \in [0.39, 0.96]$ over $1.6\text{--}2.1$ decades), **yet remain universally indistinguishable from discrete lognormal across every size, growth stage, protocol, and integrator** ($|R_{\mathrm{LN}}| \le 0.36$, $p \in [0.24, 0.99]$; 0/13 reach Broido–Clauset `Strongest`).
- **Breakdown under finite-size saturation and large-network growth:** At saturated $N = 120$ ($V=204, E=1{,}201$), pure PL is rejected ($p_{\mathrm{CSN}} = 0.030$) and truncated power law beats PL decisively ($R = -4.18, p_{\mathrm{nested}} = 0.0019$). At our largest network $N = 150$ ($V_{\mathrm{LCC}} = 2{,}003, E_{\mathrm{LCC}} = 7{,}226, n_{\mathrm{tail}} = 973$), $p_{\mathrm{CSN}}$ drops to $0.085 < 0.10$ (`Super-Weak`) and TPL beats PL across $k_{\min} \in [8, 20]$ ($p_{\mathrm{nested}} = 0.005$ at $k_{\min} = 10$, where $\mathrm{KS}_{\mathrm{LN}} = 0.021$ vs $\mathrm{KS}_{\mathrm{PL}} = 0.064$).
- **Physical mechanism:** Universal exponential connectivity decay $\ln k = a - \gamma (E - E_{\mathrm{gmin}}) + \varepsilon$ ($\gamma \approx 7.1\text{--}8.7$, $\operatorname{std}(\ln k) \approx 0.92\text{--}0.98$) acting on a unimodal, slightly left-skewed minimum energy density $\rho(E)$ ($\sigma_E \approx 0.08$) analytically yields a lognormal-like heavy tail whose finite upper window mimics $k^{-\alpha}$ with $\alpha_{\mathrm{eff}} \approx 2.3\text{--}2.6$.

## Directory Contents

- `proof.md` — Full mathematical derivation, computational methodology, statistical tables, growth trajectories, and physical mechanism analysis.
- `log.md` — Chronological research and verification log.
- `src/thomson_ktn.cpp` — Self-contained C++17 + OpenMP exact Riemannian Thomson KTN engine (analytic HVP, $O(3)\times S_N$ canonicalizer, Kumeda–Munro–Wales hybrid eigenvector-following, L-BFGS and strict gradient-flow IRC modes).
- `src/analyze_tails.py` — Exact discrete Hurwitz-zeta CSN (2009), Vuong (1989), nested TPL, and Broido–Clauset (2019) statistical tail analysis suite.
- `verify_all.py` — Standalone pure-Python/NumPy/SciPy 5-suite independent verifier (checks global minima, full $2N \times 2N$ SciPy Hessian spectra of 52 sampled index-1 saddles, downhill IRC paths, graph integrity, CSN/Vuong tail statistics, and synthetic calibration).
- `verification_output.txt` — Full stdout log of `verify_all.py` (`ALL SUITES PASSED`).
- `data/` — Complete edge lists (`edges_*.csv`), certified minima tables (`minima_*.csv`), stage growth logs (`snapshots_*.csv`), raw 3D coordinate verification samples (`verify_samples_*.json`), and statistical summaries across all 13 constructed networks.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — Cryptographic checksums for all tracked files.

## Reproduction

```bash
# 1. Independently verify all 13 stored Thomson transition networks (5 suites)
python3 verify_all.py --data-dir data --n-boot 1000 --workers 4

# 2. Re-run full 2,500-bootstrap CSN + Vuong + stage-growth analysis
python3 src/analyze_tails.py --workdir data --tags N120_uniform N132_deep N138_uniform N144_uniform N150_uniform --n-boot 2500 --stage-boot 500 --workers 4 --out tail_recheck.json

# 3. Compile and self-test the exact Riemannian C++17 KTN engine from scratch
g++ -O3 -march=native -funroll-loops -fno-math-errno -fopenmp -std=c++17 src/thomson_ktn.cpp -o thomson_ktn
./thomson_ktn --selftest
```
