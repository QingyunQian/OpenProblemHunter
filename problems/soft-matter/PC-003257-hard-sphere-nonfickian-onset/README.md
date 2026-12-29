# PC-003257: Structural Origin and Weak Dimensional Dependence of the Non-Fickian Onset in Hard-Sphere Liquids

Complete analytical and numerical resolution of Physics Commons open problem **PC-003257** (posed in P. Charbonneau, Y. Hu, J. Kundu, and P. K. Morse, *The dimensional evolution of structure and dynamics in hard sphere liquids*, *J. Chem. Phys.* **156**, 134502 (2022), `arXiv:2111.13749`).

## Summary of Main Results

1. **Exact Mathematical Distinction Between Brownian/MC and Newtonian Onsets & Exact $d\to\infty$ Baseline (`proof.md`, Section 1).**
   - **Theorem 1 (Spectral Monotonicity):** For any reversible Brownian (Smoluchowski) or Metropolis–Hastings Monte Carlo fluid ($\mathcal{L}^\dagger \le 0$), $\ddot\Delta(t) = -2 C_j(t) \le 0$ for all $t > 0$, implying $\nu(t) = \mathrm{d}\ln\Delta / \mathrm{d}\ln t < 1$ for *all* $t > 0$ and *every* interacting density $\widehat\varphi > 0$. Exact Talbot Laplace inversion of the first-order $d\to\infty$ Brownian DMFT kernel (`arXiv:2002.09216`) confirms $1 - \nu_{\min}(\widehat\varphi) \approx 0.090\,\widehat\varphi > 0$. Hence a literal $\nu_{\min} = 1$ onset does not exist in Brownian/MC dynamics; the operational MC onset represents the emergence/extrapolation of the dense caging branch ($\widehat\varphi_{\rm nf}^{\rm DMFT,B} \approx 0.85\text{--}0.94 < 1$, $\widehat\varphi_{\rm nf}^{\rm MK,MC} \approx 0.85\text{--}0.88 < 1$).
   - **Theorem 2 (Exact First-Moment Criterion & Newtonian $d\to\infty$ DMFT):** For Newtonian dynamics in any $d$, $\nu(t) - 1 = 2d\int_0^t u Z(u)\,\mathrm{d}u / \Delta(t)$ and $\lim_{t\to\infty}\int_0^t u Z(u)\,\mathrm{d}u = D_\infty^2 [1 - \mathcal{I}_1]$ with $\mathcal{I}_1 = (mk_BT)^{-1}\int_0^\infty t M_{\rm reg}(t)\,\mathrm{d}t$. Direct parallel solution of the exact $d\to\infty$ Newtonian hard-sphere DMFT equations (`src/dmft_hsn.cpp`) proves **$\widehat\varphi_{\rm nf}^{\rm DMFT,Newt}(\infty) = 1.51 \pm 0.02$** (strictly above unity, correcting the common assumption that Newtonian $d\to\infty$ DMFT lies below 1; the $<1$ Newtonian DMFT feature is the velocity-backscattering onset $Z_{\min} = 0$ at $\widehat\varphi_{\rm bs} = 0.78 \pm 0.02$).

2. **Causal Dissection of $\widehat\varphi_{\rm nf}^{\rm HS} \approx 1.3$ vs $\widehat\varphi_{\rm nf}^{\rm MK} \lesssim 1$ (`proof.md`, Section 2).**
   - **Naive contact enhancement $g_2(\sigma^+)$ is falsified** as the cause of the higher onset: in Brownian HNC-MCT at $d=5, \widehat\varphi=1.30$, scaling MK by $g_{\rm HNC}(\sigma^+) = 4.298$ inflates the non-ergodicity amplitude $f_{\rm nep}$ by $18.5\times$ ($0.155 \to 2.865$, immediate arrest!).
   - **Pair-level collective incompressibility screening ($S(0) = 0.0315 \ll 1$) + oscillatory $c(k)$ cancellation** cut $f_{\rm nep}$ by **$5.45\times$** vs `MK*g` ($15.5\times$ vs `c_HNC + S=1`), protecting ordinary HS from premature caging. In surgical $d=4$ MC (`src/mc_surgical.cpp`), restoring the *exact* HS pair distribution $g_2^{\rm HS}(r)$ inside MK via $w_{\rm PMF}(r) = -\ln g_2^{\rm HS}(r)$ (`MK_PMF`, strictly zero $\ge 3$-body loops) actually *raises* $\nu_{\min}$ above bare MK for $\widehat\varphi \le 0.90$ ($0.8858$ vs $0.8776$) and accounts for only **$26\text{--}28\%$** of the HS–MK subdiffusion gap at $\widehat\varphi = 1.30$.
   - **Multi-body ($\ge 3$-body) cooperative caging steepening** accounts for the remaining **$72\%$** of the HS–MK gap at $\widehat\varphi = 1.30$, compresses glassy arrest from $\widehat\varphi_{\rm d}^{\rm MK} \approx 4.74$ down to $\widehat\varphi_{\rm d}^{\rm HS} \in [1.60, 2.53]$, and steepens the caging-branch slope $|\mathrm{d}\nu_{\min}/\mathrm{d}\widehat\varphi|$ by $4.7\text{--}10\times$, pushing the extrapolated caging onset *upward* from $\approx 0.88$ (MK) to $\approx 1.3$ (HS MC) even though $\nu_{\min}^{\rm HS} < \nu_{\min}^{\rm MK}$ at every fixed $\widehat\varphi$.
   - **Low-$d$ Newtonian MD & $d \approx 6$ Crossover (`src/edmd_dim_sweep.cpp`):** Finite-$d$ Newtonian MK obeys $\widehat\varphi_{\rm nf}^{\rm MK,Newt}(d) = 1.520 - 2.157/d$, converging directly to the exact DMFT limit $1.51(2)$. In $d = 3\text{--}5$, momentum-conserving hydrodynamic vortex backflow ($D/D_E = 1.25, 1.12, 1.04$) lifts $\widehat\varphi_{\rm nf}^{\rm HS,Newt}$ above MK (proved by both non-monotonic $\text{MK}(\Lambda)$ rise at $\Lambda = 0.15\sigma$ and Andersen thermostatting dropping $\widehat\varphi_{\rm nf}^{\rm HS}(3)$ from $1.16$ to $0.87$). Because vortex backflow decays $3400\times$ from $d=3$ to $d=11$, Newtonian MK overtakes HS at $d \approx 6$ before both converge toward $1.51$ as $d\to\infty$.

3. **Weak Dimensional Variation Across $d = 4\text{--}11$ & Asymptotic Crossover Prediction (`proof.md`, Section 3).**
   - The exact 3-body virial/ring amplitude $A_3(d) = \frac{d}{2} B_3/B_2^2 = d\,I_{3/4}(\frac{d+1}{2}, \frac{1}{2})$ is **non-monotonic**: it peaks at $d = 5$ ($1.0352$), stays flat within $[0.88, 1.04]$ across $d = 4\text{--}9$, and dips to $0.7552$ at $d = 11$ — directly matching both the flat plateau $\widehat\varphi_{\rm nf}^{\rm HS} \approx 1.30\text{--}1.36$ across $d = 4\text{--}9$ and the downturn to $1.18(4)$ at $d = 11$ in `arXiv:2111.13749`.
   - With asymptotic decay length $d_{\rm dec} = 2/\ln(4/3) = 6.952$, the crossover to the $d\to\infty$ regime occurs over **$d_* \approx 15\text{--}35$** (where Brownian/MC HS declines toward $\approx 0.85\text{--}0.94$ while Newtonian HS climbs toward $1.51(2)$).

## Repository Contents

- `proof.md` — Complete mathematical proofs, surgical decompositions, numerical tables, and verified bibliography.
- `verify_all.py` — Self-contained 5-suite verification harness (analytical theorems, exact Laplace inversion, live C++17+OpenMP $d\to\infty$ Newtonian DMFT, dimensional scaling & MK replica solver, $d$-dimensional HNC & 5-way Brownian MCT factorization, and live C++17+OpenMP surgical MC and EDMD benchmarks).
- `verification_output.txt` — Recorded deterministic output of `python3 verify_all.py` (all checks passing).
- `log.md` — Chronological derivation, simulation, and debugging log.
- `src/` — Standalone C++17+OpenMP numerical solvers (`dmft_hsn.cpp`, `mc_surgical.cpp`, `mc_hs_eq.cpp`, `edmd_dim_sweep.cpp`).
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported from the session transcript.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Quick Verification

Full 5-suite verification (Python 3 + NumPy + SciPy + `g++`/`clang++` with OpenMP):

```bash
python3 verify_all.py
```

Pure Python/SciPy verification (Suites 1–4 without compiling `src/*.cpp`):

```bash
python3 verify_all.py --no-cpp
```
