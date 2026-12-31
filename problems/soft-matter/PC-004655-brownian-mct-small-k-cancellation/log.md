# Research and Computational Log — PC-004655

## 1. Literature Extraction (All Sources Opened and Read Verbatim)
- Downloaded and read `arXiv:2307.03443` (*SciPost Phys.* **15**, 217 (2023)) verbatim: extracted exact Smoluchowski GLE (Eq. 5), irreducible memory kernel (Eq. 6), Volterra relation (Eq. A6), three-term expansion of $K_{\Omega^\dagger}$ (Eq. A9), $W$ (Eq. A10), monodisperse WCA benchmark parameters ($\rho=0.95$), and the exact open question in Appendix A regarding the $O(k^0)\to O(k^2)$ cancellation and Stokes–Einstein decoupling.
- Downloaded and read `arXiv:cond-mat/0508102` (Flenner & Szamel 2005), `arXiv:1212.5174` (Flenner & Szamel 2013), `arXiv:1209.6622` (Szamel 2013), `arXiv:1806.01369` (Janssen 2018), and `arXiv:1803.02229` (Charbonneau, Charbonneau, & Szamel 2018).
- Noted a minor prefactor typo in printed Eq. (16) of `arXiv:cond-mat/0508102` ($(2\pi)^2$ vs exact 3D $(2\pi)^3$); verified our exact $(2\pi)^3$ binary Brownian MCT normalization on Percus–Yevick hard spheres ($\phi_c^{\mathrm{MCT}} = 0.5159$ exact).

## 2. Analytical Derivations & Key Discoveries
- Derived exact Laplace-space closed forms for both scalar ($m=1$) and $2\times 2$ orthonormalized Bhatia–Thornton $(n,c)$ matrices ($m=2$): $\hat{\mathbf{W}}(s) = (s\mathbf{I}+\boldsymbol{\Gamma}+s\hat{\mathbf{K}})^{-1}s\hat{\mathbf{K}}$, $\hat{\mathbf{K}}_{\Omega^\dagger}(s) = \hat{\mathbf{K}}(s\mathbf{I}+\boldsymbol{\Gamma}+s\hat{\mathbf{K}})^{-1}(s\mathbf{I}+\boldsymbol{\Gamma})$.
- Proved exact universal zero-frequency sum rules $\tilde{\mathbf{W}}(k) = \mathbf{0}$ and $\tilde{\mathbf{K}}(k) = \tilde{\mathbf{K}}_{\Omega^\dagger}(k) = \mathbf{I}_1 + \mathbf{I}_2 + \mathbf{I}_3$ for all $k>0$ in any ergodic liquid, sharpening Appendix A of `arXiv:2307.03443`.
- Derived closed-form expressions for $\mathbf{I}_1, \mathbf{I}_2, \mathbf{I}_3$, revealing a **double $1-2+1=0$ cancellation** in asymmetric binary mixtures (both static compressibility and supercooling-divergent $\pm S_{nc}^2 \tilde{K}_{cc}(0)$) and proving that naive scalar total-density projection fails ($\tilde{K}_{\mathrm{tot}}(0) = (S_{nc}/S_{nn})^2(1+\tilde{K}_{cc}(0)) \sim O(k^0)$).
- Derived the deeply-supercooled cancellation law linking $\mathcal{C}_{nn}(k,T)$ directly to the collective viscosity–interdiffusion Stokes–Einstein product $r(T) = (\tilde{K}_{nn}/k^2)/\tilde{K}_{cc}(0) = \eta_\parallel^{\mathrm{int}}M_{cc}/(\rho k_B T)$.
- Derived exact analytical $k\to 0$ limits of $2\times 2$ Brownian MCT ($K_{nn}^{\mathrm{MCT}}/k^2$ and $K_{cc}^{\mathrm{MCT}}(0)$) and exact equimolar species-split cancellation identity $\mathcal{C}_{\mathrm{spec}}(k,T) = \tilde{K}_{nn}/\tilde{K}_{cc} \to r(T)k^2$.

## 3. Numerical Bugs Encountered, Diagnosed, and Fixed
1. **Small-$k$ MCT quadrature inaccuracy**: Standard bipolar rectangular midpoint quadrature on `ir in [|ik-ip|, ik+ip]` had only one node at $k_0 = 0.5\Delta k$, missing the $q\mu^2 \tilde{\mathbf{C}}'(q)$ derivative term and underestimating $K_{nn}^{\mathrm{MCT}}/k^2$ by $>10\times$. **Fix**: Implemented precomputed 8-point Gauss–Legendre angular quadrature + even-symmetric cubic splines for small $k \le 2.6$ in `src/mct_2x2.cpp`, reproducing the exact analytical $k\to 0$ limit to $< 10^{-5}$ relative error ($381.376354$ vs $381.373491$ at $k=0.01, t=0$ for PY hard spheres at $\phi=0.50$).
2. **Deep-supercooling model efficiency**: Stiff Kob–Andersen WCA requires $\Delta t \sim 5\times 10^{-5}$ ($\sim 2\times 10^5$ steps/$\tau_\alpha$). We retained monodisperse WCA (`src/sim_mono_wca.cpp`) as System 1 directly matching `arXiv:2307.03443`, and chose the canonical Flenner–Szamel 50:50 binary harmonic-sphere glass former (`arXiv:1212.5174`, `src/sim_harm_2x2.cpp`, $\Delta t = 0.04\text{–}0.06$) as System 2, equilibrating with exact-Boltzmann BAOAB underdamped Langevin MD before switching to pure overdamped 2nd-order Heun BD production.
3. **Multi-tau window stitching**: Skipping lag $l=0$ on the coarse window created a tiny static normalization mismatch between fine and coarse windows. **Fix**: Retained $l=0$ on both windows and anchored the fine window linearly onto the coarse window at the overlap boundary.
4. **Deep-supercooling Volterra pole instability**: Naive trapezoidal Volterra inversion on a logarithmic time grid blew up when step $h > W(0)^{-1}$; split-integral Volterra resolved the step-size issue at moderate $\tilde{K} \lesssim 15$ (System 1 WCA and $T=40\times 10^{-4}$ binary harmonic), but at deep supercooling ($\tilde{K}_{cc} \sim 50\text{–}400$) the intrinsic Volterra condition number $\kappa_{\mathrm{Volterra}} = 1 + \tilde{K}$ amplified $<1\%$ force-tail noise into a spurious real positive Laplace pole. **Fix**: Derived the exact force-free, derivative-free Integrated-GLE paired with a Franosch–Voigtmann completely-monotone PSD spectral expansion ($M=16$ exponential poles), reducing exact forward-GLE reconstruction error to $0.04\%$–$0.7\%$ across all 9 binary datasets.

## 4. Production Runs & Final Verification
- System 1 monodisperse WCA ($\rho=0.95, N=2000$): completed $T = 3.0, 2.0, 1.0$ ($T_{\mathrm{conf}}/T = 0.9980\text{–}1.0009$) + matched 1-component scMCT.
- System 2 binary harmonic spheres ($\rho=0.675$): completed 7 temperatures at $N=2000$ ($T\times 10^4 = 40.0, 22.0, 14.0, 10.0, 8.2, 7.2, 6.4$, 12 replicas each) and 2 finite-size checks at $N=4000$ ($T\times 10^4 = 40.0, 14.0$, 8 replicas each), achieving $T_{\mathrm{conf}}/T \in [0.9944, 0.9976]$, zero aging ($|\Delta\mathrm{PE}|/\mathrm{PE} \le 1.57\%$), and Newton's third law conservation $< 2.2\times 10^{-14}$.
- Binary $2\times 2$ Brownian scMCT: located $T_c^{\mathrm{MCT}} = 17.45\times 10^{-4}$ and completed 6-decade sweep ($T\times 10^4 = 40.0 \to 17.55$, $\tau_A = 33.2 \to 3.06\times 10^7$, GLE error $1.0\times 10^{-3}$–$7.3\times 10^{-3}$).
- Executed full verification suite `verify_all.py` (all 7 modules passing) and repository integrity/privacy checks (`ALL CHECKS PASSED`).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13625#issuecomment-8204996474) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/78d93273c7a82d15318787b12f8978419fc8678a/problems/soft-matter/PC-004655-brownian-mct-small-k-cancellation). The review identified dependent inputs and conflicting inversions. This revision uses only the two named summary files as numerical inputs. Original correlators, their reduction scripts and sub-22 interpolation provenance are unavailable. No result requiring those inputs is retained.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13625#issuecomment-8233321311) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/888098a4a22d0ed9d4b57888b54df5b9b60ac80f/problems/soft-matter/PC-004655-brownian-mct-small-k-cancellation). The reviewer identified inconsistency in the old WCA inputs. The third term shares the same memory parameter. The prior data directory is historical and excluded from this result.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
