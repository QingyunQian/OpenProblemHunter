# Research and Verification Log — PC-015885

**Problem:** `PC-015885` (`PC-15885`) — *Linearly polarized small-$x$ gluons in a saturation parton shower*
**Contributor:** Qingyun Qian

---

## 1. Primary Literature Review (Verbatim Source Verification)

All foundational and recent papers were downloaded directly from arXiv (`e-print` TeX sources) and read verbatim before formulating the equations:

1. **Shi, Wei & Zhou (`arXiv:2211.07174`):** Extracted the exact unfolded and folded GLR equations (Eqs. (3)–(11)), dimensionless normalization $N(\eta, k_\perp) = \frac{2\alpha_s\pi^3}{N_c S_\perp} G(\eta, k_\perp)$, non-Sudakov saturation form factor $\Delta(\eta, k_\perp)$, running coupling prescription (Eq. (16)), forward Monte Carlo veto/reweighting algorithm (Sec. III, App. B), and backward non-Sudakov form factor $\Pi(\eta_{i+1}, \eta_i; k_{\perp,i+1})$ (Sec. IV).
2. **Shi, Wei & Zhou (`arXiv:2307.04185`):** Extracted the kinematic-constraint extension (Sec. II) and the joint two-stage CSS-RGE + GLR Monte Carlo resummation algorithm (Sec. III, Eqs. (24)–(38)).
3. **Metz & Zhou (`arXiv:1105.1991`) & Dominguez, Qiu, Xiao & Yuan (`arXiv:1109.6293`):** Extracted the exact MV WW and dipole correlators, the exact dipole identity $xh_{1,D}^{\perp g} = xG_D$, the Mulders–Rodrigues positivity bound $|xh_1^{\perp g}| \le xG$ (normalizing $x h_1^{\perp g} = \frac{1}{2} x h_{1,\mathrm{MZ}}^{\perp g}$), and the $\gamma^*_{L,T} A \to q\bar{q} + X$ and $p A \to \gamma^* q + X$ azimuthal $\cos(2\phi)$ cross sections.
4. **Dominguez, Mueller, Munier & Xiao (`arXiv:1108.1752`), Dumitru, Lappi & Skokov (`arXiv:1508.04438`), Marquet, Roiesnel & Taels (`arXiv:1710.05698`):** Extracted the quadrupole/WW small-$x$ evolution, the $(N_\parallel, N_\perp)$ spectral decomposition (`1710.05698` Eq. (43)), the massive heavy-quark pair DIS cross section (`1710.05698` Eqs. (A.5)–(A.6)), and the JIMWLK geometric-scaling behavior of $r_{\mathrm{WW}}(\eta, k_\perp/Q_s(\eta))$.
5. **Caucal, Iancu, Salazar & Yuan (`arXiv:2510.08454`) & Caucal & Salazar (`arXiv:2610.26004`):** Verified `arXiv:2610.26004` is live (`HTTP 200`), confirmed the exact small-$x$ asymptotics $h_1^\perp \sim x^{-1-4\bar{\alpha}_s\ln 2}$ (`2610.26004` Table 1), the exact momentum-space $g^*\to g^*_L g$ splitting kernel (`2510.08454` Eq. (B.6)), and the exact momentum-space polarized CSS equation (`2510.08454` Eq. (B.9)).

---

## 2. Key Theoretical & Numerical Diagnostic Catches

During first-principles derivation and prototype testing, **five** subtle physics and numerical issues were caught and resolved cleanly:

1. **Small-$x$ BFKL Intercept Pitfall (Pure $\cos(2\Delta\phi)$ vs Eikonal Radiative Polarization):**
   - *Catch:* Naively projecting the scalar BFKL real-emission kernel onto $\cos(2\Delta\phi) N_H$ gives the $m=2$ conformal spin intercept $\chi_2(1/2) = 4(\ln 2 - 1) \approx -1.227 < 0$, causing $N_H$ to decay exponentially even in the dilute tail — contradicting `arXiv:1109.6293`, `arXiv:2510.08454`, and `arXiv:2610.26004` Table 1.
   - *Resolution:* Imposing exact IR cancellation ($\alpha(0)=1, \beta(0)=0$), CP contractivity ($|\alpha| + |\beta| \le 1$), and the eikonal dilute/dipole fixed point ($\alpha + \beta = 1$) uniquely selects positive radiative polarization transfer $\alpha(\Delta\phi) = \cos^2(\Delta\phi)$, $\beta(\Delta\phi) = \sin^2(\Delta\phi)$, which preserves the exact BFKL Pomeron intercept $4\bar{\alpha}_s\ln 2$ while driving radiative linear polarization ($1 - N_H/N \sim e^{-2\bar{\alpha}_s\eta}$) at $k_\perp \gg Q_s(\eta)$. Meanwhile, $\alpha = \cos(2\Delta\phi), \beta = 0$ is exact for the hard-scale CSS stage (`arXiv:2510.08454` Eq. (B.9)) and is also validated as a signed-weight stress test (Suite 6).
2. **Mulders–Rodrigues Positivity Violation in Naive Logarithmic MV Initial Conditions:**
   - *Catch:* Initial prototype using the leading-logarithmic MV ansatz $\ln(e + 1/(\Lambda r))$ yielded $r_{\mathrm{WW}}(0, 5\text{ GeV}) = 1.042 > 1$, violating $|N_H| \le N$ by $4.2\%$ because the leading-log substitution breaks Bochner positive-definiteness of the Hessian.
   - *Resolution:* Replaced with the exact IR-regulated MV covariance $\Gamma(r) = \frac{Q_{s0}^2}{2m^2}[1 - mr K_1(mr)]$ and proved Lemma 1 (Bochner–Schoenberg–Schur strict positivity), guaranteeing $0 < N_{H,\mathrm{WW}}^{\mathrm{MV}} < N_{\mathrm{WW}}^{\mathrm{MV}}$ strictly for all $k_\perp > 0$ (verified: $0.2938 \to 0.9981$, monotonically approaching $1^-$ from below).
3. **Exact Local Radon–Nikodym Forward Weight & Exact Unit-Weight Backward Telescoping:**
   - *Catch:* In `arXiv:2211.07174` Eq. (19), the forward reweighting factor was written as an interval average over $[\eta_i, \eta_{i+1}]$, which only matches the exact Radon–Nikodym derivative when $N$ is constant on the interval.
   - *Resolution:* Derived the exact local Radon–Nikodym weight $W_{\mathrm{unpol}}^{\mathrm{exact}}(\eta_m; k_{m-1}, k_m) = \frac{\bar{\alpha}_s(k_m^2)\ln(P_\perp^2/\mu^2)}{\bar{\alpha}_s(k_{m-1}^2)[\ln(k_{m-1}^2/\mu^2) + N(\eta_m, k_{m-1})]}$ (Theorem 2), and proved exact telescoping of the backward non-Sudakov measure to unit unpolarized weight (`ESS = 100%`) at any $(\eta_{\mathrm{hard}}, \mathbf{k}_{\mathrm{hard}})$ (Theorem 3), eliminating the running-coupling forward variance blow-up (`ESS_G = 0.0068` in forward at $\eta=4$ vs `ESS = 1.000`, `chi2/dof = 1.12`, `max_rel_err = 0.133%` in backward!).
4. **Monte Carlo Detection of a $0.16\%$ Unsplit PDE Quadrature Aliasing Error at $k_\perp = 18\text{ GeV}$:**
   - *Catch:* In the second prototype, Backward MC agreed within $\sim 1\sigma$ for all $k_\perp \le 10\text{ GeV}$ but differed from the unsplit-quadrature PDE at $k_\perp = 18\text{ GeV}$ by $-0.00150$ ($0.16\%$, $z = -6.19$). Diagnosis revealed that at $k_\perp = 18\text{ GeV}$, the narrow IR peak $q = |\mathbf{k}_\perp + \mathbf{l}_\perp| \sim 0.25\text{ GeV}$ around $l_\perp \approx k_\perp$ has width $\Delta\ln l \approx 0.055$, aliasing against an unsplit 96-node $\ln l$ quadrature.
   - *Resolution:* Split the PDE $\ln l$ integral at $l = k_i$ into $[\ln\mu, \ln k_i]$ and $[\ln k_i, \ln P_\perp]$ (64 Gauss–Legendre nodes each, clustering quadratically at $l = k_i$). The PDE value shifted from `0.90367` to `0.90205` (converged to `1.88e-05` against $96\times 128$), immediately bringing the Backward MC comparison to $z = +1.02$ ($0.024\%$ relative error!).
5. **General Non-Monotonic $O(1)$ RMQ Envelope & `std::exp` Loop Optimization:**
   - *Catch:* For the genuine non-monotonic MV dipole initial condition (peaking around $k_\perp \sim 1.1\text{ GeV}$), a monotonic upper bound at $q_{\min}$ is invalid; furthermore, recomputing `std::exp` inside the 32-bin envelope loop added billions of transcendental evaluations.
   - *Resolution:* Built an $O(1)$ Range-Maximum Query (RMQ) sparse table per rapidity/scale slice plus precomputed bin edges `l_edge[33]`, guaranteeing exact conditional $\mathbf{l}_\perp$ sampling for arbitrary (monotonic or non-monotonic) distributions.

---

## 3. Verification Execution Record

Executed the self-contained 8-suite verification script `verify_all.py` (compiled C++17+OpenMP engine, ~35M total simulated parton cascades across fixed coupling, dipole invariant, running coupling, signed $\cos(2\Delta\phi)$ kernel, joint two-stage CSS+GLR, and 6 exclusive EIC $\gamma^*_{L,T} A \to q\bar{q}, c\bar{c} + X$ channels). Full stdout recorded verbatim in `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13793#issuecomment-8207060701) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/d7fc7f62d44b6ce2a2efd2a21f0471345cd1f2c5/problems/high-energy/PC-015885-linearly-polarized-saturation-shower). The review supplied an alternative kernel and flagged the mismatch between the two computed curves. The new comparison uses the actual BK grid saturation scales, and the revised tail prescription enforces matching explicitly.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13793#issuecomment-8232573074) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/da0930ab187310a05074d8f00b8db3acd9c36716/problems/high-energy/PC-015885-linearly-polarized-saturation-shower). The earlier six-point metric omitted three momentum ratios and a matching window broke real-virtual cancellation. The following gives all points and the flow equations.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
