# Research and Verification Log — PC-90915

## Summary of Investigation Timeline (2026-12-26 UTC)

1. **Problem intake and literature verification (12:48–12:52 UTC):**
   - Read the full specification of PC-90915 (GitHub issue #7892) and directly opened and verified all primary sources: Zhang et al. (*PNAS* 2014, PMC4104919), Beratan et al. (*Acc. Chem. Res.* 2015, PMC4333612), Beratan (*Annu. Rev. Phys. Chem.* 2019, PMC6591729), Venkatramani et al. (*Faraday Discuss.* 2014), Kilgour & Segal (`arXiv:1505.00645`), and Navamani & Pavalamuthu (`arXiv:2607.15785`).
   - Verified prior submission status on GitHub (notably partial result #9116 proving $\Phi = 2N - 1$ for $\alpha \ge 4N - 2$, leaving $\alpha < 4N - 2$, sharp threshold $\alpha = 2N - 1$, FR exclusion, and complete crossover boundary classification open).

2. **Part 1 — Exact Drude–Lorentz lineshape and missing-channel audit (12:52–13:02 UTC):**
   - Initially hypothesized whether the algebraic $1/\omega$ tail of $J(\omega)$ or a hybrid classical+Drude convolution could activate the Drude one-quantum channel $\mathrm{D}$ inside the normal region $|\tilde{E}_k - \tilde{E}_j| \le \tilde{\beta}u_m$.
   - Shifted the exact FGR integral $I_{jk}(\Delta\bar{E})$ to the symmetric detailed-balance contour $t = s - i\beta\hbar/2$ and proved strict concavity of $\psi(\tau)$ on $[0, \beta\hbar/2)$ with $\psi'(\beta\hbar/2^-) = (\Delta - \lambda_{jk})/\hbar$. In the normal region $\Delta < \lambda_{jk}$, an interior saddle $\tau_* \in [0, \beta\hbar/2)$ yields a non-asymptotic upper bound completely excluding any algebraic Drude tail; in the inverted region $\Delta > \lambda_{jk}$, UV Debye–Waller suppression vanishes as $O(L^{3/2}e^{-\alpha L})$ and one-quantum emission yields $I_{\mathrm{down}} \simeq 4\lambda_{jk}\omega_c/(\hbar\Omega^3)$.
   - Confirmed both regimes via adaptive contour-shifted and Matsubara-series quadrature: normal region converges to Marcus $0.5625$ (ruling out $0.5000$), deep inverted region converges to $I_{\mathrm{down}}/I_{\mathrm{1q}} \to 1.000$ ($1.1539 \to 1.0831 \to 1.0575$).
   - Proved Lemma 1 (uniform positivity $U_b - U_j = \Theta(\sigma_E\sqrt{L}) > 0$ of every virtual intermediate bridge denominator at all Marcus saddles and relaxed equilibria), verified the exact 1D Ornstein–Uhlenbeck + Lorentzian-sink MFPT (excluding intermediate hybrid classical–Lorentzian saddles), and systematically ruled out non-Markovian hot-bridge Landau–Zener, hot-Drude, and hot-Lorentzian pathways as well as initial-state transients.

3. **Part 2 — Exact FR closed form and global exclusion proof (12:58–13:05 UTC):**
   - Derived the exact closed-form $I_{\mathrm{FR}}^{(1)}$ from the tridiagonal inverse $R^{-1}$ of $R_{jk} = \rho^{|j-k|}$, matching the benchmark $99/8 = 12.375$ at $(3,0,3,0,1)$.
   - Proved the global inclusion bound $I_{\mathrm{FR}}^{(1)} \ge \max_{1 \le j < k \le N}[\tilde{\beta}\tilde{E}_j + a_{j\to k}]$ and noticed it is sharp at $N = 4, \tilde{g} = 0, \tilde{\delta} = \frac{1}{2}\tilde{\beta}(1-\rho^2)$, establishing that strict FR exclusion relies on the dynamical prefactor gap.
   - Derived the rigorous prefactor lower bound over arbitrary detuning windows $\epsilon = \sigma_E\theta^\gamma$ ($\gamma \in [0, 1]$) combining the exact Lindblad drain cap $\Gamma_{\mathrm{A}} = V/\hbar$ with $(N-1)$-dimensional Newtonian capacity ($d = N - 1 \ge 3$), proving strict exclusion of both full $N$-site FR and partial $K$-site FR for all $N \ge 4, \rho \in [0, 1), \alpha > 0$.

4. **Part 3 — Exact $O(N^2)$ reduction, $\rho$-dependent splits, and 36-pair classification (13:00–14:04 UTC):**
   - Discovered during brute-force comparison at $N = 5$ that individual MRH class functions require Topology III (internal bridge skip $B_2^{(\mathrm{M})}$) alongside Topologies I–II to match all $2^{N-2}$ partitions identically to $< 10^{-11}$.
   - Discovered and proved two unexpected $\rho$-dependent phase-diagram splits: $\mathrm{L\text{-}SH}$ dies at $\alpha = 4$ for $\rho = 0$ (due to $A_2^{(\mathrm{M})} \equiv A_1^{(\mathrm{M})}$) versus $\alpha = 5$ for $\rho > 0$; $\mathrm{MRH}$ dies at $\alpha = N$ for $\rho = 0$ (via $\max_{2\le b\le N-2}\min(2b, 2(N-b)+1) = N$) versus $\alpha = 2N - 3$ for $\rho > 0$.
   - Proved algebraically ($8m_1 - 4 \ge 2m_1 + 1$) that all three Drude classes have empty strict interior for all $\alpha \ge 1, N \ge 4, \rho \in [0, 1)$, and proved global collapse to $\mathrm{L\text{-}SE}$ for all $\alpha \ge 2N - 1$.
   - Classified all $\binom{9}{2} = 36$ regime pairs via multi-start optimization and exact analytical exclusion theorems: 21 active fixed-$(\rho,\alpha)$ codimension-1 boundaries, 3 additional 5D $\alpha = 1$ boundaries ($(\mathrm{D\text{-}SE}, \mathrm{L\text{-}SE})$, $(\mathrm{D\text{-}MRH}, \mathrm{L\text{-}MRH})$, $(\mathrm{D\text{-}SH}, \mathrm{L\text{-}SH})$), and 12 excluded pairs (distinguishing strict-dominance vs block-argmin regions on minimax plateaus).

5. **Exact shifted-frame Padé HEOM verification (13:04–14:09 UTC):**
   - Exploited the exact donor-shifted bath displacement unitary $\hat{U}_1$ to reduce $N$ correlated Drude–Lorentz baths to $N - 1$ independent baths with identically zero initial ADOs and direct linear-solve MFPT $-\mathcal{L}_{\mathrm{HEOM}}^{-1}\vec{\rho}(0)$.
   - Diagnosed and resolved two classic HEOM numerical artifacts: (i) $K_{\mathrm{Pade}} = 0$ classical OU noise lacks Boltzmann suppression on upward gaps $\beta\Delta E \gg 1$, and (ii) single-tier Padé truncation ($D_{\mathrm{Pade}} = 1$) breaks positivity at large $\beta\Delta E$, whereas full two-tier Padé HEOM ($K_{\mathrm{Pade}} = 2, 3$, $D_{\mathrm{Pade}} = 2$) with block-diagonal-preconditioned GMRES restores exact quantum detailed balance and confirms MFPT scaling across $N = 2$ (all 4 elementary mechanisms) and $N = 4$ (`SH`, correlated `D-SH` at $\rho = 0.5$, and `D-SE` with exponential bridge-population suppression).
   - Packaged and executed the complete standalone `verify_all.py` suite.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9164#issuecomment-8106320349). Partial result on the candidate classification and the static resonance problem. The 25/11 count concerns ties with exactly two minimizing labels somewhere in parameter space. The non-strict sets also include plateaus and multiple ties. I withdraw the identification of the exact quantum exponent with the candidate, the strict exclusion of flickering resonance and the previous general threshold table. Matching dynamical bounds and access to resonant configurations remain open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
