# Investigation & Verification Log — PC-002837

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 5 sources on `PC-002837`: Zhang et al. (`arXiv:2609.01239`, posing paper), Benzaouia–Stone–Johnson (`arXiv:2206.12969`), Ji et al. (*Nat. Commun.* **14**, 8304, 2023), Darcie–Aitchison (`arXiv:2411.18720`), and Uemura–Takata–Notomi (`arXiv:2509.01062`).
2. **Exact Codimension, Jordan Inheritance, & Stability Classification (Theorems 1–4):**
   - Proved the codimension $2(m-1)$ / $m-1$ dichotomy via the Implicit Function Theorem (Theorem 1).
   - Proved the $M$-mode Jordan-chain inheritance theorem producing an exact $m\times m$ zero-eigenvalue Jordan block in $\mathcal{J}$ for all real-coupled autonomous $\mathcal{PT}$ lasers, analytically explaining Benzaouia et al.'s quartic divergence and deriving exact pitchfork/SNIC center-manifold normal forms for Darcie–Aitchison and Uemura–Takata–Notomi (Theorem 2).
   - Derived exact 2-mode autonomous hyperbolicity conditions, exact Class-B Hopf threshold $\gamma_{\mathrm{eff}} > 2\alpha\kappa_I$, unconditional sum-of-squares Class-B stabilization via instantaneous asymmetric Kerr + slow carrier saturation, and exact separation of SNIC bifurcations from self-induced EPs (Theorem 3).
   - Proved exact driven-dimer Routh–Hurwitz stability conditions, balanced-$\mathcal{PT}$ pure-Kerr no-go, and Bogoliubov nonlinear order doubling to an exponentially stable $4\times 4$ $\mathcal{J}$-$\mathrm{EP}_4$ (Theorem 4).
3. **Tomographic Identification & Constructive 2-Mode / 3-Mode Models (Theorems 5–6):**
   - Constructed all four quadrants of the ($H_{\mathrm{opt}}$ vs $\mathcal{J}$) taxonomy via explicit 2-mode examples and proved the Signal–Idler Subtraction Law $H_{\mathrm{opt}}(\mathbf{I}^*, \mathbf{n}^*) \equiv \mathcal{M}_{ss}(\sigma) - \mathcal{M}_{si}(\sigma) D_\phi^{-2}$ for site-intensity-dependent coupled-mode systems using phase-resolved $2M\times 2M$ probe measurements and known steady-state modal phases (Theorem 5).
   - Verified 6 exponentially stable models (including 3-mode driven and autonomous $\mathrm{EP}_3$) over 700 finite-perturbation ODE integrations plus 4 counterexamples (Theorem 6).

## Independent Audit & Replay

- Verified all 5 citations verbatim against the opened arXiv sources and Nature Communications article, with zero unverified journal refs or `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py` from scratch: all 47 symbolic and numerical checks passed (`ALL SYMBOLIC AND NUMERICAL VERIFICATION CHECKS PASSED (100%)`).
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
