# Research & Verification Log — PC-011071

## 1. Primary Literature Verification
- Downloaded, opened, and verified all seven core SALT references (`arXiv:0805.4496`, `arXiv:0805.4497`, Yale PhD Thesis `LiThesis.pdf`, `arXiv:cond-mat/0605673`, `arXiv:cond-mat/0610229`, `arXiv:0811.3542`, and `arXiv:1008.0628`).
- Verified the exact 2D scalar SALT equations (both full non-SVEA and SVEA), the complex-symmetric biorthogonal constant-flux (CF) normalization $\int_{\mathcal{D}} \varepsilon_c \varphi_m \varphi_n\,d^2x = \delta_{mn}$, the variational polar FD stencil (Li Ge Thesis Sec. 3.4, Eqs. 3.31–3.51), the continuous uniform-disk Bessel–Hankel CF Galerkin basis (Li Ge Thesis p. 55), and the exact conjecture in Türeci et al. (*Science* 320, 643, 2008, p. 5; *Nonlinearity* 22, C1, 2009, p. 17).

## 2. Dual-Engine 2D SALT Solver Development & Obstacles Resolved
- **Woodbury Polar FD acceleration:** Naive assembly of the dense outer-ring outgoing Hankel DtN block stalled sparse LU factorization; reformulating the DtN operator as a rank-$(2m_{\mathrm{cut}}+1)$ Woodbury update around a fixed sparse 5-point polar stencil enabled LU reuse across $k$ and achieved biorthogonality error $1.48\times 10^{-12}$.
- **Vectorized analytical Bessel–Hankel root finder:** Replaced serial complex root finding with vectorized analytical-derivative complex Newton using the exact Bessel ODE, achieving ~1000× speedup and $2.77\times 10^{-12}$ biorthogonality on disordered disks.
- **Nonlinear multimode SALT convergence:** Pure Schur/Hellmann–Feynman fixed-point iteration oscillated at strong avoided crossings, and amplitude-parameterized ($r_\mu$) Newton suffered a pitchfork Jacobian singularity as $r_\mu \to 0$. Switching to log-intensity ($u_\mu = \log p_\mu$) Type-II Anderson-DIIS with gauge-fixed trivial-solution elimination (Li Ge Eq. 4.9) plus intensity-parameterized ($p_\mu = r_\mu^2$) Shamanskii analytical-Jacobian coupled Newton achieved $10^{-12}\text{--}10^{-15}$ nonlinear residuals and verified interacting-threshold stability ($\max_{\text{non-lasing}} D_0\lambda \le 1.00$).
- **Finite-window Bessel-CF truncation pitfall on high-contrast scatterers:** For strong-contrast diffusive disks ($n_s = 1.4\text{--}1.6$), narrow-window Bessel-CF projection produced spurious narrow-$\kappa$ modes ($\kappa_{\min} \sim 0.02$). Cross-checking with the zero-truncation `PolarCFEngine` eliminated this artifact completely ($\kappa_{\min} = 0.21\text{--}0.49 > \gamma_\perp$) and confirmed exact 2D real-space Maxwell–Bloch PDE residuals down to $7.99\times 10^{-3}$.

## 3. Analytical Discovery & Independent Verification
- Derived **Theorem 1** (exact non-SVEA & SVEA algebraic identity for $k_\mu^{(c)}$, verified to $\le 5.5\times 10^{-13}$), **Corollary 1** (uniform $\kappa/(\kappa+\gamma_\perp) < 1$ saturation bound and $O(1/(k_a R))$ decay of the non-SVEA curvature shift), **Theorem 2** (gain-bandwidth & decay-rate-spread floor $|\Delta k_\mu^{(0)}|/\gamma_\perp = \Theta(1)$), and **Theorem 3** (Petermann–self-averaging cancellation $K_m/\sqrt{N_{\mathrm{cell}}} = O(\min(1, \ell_t/R))$, multimode SHB smoothing $\propto 1/\sqrt{N_{\mathrm{act}}}$, exact biorthogonal Parseval identity verified to $1.23\times 10^{-16}$, and absence of small denominators $|k_\mu - k_n^\mu| \ge \kappa_n^\mu$).
- Executed full multi-regime 2D SALT scaling sweeps across $k_a R = 10\text{--}90$ (quasi-ballistic 6-seed open ensembles, exact Science 2008 parameters FULL vs SVEA, Polar FD strong-scattering diffusive disks $\ell_t/R = 0.84 \to 0.28$, Li Ge Fig. 7.8 benchmark, high-pump $P \le 6$, $\kappa/\gamma_\perp \in [1.2, 10.4]$, $N_{\mathrm{CF}} = 24 \to 72$ basis convergence, exact $k_\mu$-dependent CF basis audit, and asymptotic non-Hermitian RMT SALT).
- Verified every core claim end-to-end with the standalone pure-CPU `verify_all.py` suite (6/6 checks passing; verbatim log recorded in `verification_output.txt`).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15264#issuecomment-8229974581) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/357cfc93e91ccb46631122c81df598ea0f85c8c1/problems/optics-photonics/PC-011071-leaky-disk-random-laser-shifts). I withdraw Tables 1–4 and the assertions concerning the larger disks and independent-width selection. All numerical claims here use the packaged three-case run. The bounds below keep the extra factor.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15264#issuecomment-8241934558) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/b2a907b738a1666e82d9cc463326ff950268c8d9/problems/optics-photonics/PC-011071-leaky-disk-random-laser-shifts). I withdraw all medians and counts as cavity predictions. Check 2 in the prior version froze the CF basis at the gain center. I reproduce the sensitivity found by the reviewer. The first-row identity is a rearrangement of Türeci et al. (S7). The contribution here is the sharp tolerance, its overlap certificate and a uniform error bound.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
