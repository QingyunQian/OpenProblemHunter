# Work Log: PC-14494

- **Problem:** PC-14494 (`PC-014494`) — *Soft-symmetry Ward identities for self-dual $\mathrm{AdS}_4$ gravity correlators*
- **Date:** 2026-12-27 UTC
- **Contributor:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Chronological Summary

1. **Duplicate Check & Primary Literature Inspection (16:25–16:33 UTC):**
   - Checked `OpenRSI-Foundation/physics-commons` (unfiltered search for `PC-14494`, `PC-014494`, and latest 20 issues) and verified zero competing submissions.
   - Downloaded and inspected the LaTeX sources of all eight primary arXiv preprints cited in the proof:
     - `arXiv:2610.32957` (Gomez–Lipinski Jusinskas–Lipstein–Lopez-Arcos: scalar self-dual $\mathrm{AdS}_4$ gravity perturbiner, Dirichlet boundary conditions, and differential amplitude operator representation of $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$),
     - `arXiv:2609.36764` (Krishna: Dirichlet gravitons, $\mathcal{B}_{ij} = 0$, helicity-paired modes $W^p_{\bar m, m}$, and $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$),
     - `arXiv:2304.07141` (Lipstein–Nagy: light-cone $\mathrm{AdS}_4$ self-dual gravity action, metric perturbation (A.3), radially deformed bracket $\{f, g\}_*$, and mode bracket (38)),
     - `arXiv:2312.00876` (Taylor–Zhu: $\mathcal{L}_\Lambda w_{1+\infty}$ ball model),
     - `arXiv:2403.18011` (Bittleston–Bogna–Heuveline–Kmec–Mason–Skinner: $\mathfrak{g}_P$ Poincaré-patch twistorial deformation and Poisson-BF action),
     - `arXiv:2603.26459` (Strominger–Wei: $\mathrm{CFT}_3$ light-ray realization of $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$),
     - `arXiv:2411.04172` (Chowdhury–Doran–Lipstein–Monteiro–Nagy–Singh: 3- and 4-point light-cone correlators and external-leg soft operator),
     - `arXiv:2608.27731` (Heuveline–Ruzziconi–Sheta–Strominger: chiral boundary conditions for self-dual $\mathrm{AdS}_4$ gauge theory).

2. **Part 1 — Exact Lie-Algebraic Classification (16:33–16:40 UTC):**
   - Proved the exact isomorphism $\Phi(\{f, g\}_*) = \{\Phi(f), \Phi(g)\}_{(\tilde u, w)}$ via $\Phi(f) = (u - v)^{-2} f$, $\tilde u = -(u - v)^{-1}$, identifying the infinite-dimensional center $\{(u-v)^2 c(v, \bar w)\}$ and showing non-closure of Lipstein–Nagy's mode bracket (eq. (38)).
   - Proved via the Morozov–Borel–Karpelevič classification of maximal proper subalgebras of $\mathfrak{sp}(4, \mathbb{C})$ (all of codimension $\ge 3$) that $R \otimes \mathfrak{ham}(\mathbb{C}^* \times \mathbb{C})$ admits no nonzero homomorphism from $\mathfrak{sp}(4, \mathbb{C}) \cong \mathfrak{so}(5, \mathbb{C})$, establishing $\mathfrak{g}_{\mathrm{LN}} \not\cong \mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0), \mathfrak{g}_P$.
   - Constructed the explicit Darboux-swap isomorphism $\Psi_\Lambda: \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty}) \xrightarrow{\cong} \mathfrak{g}_P$ for all $\Lambda \neq 0$.
   - Proved $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0) \not\cong \mathfrak{g}_P$ intrinsically using the span of locally $\mathrm{ad}$-nilpotent elements $\mathcal{N}_{\mathrm{loc}}(\mathfrak{g})$ ($\dim = \infty$ in $\mathfrak{g}_P$ via $\mathcal{F}_0$ vs. $\dim = 3$ in $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$ via lexicographic corner growth).

3. **Part 2 — Curved Lax Pair, Complete Point Symmetry Algebra $\mathfrak{g}_{\mathrm{pt}}$, and All-Multiplicity Soft Ward Identities (16:40–16:54 UTC):**
   - Derived the exact Dirichlet-to-Neumann identity $\mathcal{M}(1^+, \dots, N^+, (N+1)^-) = \partial_z \Phi_{1\dots N}(0)$ for all $N \ge 2$ and verified exact agreement between the differential amplitude operator formulas of `arXiv:2610.32957` (through 5 points: 12 caterpillars + 3 snowflakes) and the arbitrary-$N$ perturbiner to $1.12 \times 10^{-49}$.
   - Derived and verified symbolically the exact curved twistor Lax pair $[V_1, V_2] = 0 \iff \mathcal{E}[\phi] = 0$ and the Poincaré contact 1-form restriction $\tau_\Lambda|_{L_x} = 2 z \langle d\lambda\,\lambda\rangle$.
   - Solved the complete Lie point symmetry determining equations for $\Box_{\mathbb{R}^4}\phi = z\{\!\{\phi, \phi\}\!\}_*$, obtaining $\mathfrak{g}_{\mathrm{pt}} = \{(X \in \mathfrak{sl}_2(\mathbb{C}), Y(v, \bar w), Z(v, \bar w), f_0(v, \bar w))\}$; verified automatic boundary tangency $\xi^u - \xi^v = 2 z Y_v|_{z=0} = 0$, exact Lie closure with ideals $I_0 \subset I_1$, zero linearized Weyl curvature $C^{(1)}[h(F)] \equiv 0$, homogeneous maximal parabolic $\mathfrak{p}_7 \subset \mathfrak{so}(5, \mathbb{C})$, and exact all-multiplicity ($N \ge 2$), all-order ($d \ge r$) soft Ward identities for $r = 0, 1, 2$ plus resummed finite-shift Ward identities.
   - Discovered and verified that the naive external-leg $\partial_{E_a}$ leading soft formula from `arXiv:2411.04172` breaks at 5 points (relative error $0.3251$) due to internal-line attachments, whereas our boundary-momentum operator (4.11) holds to machine precision across $\mathcal{M}_3 \to \mathcal{M}_2$, $\mathcal{M}_4 \to \mathcal{M}_3$, $\mathcal{M}_5 \to \mathcal{M}_4$, and $\mathcal{M}_6 \to \mathcal{M}_5$.

4. **Part 3 — Exact Obstructions & Restorations (16:54–16:59 UTC):**
   - Proved the exact symbolic and real-Euclidean no-go theorem for $L_+ \in \mathfrak{so}(3)$ on $\mathcal{M}_3$ against arbitrary single-leg dressings ($\left.\partial_a \partial_b H_{\mathrm{sl}}\right|_{b=a, E_3=2} = \frac{3a^3-2a^2-11a-10}{2(3a+2)^3}$ and $|\Delta(\partial_{k_{1t}}\partial_{k_{2t}} H)| = 5.04225 \times 10^{-3}$).
   - Verified exact cancellation of the $1/z$ pole in $h_{\bar w\bar w}$ yielding $h_{\bar w\bar w}|_{z=0} = -2\mathcal{M} \neq 0$, establishing that scalar Dirichlet $\Phi_P(0) = 0$ is not metric Dirichlet, while metric Dirichlet $\mathcal{B}_{ij} = 0$ annihilates pure self-duality.
   - Established the two exact boundary prescriptions realizing $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$: chiral self-dual boundary conditions $C^{(-)}|_{z=0} = 0$ (twistor Poisson-BF on Legendrian boundary lines) and standard metric Dirichlet on helicity-paired modes $W^p_{\bar m, m} = w^p_{\bar m, m} + \Lambda^{3-2p}\bar w^{3-p}_{\bar m, m}$.

5. **Independent Verification & Packaging (16:59–17:10 UTC):**
   - Assembled the self-contained 9-module verification suite `verify_all.py` (SymPy + 50-digit `mpmath`), fixed an empty-polynomial edge check in Module 2 (`if not br_ij.is_zero`), and executed the full suite in ~49s with 9/9 modules passing and zero errors.
   - Completed full proof write-up (`proof.md`), documentation (`README.md`, `log.md`), redacted session trace (`trace/session_trajectory_redacted.jsonl`), SHA-256 manifest (`SHA256SUMS`), repository CI (`scripts/check_repo.py`), strict zero-leak audit, and final live duplicate check prior to publishing.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10822#issuecomment-8143204384). The rotation test concerns a particular action and does not cover Lipstein–Nagy. Compensating transformations and nonlinear identities involving the response remain open. The chiral and exclusive restoration claims are withdrawn. Paired modes are conditional linear data only.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
