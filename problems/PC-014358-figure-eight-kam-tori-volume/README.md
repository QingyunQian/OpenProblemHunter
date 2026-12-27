# PC-14358 (`PC-014358`): Certified Volume of Invariant Two-Tori Near the Equal-Mass Figure-Eight Orbit

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Main Result

In the canonical linear coordinates $\zeta = (\zeta_{q,1}, \zeta_{q,2}, \zeta_{p,1}, \zeta_{p,2}) \in \mathbb{R}^4$ in which the linear part $DF(x_*)$ of the full-period four-dimensional symplectic return map $F = P^3$ at the equal-mass, zero-angular-momentum figure-eight orbit ($G = m_1 = m_2 = m_3 = 1$, $h = -1.292970857$) is a product of two rotations, the Euclidean ball $B_r = \{ \|\zeta\|_2 \le r \}$ is canonically unique, and for every radius $0 < r \le r_0$ with
$$r_0 = 10^{-63}, \qquad c(r) = 1 - 1.5 \times 10^{12}\, r^{1/5},$$
real-analytic $F$-invariant two-tori carrying minimal quasiperiodic motion and contained strictly inside $B_r$ occupy at least fraction $c(r)$ of $\mathrm{vol}_4(B_r) = \frac{\pi^2}{2} r^4$, with $c(r_0) > 0.623 > 0$ and $\lim_{r \to 0^+} c(r) = 1$.

## Proof Architecture

1. **Exact one-sixth-period symplectic factorization ($F = P^3 = G_6^6$):** Exploiting the commuting spatial reflection and cyclic particle permutation $\mathcal{S}_6 = R \circ \sigma_{(3,1,2)}$, which preserves $H$ and $M = 0$, reverses signed triangle area, and restricts on $\Sigma^-_{\mathrm{ord}}$ to the exact integer symplectic matrix $S_6(q_1, q_2, p_1, p_2) = (q_2, q_2 - q_1, p_1 + p_2, -p_1) \in \mathrm{Sp}(4, \mathbb{Z})$, we factor $F = P^3 = G_6^6$ with $G_6 = S_6 \circ \Phi_1$. Every $G_6$-invariant Diophantine two-torus in $B_r$ is an $F$-invariant quasiperiodic two-torus, and $DG_6(x_*)$ and $DF(x_*)$ share the exact same canonical ball $B_r$.
2. **Computer-assisted certification (`mpmath.iv`, outward-rounded interval arithmetic):**
   - Krawczyk fixed-point certification of $x_* \in X_* = x_{\mathrm{mid}} + [-10^{-21}, 10^{-21}]^4$.
   - 20-ray univariate degree-3 jet polarization certifying $DG_6, D^2 G_6, D^3 G_6$, ellipticity, order-4 Birkhoff non-resonance, symplectic eigenbasis $M \in \mathrm{Sp}(4, \mathbb{R})$, exact polynomial Birkhoff flows $\Phi_{\mathrm{BNF}} = \varphi_1^{W_3} \circ \varphi_1^{W_4}$, and non-degenerate symmetric twist matrix $B = B_{G_6}$ ($\det B \in [-16.8577465, -16.85765507]$, matching Kapela–Simó $\det D_F \in [-15.373, -15.372]$).
   - 64-step complex-polydisk QR-Lohner Taylor ODE enclosure on $D_{5 \times 10^{-5}}$ plus complex Banach contraction for the holomorphic return time $\tau(\zeta)$, yielding a certified 1D Cauchy fourth-order remainder $\widetilde C_4 \le 1.89194 \times 10^{16}$.
3. **Self-contained quantitative real-analytic generating-function KAM theorem & elementary volume bound:** Complete from-scratch proof in `proof.md` with explicit 2D Fourier bounds ($\tau = 3$), exact single-step generating-function cancellation identity, uniform $\lambda(r) = (r/r_0)^{1/2}$ inductive scaling, elementary global injectivity of $\Phi_j$ and $\hat\omega_k$, strict containment of every torus inside $B_r$, and classical change-of-variables Lebesgue measure bound.

## Contents

- `proof.md` — Complete, self-contained mathematical proof (zero black-box KAM constants).
- `verify_all.py` — Standalone Python/`mpmath.iv` outward-rounded verification script (zero caches, runs all 6 certification stages + independent `DOP853` sanity checks + negative controls).
- `verification_output.txt` — Exact stdout transcript of `python3 verify_all.py`.
- `log.md` — Chronological derivation and verification engineering log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory.
- `SHA256SUMS` — SHA-256 checksums of all committed files.

## Reproducing the Verification

```bash
python3 verify_all.py
```

Requires Python 3 with `mpmath`, `numpy`, and `scipy`.
