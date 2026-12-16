# PC-90026: Exact Rational IMEX-SSP Scalar Path-Moment Verifier & Full-Domain Split Certificates

Exact rational verifier (`Python 3.10+`, pure standard library) for IMEX-SSP dual exclusion trees at stiffness $K = 1/10$ for $(4,3)$ and $(5,4)$.

## Upgrades Addressing Reviewer Feedback (#1429)

1. **Exact Bernstein/Shift Nonnegativity & Diagonal Permutation Symmetry:**
   - Replaced naive corner-wise bounding in `lower_polynomial` with an exact rational Bernstein reparameterization $\mu_r = \frac{\mathrm{lo}_r + \mathrm{hi}_r w_r}{1 + w_r}$ ($w_r \ge 0$, common denominator cleared) on bounded intervals and exact shift $\mu_r = \mathrm{lo}_r + u_r$ ($u_r \ge 0$) on unbounded intervals.
   - Added optional `"ordered_diagonals": true` mode when all root diagonal intervals are identical, exploiting diagonal permutation symmetry ($\mu_0 \le \cdots \le \mu_{s-1}$) with monotone interval tightening and validated `{"empty": true}` leaves.
   - Raised certificate limits to `65535` nodes, depth `60`, and `16 MiB`.
2. **Nontrivial Full-Domain (`all_diagonals: true`) Split Certificates Improving on `#627`:**
   - [`cert_43_r1_2.json`](./cert_43_r1_2.json): certifies **$(4,3)$ global exclusion at $r = 1/2 = 0.50 < 0.618$** (`28` leaves, `25` distinct duals, every leaf fails unsplit root `[0, null]^4`).
   - [`cert_54_r3_5.json`](./cert_54_r3_5.json): certifies **$(5,4)$ global exclusion at $r = 3/5 = 0.60 < 0.724$** (`11` leaves, `11` distinct duals, every leaf fails unsplit root `[0, null]^5`, also embedded in `--self-test`).
3. **Quantified Global Sharpness Limits:**
   - `verify.py --self-test` verifies **exact rational probability distributions** (`fractions.Fraction`, exact residual $0$) proving global feasibility of this scalar linear path-moment relaxation at **$r = 21/50 = 0.42$ for $(4,3)$** (10 atoms at $\mu = (13/25, 29/50, 3/5, 93/100)$) and **$r = 3/8 = 0.375$ for $(5,4)$** (15 atoms at $\mu = (7/25, 31/100, 8/25, 21/50, 41/50)$). Thus this scalar moment relaxation is strictly weaker than `#732`–`#959` unless strengthened by nonlinear transition-flow constraints.

## Reproduce

```bash
python3 -I verify.py --self-test
python3 -I verify.py cert_43_r1_2.json
python3 -I verify.py cert_54_r3_5.json
```
