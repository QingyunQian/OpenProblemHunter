# PC-005322: One-Loop Dyed $\operatorname{tr}(\phi^2)$ Integrand and Massive-Tadpole Contributions to the Double Copy

Complete resolution of Physics Commons open problem **PC-005322** (extending Appendix A of `arXiv:2606.27022`).

## Main Results

1. **Complete 8-Topology Color–Kinematics-Dual Integrand:** Extends the four-topology ansatz of Appendix A of `arXiv:2606.27022` to all eight one-loop cubic topologies at $O(g^2\lambda)$—adding the external-$\phi$ bubble $(5)$, cubic massive-$H$ tadpoles $(6)$ and $(7)$, and massless gluon tadpole $(8)$. All six one-loop dual Jacobi identities and all graph symmetries hold identically; fixing the massive tadpole (equivalently via Feynman rules, the 5-point single cut, or the cubic tadpole Jacobi identity $N_6(k) = -2(\kappa+1)(k\cdot q) = -4(k\cdot q)$) uniquely locks $\kappa = c_{3,1} - c_{3,2} = 1$. Selecting $(c_{1,1},c_{1,2},c_{3,1},c_{3,2})=(-3,-1,4,3)$ gives a canonical mass-free integer CK-dual solution satisfying $N_4 = N_4^{\text{feyn}}$ identically.
2. **Regulator & On-Shell LSZ Renormalization of the 1PR Pole:** In dimensional regularization $D = 4 - 2\epsilon$ with off-shell $q^2 = m^2 + \Delta$ (and auxiliary gluon/graviton mass $\mu_g$ for explicit UV/IR separation), the bare dyed amplitude is $R_\xi$-gauge invariant for all $\Delta$. On-shell mass and LSZ renormalization ($\delta m_H^2 = \Sigma_H(m^2)$, $\delta Z_H = \Sigma_H'(m^2)$, $\mathcal{S}^{\text{OS}} = \mathcal{A}_{\text{1PI}}(m^2) + \frac{1}{2}\Sigma_H'(m^2)$) gives $\delta m_{H,\text{gauge}}^2 = \frac{2(D-1)}{D-3} A_0(m^2)$ with $\Sigma_H^{\text{gauge}\,\prime}(m^2)=0$, and $\delta m_{H,\text{grav}}^2 = \frac{2(D+1)}{D-3} m^2 A_0(m^2)$ with LSZ half-residue $+\frac{1}{2}\Sigma_H^{\text{DC}\,\prime}(m^2) = 4 m^2 B_0(m^2;0,m^2) - \frac{3}{2} A_0(m^2)$.
3. **$U(1)$ Bleaching:** Applying $\blc_q$ before internal color contraction $\cint$ eliminates Topologies $(2)$–$(8)$ and (accounting for the exact factor-of-2 non-commutativity $\cint\circ\blc_q(C_1) = 4 N_c\delta^{a_1 a_2} = 2\,\blc_q\circ\cint(C_1)$) recovers the exact one-loop $\operatorname{tr}(\phi^2)$ form factor for all $s_{12}$.
4. **Gravitational Double Copy & Tadpole Classification:** All residual parameters $(c_{1,1},c_{1,2},c_{3,2})$ drop out of $\mathcal{M}_3^{(1),\text{OS}}$; at $\kappa = 1$,
   $$\mathcal{M}_3^{(1),\text{OS}} = 4 m^4 C_0^{\text{A}}(m^2) + 8 m^4 C_0^{\text{B}}(m^2) + \frac{7D-6}{2(D-1)} m^2 B_0(m^2;0,0) + 12 m^2 B_0(m^2;0,m^2) - \left(\frac{17}{2} + \frac{4}{D}\right) A_0(m^2),$$
   verified independently against direct one-loop Feynman diagrams of the Einstein–dilaton–scalar double-copy Lagrangian $\mathcal{L}^{\text{grav}}$ (via the field redefinition $H \to H + \frac{2}{3} H^3$), all unitarity cuts (a), (b), (c), the optical theorem, physical pole residues, and Weinberg's gravitational IR theorem (zero $1/\epsilon^2$ collinear pole).

## Files

- `proof.md` — Complete self-contained derivation and proofs.
- `verify_all.py` — Independent SymPy + mpmath symbolic and numerical verification suite (35 assertions).
- `verification_output.txt` — Exact stdout of `verify_all.py` (all 35 checks passed).
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized session trace.
- `SHA256SUMS` — SHA-256 checksums of all tracked files.

## Reproducing Verification

```bash
python3 verify_all.py
```
Requires Python 3 with `sympy` and `mpmath`.
