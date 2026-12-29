# PC-007977: Isometric On-Shell Color–Kinematics for Spinning Fields

Complete constructive extension of the symmetric-space isometric-frame formalism (`arXiv:2201.05147`) to spin-1 (Yang–Mills) and spin-2 (Einstein gravity) fields across general curved symmetric spacetimes $\mathcal{M} = G/H$, with $\mathrm{AdS}_{d+1}$ correlators as the explicit test case.

## Main Results

1. **Universal Spinning Isometric Frame & Casimir Theorem (Proposition 1, Theorem 1, Proposition 2):**
   - On **every** symmetric spacetime $\mathcal{M} = G/H$, the quadratic Killing Lie derivative Casimir $\mathbb{D}^2 = g^{AB}\mathcal{L}_{K_A}\mathcal{L}_{K_B}$ equals the exact Maxwell–Yang–Mills operator $\nabla^2 A_\mu - R_\mu{}^\nu A_\nu$ for spin 1 (with zero mass shift $\mathsf{M}_1^2 = 0$, even on non-Einstein symmetric spaces!) and the exact Lichnerowicz operator $\Delta_L h_{\mu\nu} = \nabla^2 h_{\mu\nu} + 2 R_{\mu\alpha\nu\beta} h^{\alpha\beta} - R_\mu{}^\alpha h_{\alpha\nu} - R_\nu{}^\alpha h_{\mu\alpha}$ for spin 2.
   - Five symmetric-space Cartan identities yield exact, $x$-independent isometric translation rules for physical-contracted derivatives, free-index derivatives (exact $+F_{AC}{}^B$ isotropy cancellation), metric-contracted derivative pairs (exact $\frac{1}{2}$-weighted isotropy subtraction), and Riemann curvature contractions ($R_{\mu_1\mu_2\mu_3\mu_4} = F_{A_1 A_2 B} F_{A_3 A_4}{}^B K_{\mu_1}^{A_1} K_{\mu_2}^{A_2} K_{\mu_3}^{A_3} K_{\mu_4}^{A_4}$).
2. **Yang–Mills Isometric Representation, Gauge Ward Identity, and Exact Kinematic Jacobi Identity (Theorems 2 & 3):**
   - The tree-level 4-point Yang–Mills correlator on **every** symmetric space $G/H$ has an exact isometric cubic representation with propagators $1/\mathbb{D}_{ij}^2$ and cubic vertex operator $\mathbb{V}_{12}^{B}{}_{A_1 A_2}$ carrying an exact $+2 F_{A_1 A_2}{}^B$ curvature correction.
   - Under pure-gauge shifts $A_4^B = -\mathbb{D}_4^B \Lambda_4$ ($\mathbb{D}_4^2 \Lambda_4 = 0$), which have zero $\mathfrak{h}_x$-leakage, the color-ordered correlator vanishes identically as an exact total divergence $\int_{\mathcal{M}} dV_x\,\nabla_\mu W^\mu = 0$.
   - **Kinematic Jacobi Identity (Zero Curvature Obstruction):** On **every** symmetric space $G/H$ (flat, $\mathrm{AdS}_{d+1}$, $\mathbb{CP}^n$, $S^2(R_1)\times S^2(R_2)$), the Feynman-gauge 4-point Yang–Mills numerators satisfy the exact pointwise identity $\mathcal{I}_s^{\mathrm{sym}} + \mathcal{I}_t^{\mathrm{sym}} + \mathcal{I}_u^{\mathrm{sym}} \equiv \nabla_\alpha J_{\mathrm{Jac}}^\alpha$ with $J_{\mathrm{Jac}}^\alpha = 2\sum_{\sigma\in S_4}\mathrm{sgn}(\sigma) A_{\sigma(1)}^\alpha A_{\sigma(2)}^\beta A_{\sigma(3)}^\gamma \nabla_\beta A_{\sigma(4),\gamma}$ (all Riemann curvature terms cancel independently by the First Bianchi Identity), directly implying $(\widehat{\mathbb{N}}_s^{\mathrm{Feyn}} + \widehat{\mathbb{N}}_t^{\mathrm{Feyn}} + \widehat{\mathbb{N}}_u^{\mathrm{Feyn}})\Delta_4 = 0$ and the fundamental isometric BCJ relation $\mathbb{D}_{12}^2 \mathcal{A}_4^{\mathrm{YM}}(1,2,3,4) = \mathbb{D}_{13}^2 \mathcal{A}_4^{\mathrm{YM}}(1,3,2,4)$.
3. **Explicit $\mathrm{AdS}_{d+1}$ Test Case (Theorem 4):**
   - Exact pointwise elimination of all bulk embedding coordinates $X^M$, expressing $\widehat{\mathbb{N}}_s^{\mathrm{AdS}}$ purely in terms of boundary spin-raising operators $\mathcal{E}_i^M$ and $SO(d+1,1)$ generators $L_i^{MN}$ acting on the single uniform scalar contact integral $D_{d-1,d-1,d-1,d-1}$ with exact curvature-contact shift $+\frac{4}{L^2}[(\mathcal{E}_1\cdot\mathcal{E}_3)(\mathcal{E}_2\cdot\mathcal{E}_4) - (\mathcal{E}_1\cdot\mathcal{E}_4)(\mathcal{E}_2\cdot\mathcal{E}_3)]$, plus exact proof of vanishing Poincaré boundary flux ($z^{3d-2}$, $z^{-(5d-2)}$, and near-insertion $\epsilon^{2d-1}$) for all $d \ge 2$.
4. **Spin-Two Gravity: Constructive Representation & Five Exact Obstructions (Theorems 5 & 6):**
   - **Constructive Theorem 5:** On every Einstein symmetric space ($R_{\mu\nu} = \lambda g_{\mu\nu}$, including all irreducible symmetric spaces), both 3-point and 4-point Einstein–Hilbert graviton correlators admit an exact intrinsic isometric representation with unified de Donder Casimir propagator $(\mathbb{D}_I^2 + 2\lambda)^{-1}\Pi_{\mu\nu,\rho\sigma}^{\mathrm{dD}}$, exact contracted-Bianchi elimination of free-index second derivatives, and exact curvature potentials $\mathcal{L}_{\mathrm{EH}}^{(3),\mathrm{pot}} = -\frac{2}{3}\lambda\mathrm{Tr}(h^3)$ and $\mathcal{L}_{\mathrm{EH}}^{(4),\mathrm{pot}} = \lambda(\frac{3}{4}\mathrm{Tr}(h^4) - \frac{3}{16}(\mathrm{Tr}(h^2))^2)$.
   - **Five Exact Obstructions (Theorem 6):** (I) Non-Einstein symmetric-space obstruction ($R_{\mu\nu} \neq \lambda g_{\mu\nu}$); (II) non-zero curvature Casimir shift $\mathbb{D}_i^2 h_i = -2\lambda h_i$ and deformed Mandelstam sum rule $\sum \mathbb{D}_{ij}^2 = -8\lambda$; (III) off-shell $\mathfrak{h}_x\otimes\mathfrak{m}_x$ Cartan-involution leakage of linearized diffeomorphisms $-\mathbb{D}_i^{(B}\xi_i^{C)}$ and unreduced second derivatives; (IV) curvature potentials, wavefunction squaring failure ($\Delta(A\otimes A)=2(d-1)\neq d$ for $d\neq 2$), and de Donder trace-mode / dilaton mass mismatch ($m_h^2 = -2\lambda \neq 0$); (V) $\mathrm{AdS}_{d+1}$ pure-isometry 3-point differential double-copy conservation obstruction for all $d \ge 3$ (vs exact conservation at $d=2$).

## Files

- [proof.md](proof.md): Full self-contained mathematical derivation of Propositions 1–2 and Theorems 1–6, background classification table, and verified references.
- [verify_all.py](verify_all.py): Self-contained 7-suite symbolic (SymPy) and high-precision numerical (NumPy + 35-digit mpmath) verification script.
- [verification_output.txt](verification_output.txt): Complete verbatim output of `python3 verify_all.py`.
- [log.md](log.md): Chronological derivation and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the live session transcript.
- [SHA256SUMS](SHA256SUMS): SHA-256 integrity manifest for all tracked files.

## Reproduction

```bash
python3 verify_all.py
```
Requires Python 3 with `sympy`, `numpy`, and `mpmath`.
