# PC-002471: Boundary Operators for Anisotropic Shells in Equal-Spin Rotating AdS Black Holes

Complete self-contained solution and independent symbolic/numerical verification suite for Physics Commons problem **PC-002471** (`PC-2471`).

## Summary of Main Results

1. **Exact Classification of Equal-Spin Myers–Perry–AdS$_{2N+3}$ Thin Shells (Theorem 1):**
   For $\mathbb{Z}_2$-symmetric Euclidean or Lorentzian gluing of two identical equal-angular-momentum Myers–Perry–AdS$_{2N+3}$ black holes ($D = 2N+3 \ge 5$, $\ell_{\mathrm{AdS}} = 1$) across a cohomogeneity-one radial thin shell $r = R(T)$ with general $U(N+1)$-invariant surface stress-energy tensor $S_{ab} = -\sigma u_a u_b + P_\psi h^2 \eta_a \eta_b + P_\perp R^2 \hat{g}_{ab}$, the three Israel junction conditions reduce to radial dynamics, covariant conservation, and the **universal anisotropy law**
   $$\frac{P_\perp(R) - P_\psi(R)}{\sigma(R)} = \frac{(N+1)(s - 1)}{(N+1) + N s} = \frac{2(N+1) M a^2}{(2N+1) R^{2N+2} + 2N M a^2}, \qquad s \equiv \frac{h(R)^2}{R^2}.$$
   Every background-independent variational worldvolume action $I_{\mathrm{shell}} = \int dT\,\mathcal{M}(R, h)$ solving this law has exact form
   $$\mathcal{M}(R, h) = F(R^{2N} h)\left(\frac{h}{R}\right)^{-\frac{2N}{2N+1}} \frac{(N+1) + N h^2/R^2}{2N+1}.$$
   In particular, no background-independent local worldvolume action yields $P_\psi \equiv 0$, while among power-law equations of state $F(v) = c\,v^{-w_{\mathrm{iso}}}$, global NEC/DEC across all squashings $s \ge 1$ requires $\frac{1}{2N+1} \le w_{\mathrm{iso}} \le \frac{2N^2-1}{N(2N+1)}$—uniquely selecting $w_{\mathrm{iso}} = 1/3$ in $D=5$ and the **unique traceless conformal interface** $w_{\mathrm{iso}} = \frac{1}{2N+1}$ in all odd $D = 2N+3 \ge 5$:
   $$\mathcal{M}_{-1}(R, h) = \frac{c_{-1}}{2N+1}\left(\frac{N+1}{h} + N\frac{h}{R^2}\right), \qquad V_{\mathrm{eff}}(R) = -g(R)^{-2} + \frac{16\pi^2 G^2 c_{-1}^2}{(2N+1)^2 V^2 R^{4N+2}}.$$

2. **Sharp No-Go Theorem for Non-Interacting Particle / Vlasov Shells (Theorem 2):**
   No collisionless ensemble of free bulk particles (scalar, charged, or WKB-spinning—even with arbitrary continuous phase-space distribution fine-tuned to $(M, a)$) can realize the exact equal-spin Myers–Perry–AdS junction conditions on any open radial interval. Any round-sphere-isotropic distribution obeys the sharp concave-quadratic Jensen bound $\partial_s[(P_\perp - P_\psi)/\sigma]_{s=1} \le \frac{1}{2N+1}$, falling short of the Israel requirement $\frac{N+1}{2N+1}$ by at least a factor of $N+1 \ge 2$, and analytic continuation along $z = R^{-2} \in (0, \infty)$ rules out even $(M,a)$-tuned measures.

3. **Explicit Holographic CFT Boundary Operator Constructions (Theorems 3–5):**
   - **Construction A1 (Exact, all finite $R$, background-independent, odd $N = 2p-1$, including $\mathrm{AdS}_5/\mathrm{CFT}_4$):** A codimension-1 conformal interface operator $\mathcal{O}_{\mathcal{I}}$ on $S^{2N+1}$ combining $n_1 \sim O(N_{\mathrm{eff}}^2)$ smeared pure-Hopf-spin primary insertions ($J_\psi = \pm \ell$, $k_\perp = 0$, zero net spin) with a free two-derivative worldvolume conformal $N$-form gauge field $B_N = \alpha(T)\,\eta \wedge \omega_{\mathrm{FS}}^{(N-1)/2}$ ($A_1 = \alpha(T)\eta$ in $D=5$) prepared in the exact fixed-quanta Fock state $|n_{\mathrm{flux}}\rangle$ of the conformal-time harmonic oscillator $\ddot{\alpha} + (N+1)^2 \alpha = 0$ ($d\tau_c = h R^{-2} dT$), with background-independent integer ratio $n_1 \ell / n_{\mathrm{flux}} = (N+1)^2 / N$ ($=4$ in $D=5$).
   - **Construction A2 (Exact, all finite $R$, background-independent, all odd $D = 2N+3 \ge 5$):** Pure-Hopf-spin primaries paired with a conformal $\mathrm{SU}(N+1)$ harmonic-map flavor-multiplet interface $U_{AB}(x) = Z_A \bar{Z}_B - \frac{1}{N+1}\delta_{AB}$ ($l=2, m=0$ spatial harmonic locked to adjoint flavor quantum numbers), satisfying all nonlinear Euler–Lagrange equations identically.
   - **Construction B (Massive dust-limit pullback fluid $\mathcal{M}_0$ & exact $P_\psi = 0$ interface):** Exact covariant pullback-EFT realizations both of the background-independent massive dust-limit elastic fluid ($P_\psi + 2N P_\perp = 0$) and of the $P_\psi = 0$ transverse-repulsive dust interface of `arXiv:2401.08775`.
   - **Construction C (Purely local $(N+2)$-species spinning-primary shell, all odd $D = 2N+3 \ge 5$):** Explicit local single-trace smeared primaries (no defects/branes) with strictly positive Vandermonde occupation numbers matching the exact leading $O(R^{-2N-2})$ rotational anisotropy and zero lower-order anisotropies $O(R^{-2}), \dots, O(R^{-2N})$ in the heavy-shell regime.

4. **Rotating PEGS Microstate Entropy Counting (Theorem 6):**
   Derives the exact finite-$R_*$ rotating grand-canonical PEGS envelope function $f_{\mathrm{rot}}(E, J)$ including the frame-dragging twist $\Delta\theta_{\mathrm{shell}}$, proves $\partial_E f_{\mathrm{rot}}|_J = 2\Delta\tau$ and $\partial_J f_{\mathrm{rot}}|_E = -2\Delta\theta_{\mathrm{shell}}$, and establishes UV-finite heavy-shell factorization yielding $\log D_\alpha = S_{\mathrm{BH}}(E, J) = A_H / (4G)$.

## Files

- `proof.md`: Complete self-contained mathematical proof and holographic CFT operator dictionary.
- `verify_all.py`: Independent symbolic (SymPy) and high-precision numerical (mpmath/SciPy) verification suite across $D = 5, 7, 9$ ($N = 1, 2, 3$) and general $N$ (51/51 checks passing).
- `verification_output.txt`: Verbatim stdout from `python3 verify_all.py`.
- `log.md`: Research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Sanitized research trajectory.
- `SHA256SUMS`: Cryptographic checksums of all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Expected result: `SUMMARY: 51 PASSED, 0 FAILED`.
