# Research & Verification Log — PC-002471

## Chronological Summary

1. **Primary Source Verification:**
   - Downloaded and inspected full LaTeX sources of `arXiv:2401.08775` (Climent, Emparan, Magán, Sasieta, Vilar López), `arXiv:1405.1433` (Delsate, Rocha, Santarelli), `arXiv:hep-th/0606076` (Kunduri, Lucietti, Reall), `arXiv:2212.02447` (Balasubramanian, Lawrence, Magán, Sasieta), and `arXiv:2211.11794` (Sasieta).
   - Verified all conventions for odd-$D$ ($D = 2N+3 \ge 5$) equal-spin Myers–Perry–AdS metrics, ADM charges $(E, J)$, horizon angular velocity $\Omega_H$, and $\mathbb{Z}_2$-symmetric Euclidean PEGS gluing.

2. **Exact Derivation of Israel Junction Equations & Variational PDE:**
   - Computed raw Euclidean extrinsic curvature $K_{ab}$ in comoving coordinates; verified $[K_{T\psi}] = 0$ under $\mathbb{Z}_2$ reflection symmetry and derived the universal anisotropy law $(P_\perp - P_\psi)/\sigma = (N+1)(s-1)/[(N+1)+Ns]$.
   - Solved the exact variational PDE for background-independent worldvolume functionals $\mathcal{M}(R, h) = F(R^{2N} h)(h/R)^{-2N/(2N+1)}[(N+1)+N h^2/R^2]/(2N+1)$.
   - Proved global NEC/DEC window $\frac{1}{2N+1} \le w_{\mathrm{iso}} \le \frac{2N^2-1}{N(2N+1)}$, identifying $w_{\mathrm{iso}} = 1/3$ as unique in $D = 5$ and $w_{\mathrm{iso}} = \frac{1}{2N+1}$ as the unique traceless conformal shell $\mathcal{M}_{-1}(R, h) = \frac{c_{-1}}{2N+1}\left(\frac{N+1}{h} + N\frac{h}{R^2}\right)$ in all odd $D = 2N+3 \ge 5$.

3. **Obstruction Analysis & Sharp No-Go Theorem:**
   - Proved leading-order WKB polarization cancellation for massive Proca/spin-$s$ particles at rest.
   - Proved exact quadratic concavity bound $G(u, v) \le \frac{(1-2Nh)(2+h)}{2(2N+1)}$, yielding the sharp universal Jensen bound $\partial_s[(P_\perp - P_\psi)/\sigma]_{s=1} \le \frac{1}{2N+1} < \frac{N+1}{2N+1}$.
   - Proved fixed-$(M,a)$ real-analytic continuation obstruction ruling out any collisionless free-particle shell on any open radial interval.

4. **Explicit Holographic CFT Operator Constructions:**
   - Discovered exact zero-oscillation two-derivative $N$-form gauge solution $B_N = \alpha(T)\,\eta \wedge \omega_{\mathrm{FS}}^{(N-1)/2}$ (odd $N = 2p-1$, frequency $\kappa_N = N+1$ in conformal time $d\tau_c = h R^{-2} dT$, exact Euclidean continuation $\alpha_E = \alpha_0\cosh((N+1)\tau_E)$) and quantized Fock-state ratio $n_1 \ell / n_{\mathrm{flux}} = (N+1)^2/N$ (Construction A1).
   - Constructed exact conformal $\mathrm{SU}(N+1)$ harmonic-map sigma model $U_{AB} = Z_A \bar{Z}_B - \frac{1}{N+1}\delta_{AB}$ realizing Sector 2 identically for all odd $D = 2N+3 \ge 5$ (Construction A2).
   - Constructed exact covariant pullback-EFT Lagrangians for the massive dust-limit universal elastic fluid $\mathcal{M}_0$ and the exact $P_\psi = 0$ transverse-repulsive dust interface of `arXiv:2401.08775` (Constructions B1 & B2), plus the purely local $(N+2)$-species spinning-primary Vandermonde shell matching leading $O(R^{-2N-2})$ rotational anisotropy (Construction C).

5. **Rotating PEGS Thermodynamic Identity & Independent Verification:**
   - Derived the exact finite-$R_*$ rotating envelope function $f_{\mathrm{rot}}(E, J)$ including the frame-dragging twist $\Delta\theta_{\mathrm{shell}}$ and verified both $\partial_E f_{\mathrm{rot}}|_J = 2\Delta\tau$ and $\partial_J f_{\mathrm{rot}}|_E = -2\Delta\theta_{\mathrm{shell}}$.
   - Executed `verify_all.py` across $D = 5, 7, 9$ ($N = 1, 2, 3$) and general $N$: **51 PASSED, 0 FAILED** (raw Einstein errors $< 4 \times 10^{-14}$, sigma-model EL errors $< 1.3 \times 10^{-14}$, 8D 4-form tensor error $1.04 \times 10^{-17}$, heavy-shell $(M,a)$-independence $< 1.4 \times 10^{-10}$).
