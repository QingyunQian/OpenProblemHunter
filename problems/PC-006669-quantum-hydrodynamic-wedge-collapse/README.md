# PC-006669: Quantum Transport When the Classical Hydrodynamic Wedge Collapses

Complete analytical and numerical resolution of Physics Commons open problem **PC-006669** (*Quantum transport when the classical hydrodynamic wedge collapses*, primary source `arXiv:2605.19450`).

## Main Results

1. **Specified Microscopic Interacting Model & Transport Class (`proof.md` §2)**: Constructs an explicit unitary, locally equilibrating interacting quantum system (**the large-$N$ sub-Planckian quantum Cattaneo–Drude class**) — an $N$-component interacting Tomonaga–Luttinger liquid ($U(1)$ density $n = -\partial_x\phi/\pi$, current $J = \partial_t\phi/\pi = N K v \Pi$, exact operator continuity $\partial_t n + \partial_x J = 0$) coupled locally in a charge-conserving manner to a fast gapless local bath with scaling dimension $\Delta_O = 1$ (realized by large-$M$ SYK$_4$ dots / transverse 1D wires and by a Drude–Lorentz Ohmic continuum with UV cutoff $\omega_c = (\tau_{\mathrm{eq}}^{\mathrm{ret}})^{-1} \gg \tau_J^{-1}$), yielding $\gamma = \lambda/\Omega = \frac{\hbar}{4\pi k_B T\,\tau_J} \to \infty$ as $T \to 0$ in full compatibility with Foini–Kurchan–Pappalardi (`arXiv:2605.19450`), Qi–Milekhin–Delacrétaz (`arXiv:2602.17638`), and Chowdhury–Hartnoll–Hebbar–Khondaker (`arXiv:2509.18255`).
2. **KMS-Exact Schwinger–Keldysh Effective Quantum Theory (`proof.md` §3)**: Derives the exact all-orders-in-$\beta\hbar\partial_t$ closed-time-path action $S_{\mathrm{SK}}[\mu_r, \varphi_a, \mathbf{J}_r, \mathbf{X}_a]$ for $(n, \mathbf{J})$, proving exact dynamical KMS invariance, exact frequency- and time-domain quantum FDT relations, and the Drude–Kadanoff–Martin retarded Green's function (including finite-$\omega_c$ cutoff stability).
3. **Exact Real-Space Solutions & Complete Four-Regime Ray Phase Diagram Across All $d \ge 1$ (`proof.md` §§4–7)**:
   - Closed-form 1D Bessel formulas for $R(x, t), \Psi(x, t)$ (exact causal support $|x| \le v|t|$, exact ray rate $\Gamma_{\mathrm{ret}}(a) = 2\lambda(1 - \sqrt{1-a^2})$) and exact complex-$\omega$ contour representations for $C(x, t)$ and $F(x, t)$.
   - **Diffusion near the time axis**: Every parabolic diffusive slice $x = \xi\sqrt{4Dt}$ enters the collapsed classical wedge at $t > \xi^2/\Omega$, recovering exact Gaussian diffusion for $t \gg \Omega^{-1}$ (with exact $O((\Omega t)^{-2})$ KMS corrections $-\pi^2/16$ for $C$ and $+\pi^2/32$ for $F$), while in $\tau_J \ll t \ll \Omega^{-1}$, $\Psi$ is diffusive, $C(0, t) \simeq -\frac{\chi\hbar}{8\sqrt{\pi D} t^{3/2}}$ is negative zero-point diffusion, and $F$ obeys $|F'/F| \le \Omega$.
   - **Four exact ray regimes** separated by two **dimension-independent** critical rays $a_c(\gamma) = \frac{\sqrt{4\gamma+1}}{2\gamma+1}$ ($C$ sign reversal) and $a_{\mathrm{M}}(\gamma) = \frac{\sqrt{2\gamma+1}}{\gamma+1}$ (pole–saddle collision with the first Matsubara pole $\omega_1 = 2i\Omega$, exact Bleistein $\frac{1}{2}$-residue transition): for $a > a_{\mathrm{M}}$ (which fills all of $(0, 1)$ as $\gamma \to \infty$), $C \simeq -F$ decouple from $\Gamma_{\mathrm{ret}}(a)$ and decay at the strictly slower Matsubara rate $\Gamma_{\mathrm{M}}(a) = 2\Omega(a\sqrt{1+2\gamma}-1) < \Gamma_{\mathrm{ret}}(a)$ ($X_{FC} \to -1$, smooth across $a = 1$), whereas $R, \Psi$ keep $\Gamma_{\mathrm{ret}}(a)$ and vanish strictly for $a > 1$.
   - **Exact $T = 0$ limit**: Algebraic decay $C_{T=0}(avt, t) \simeq -\frac{2\chi\hbar D}{\pi(avt)^3}$ along every fixed ray $a > 0$ vs. exponential $\Psi$, plus equal-time $x^{-2} \to x^{-3}$ crossover.
4. **Dynamically Relevant Speed $v$ & Complete Time-Scale Hierarchy (`proof.md` §8)**: Identifies $v = \sqrt{D/\tau_J} = \sqrt{\mathcal{D}_W/\chi} \le v_{\mathrm{LR}}$ and establishes the complete hierarchy $\tau_{\mathrm{micro}} \lesssim \tau_{\mathrm{eq}}^{\mathrm{ret}} = \omega_c^{-1} \ll \tau_J \ll \Omega^{-1} \sim \tau_{\mathrm{eq}}^{(F)} \ll t_{\mathrm{diff}}(x)$.

## Package Contents

- [`proof.md`](proof.md): Complete self-contained analytical derivations and verification summary.
- [`verify_all.py`](verify_all.py): Standalone 7-module Python/NumPy/SciPy verification script (exact contour cross-checks, time-domain quantum FDT convolutions, exact normal-mode diagonalization of a $400\times 400$ unitary microscopic lattice, time-axis/parabolic diffusion, 4-regime ray scan & wedge collapse, $T=0$ limit, finite-$\omega_c$ poles, and $d=3$ exact check).
- [`verification_output.txt`](verification_output.txt): Exact unedited stdout of `python3 -I -W error verify_all.py` (all 7 modules PASS, exit code 0).
- [`log.md`](log.md): Investigation, debugging, and mathematical audit log.
- [`sources.md`](sources.md): Directly opened and verified literature sources.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver session trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked files.

## Reproducing the Verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_all.py
```
