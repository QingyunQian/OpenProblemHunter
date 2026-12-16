# PC-001963: Vector Polarization-Dependent Localization Landscape Theory for 3D Electromagnetic Waves in Dense Dielectric Media

- **Problem ID**: `PC-001963` (OpenRSI Physics Commons — `optics_photonics`, `mathematical_physics`, `condensed_matter`)
- **Contributor**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))
- **Status**: Complete continuum construction + 4 rigorous theorems + 5-stage 160-bit pure-stdlib interval verification + 3 full-wave 3D finite-grain open-slab benchmarks (**ALL PASS**)

---

## Core Construction

On energy-symmetrized electric fields $\tilde{\mathbf{E}} = \varepsilon^{1/2}\mathbf{E} \in L^2(\Omega;\mathbb{C}^3)$ in an open 3D dielectric slab $\Omega = \mathbb{T}^2_{L_x,L_y}\times(0,L_z)$ ($1 \le \varepsilon_{\min} \le \varepsilon(\mathbf{r}) \le \varepsilon_{\max} < \infty$), we introduce the **anti-signed elliptic open-slab Maxwell operator**:
$$\mathcal{W}_{-\sigma}(k_0) := \varepsilon^{-1/2}\big(\nabla\times\nabla\times + \mathcal{T}_{\mathrm{rad}}(k_0)\big)\varepsilon^{-1/2} - \sigma\,\mathcal{J}_\varepsilon\mathcal{J}_\varepsilon^* - k_0^2 I \qquad (\sigma = 1/\varepsilon_{\min} = 1),$$
where $\mathcal{J}_\varepsilon\psi = \varepsilon^{1/2}\nabla\psi$ on $H_0^1(\Omega)$ requires **no spatial derivatives of discontinuous $\varepsilon(\mathbf{r})$** and $\mathcal{T}_{\mathrm{rad}}(k_0)$ is the exact outgoing Rayleigh–Bloch DtN (or Silver–Müller) radiation operator.

- **Exact de Rham orthogonality & spurious-mode quarantine**: Every physical solenoidal resonance ($\nabla\cdot(\varepsilon\mathbf{E})=0$) is identically invariant, while every spurious longitudinal mode is quarantined strictly onto $(-\infty, -k_0^2]$ (zero pollution of positive frequencies $k_0^2 > 0$).
- **4th-order ellipticity & finite 3D polarization tensor**: The regularized Gramian $\mathcal{G}(k_0,\eta) = \mathcal{W}_{-\sigma}^\dagger\mathcal{W}_{-\sigma} + \eta^2 I$ is uniformly 4th-order elliptic ($2m=4 > d=3$), defining a finite $3\times 3$ Hermitian PSD **polarization landscape tensor** $\Lambda_{\alpha\beta}(\mathbf{r}; k_0, \eta) = \langle \mathbf{\Psi}_{\mathbf{r},\hat{\mathbf{e}}_\alpha}, \mathcal{G}(k_0,\eta)^{-1}\mathbf{\Psi}_{\mathbf{r},\hat{\mathbf{e}}_\beta}\rangle$ directly from $\varepsilon(\mathbf{r})$, alongside a 3-solve Feinberg–Zee Hermitized landscape $\mathbf{S}_{\mathrm{Herm}}$ and an unbiased $O(M)$-solve Hutchinson estimator $\widehat{\mathbf{\Lambda}}_M$.

## Headline Results

| Result | Summary | Verification |
| :--- | :--- | :--- |
| **Theorem 1** (Amplitude & Polarization Bound) | $\|\langle \mathbf{\Psi}_{\mathbf{r},\hat{\mathbf{e}}}, \tilde{\mathbf{E}}\rangle\|^2 \le (\delta_{\mathrm{res}}^2 + \eta^2)\,\hat{\mathbf{e}}^\dagger\mathbf{\Lambda}(\mathbf{r}; k_0, \eta)\hat{\mathbf{e}}$ (zero Petermann factor), plus 3-solve reciprocal sandwich $S_{\mathrm{Herm}} \le 4\|\mathbf{f}\|^2\operatorname{Tr}\mathbf{\Lambda}$ and eigenvalue-free band envelope (Cor. 1C) | Stage 4 (`verify_all.py`): max edge ratio `0.285130 <= 1`, max cell$\times$pol ratio `0.248845 <= 1`, sandwich ratio `0.012313 <= 1` (160-bit IV) |
| **Theorem 2** (Barrier Energy Confinement) | $\mathcal{U}_{\mathrm{el}}(\Omega_{\mathrm{bar}})/\mathcal{U}_{\mathrm{el}}(\Omega) \le (\delta_{\mathrm{res}}^2 + \eta^2)\|P_{\Omega_{\mathrm{bar}}}\mathcal{Y}P_{\Omega_{\mathrm{bar}}}\|_2 \le (\delta_{\mathrm{res}}^2 + \eta^2)\operatorname{Tr}(P_{\Omega_{\mathrm{bar}}}\mathcal{Y}P_{\Omega_{\mathrm{bar}}})$ | Stage 4 (`verify_all.py`): $E_{\mathrm{bar}} = 0.03457 \le 0.10698 \le 0.33155$ (160-bit IV) |
| **Theorem 3** (3D Maxwell Combes–Thomas Decay) | Exponential barrier decay rate $\alpha_\star(k_0,\gamma_{\mathrm{bar}}) = \sqrt{\gamma_{\mathrm{bar}}/c_{\varepsilon,\sigma}}(\sqrt{2 + k_0^2/\gamma_{\mathrm{bar}}} - \sqrt{1 + k_0^2/\gamma_{\mathrm{bar}}})$, $c_{\varepsilon,\sigma}=\max(\varepsilon_{\min}^{-1},\sigma)$, valid for arbitrary discontinuous $L^\infty$ $\varepsilon(\mathbf{r})$ | Stage 5 (`verify_all.py`): certified gap $\gamma_{\mathrm{bar}} \ge 3.25$, $\alpha_\star = 0.48305$, tilted Cholesky $\sigma_{\min} > 1.62625 > 0$, cross-slab Gramian $0.001628 \le 0.294199$ |
| **Theorem 4** (Scalar TM & FM Limits) | Exact 2D high-contrast decoupling $\mathbf{\Lambda} = \mathbf{\Lambda}_{\mathrm{TE}} \oplus \Lambda_{yy}^{\mathrm{TM}}$ ($\Lambda_{yy}^{\mathrm{TM}} \equiv \mathcal{Y}_{\mathrm{scal}}$) and closed-static Filoche–Mayboroda recovery $S_{\mathrm{Herm}}(\eta\to 0^+) \to 2\,u_{\mathrm{FM}}^2$ | Stage 2 (`verify_all.py`): TE leakage $< 1.75\times 10^{-38}$, TM diff $< 1.89\times 10^{-39}$, FM diff $= 3.48\times 10^{-24}$ |
| **Beyond Electric Dipoles** ($n=3$ Finite Grains & Dense 3D Slab) | Exact $n=3$ Mie $Q_{\mathrm{MD}}/Q_{\mathrm{tot}} \ge 73.37\%$; finite $4\times 4\times 4$ grain pure magnetic-dipole mode ($|p_E| = 1.19\times 10^{-16}$, toroidal alignment `0.999996`, Spearman `0.9911`); $12\times 12\times 14$ dense slab ($\rho=0.443$, $6{,}336$ DOFs): single-freq Spearman `0.8780` ($11.8\times$ contrast, pol alignment `0.9799`), eigenvalue-free 5-freq window Spearman `0.8336` ($5.3\times$ contrast) | Stage 3 (`verify_all.py`) & Benchmarks 1–3 (`benchmark_3d_dense_slab.py`, `benchmark_output.txt`) |

---

## Reproduction

```bash
# 1. Run standalone pure-Python 160-bit interval verifier (0 third-party dependencies, ~24s)
python3 -IS verify_all.py

# 2. Run full-wave 3D finite-grain open-slab benchmark suite (requires numpy & scipy, ~38s)
python3 benchmark_3d_dense_slab.py
```

## Files in This Directory

- [`proof.md`](proof.md) — Complete self-contained mathematical construction, proofs of Proposition 1 and Theorems 1–4, and benchmark analysis.
- [`verify_all.py`](verify_all.py) — Standalone pure-Python-stdlib 160-bit outward-rounded interval verifier (5 certified stages).
- [`verification_output.txt`](verification_output.txt) — Verbatim output of `python3 -IS verify_all.py`.
- [`benchmark_3d_dense_slab.py`](benchmark_3d_dense_slab.py) — Full-wave 3D finite-grain, exact nonlinear Rayleigh–Bloch DtN, and $12\times 12\times 14$ dense granular slab benchmark suite.
- [`benchmark_output.txt`](benchmark_output.txt) — Verbatim output of `python3 benchmark_3d_dense_slab.py`.
- [`log.md`](log.md) — Concise research and design log documenting dead ends, key breakthroughs, and verification checks.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted AI solving trajectory.

## License

Text and data are licensed under **CC BY 4.0**; code is licensed under **Apache-2.0**.
