# PC-001953: Microscopic Short-Wavelength Nonlocal Regularization of Photonic Band Topology in Weakly Dissipative Dispersive Media

**Claim:** **Full solution** establishing the microscopic seven-scale high-$k$ hierarchy and exact kinetic Vlasov–Bernstein / quantum magneto-Lindhard asymptotics in magnetized electron plasmas ($n$-InSb), proving the exact **Schur-Complement Matter–Photon Decomposition** (Theorem 1), discovering and proving the **cubic divergence of finite-moment Grad/Hermite truncations** versus the unique exact Vlasov–Bernstein selection $C_{\mathrm{gap},1}^{\mathrm{VB}} = -\operatorname{sgn}(\omega_c)$ (Theorem 2), proving **2D dispersive photonic-crystal quantization** on $\mathbb{T}^2$ (Theorem 3), proving the **explicit weak-loss line-gap condition and exact isotropic non-Hermitian EP ring** $(\gamma_{\mathrm{EP}}, k_{\mathrm{EP}}, \omega_{\mathrm{EP}})$ (Theorem 4), and characterizing guided edge branches, net propagation direction, and short-scale sensitivity across both PEC and dielectric ($n$-InSb / Si) interfaces with energy-conserving ABCs.

## Main Theorems & Results

1. **Microscopic High-$k$ Hierarchy & Exact Kinetic Asymptotics ($n$-InSb):** Establishes the seven-scale hierarchy $k_p^* < k_L < k_{\mathrm{Landau}} < k_{\mathrm{HD}} < k_q < k_F < k_{\mathrm{BZ}}$, showing finite-Larmor-radius (FLR) gyro-viscous effects enter before hydrodynamic pressure when $\omega_c \lesssim \omega_p^*$. Derives the exact $O(k^2)$ second-moment kinetic impedance closure with frequency-dependent Hall (odd) viscosity $\nu_{\mathrm{odd}}(\omega) = 2\omega_c v_{\mathrm{th,eff}}^2/[4\omega_c^2 - (\omega+i\gamma)^2]$ (which changes sign across $\omega=2\omega_c$, invalidating static odd viscosity as a $k\to\infty$ asymptote), and proves $\chi_L = O(k^{-2})$, $\chi_T = O(k^{-1})$, and $\varepsilon_g(\omega,k) = O(k^{-3})$ (Vlasov–Bernstein) / $O(k^{-4})$ (quantum RPA), guaranteeing strict asymptotic reciprocity.
2. **Theorem 1 (Exact Schur-Complement Matter–Photon Decomposition):** Proves $C_{\mathrm{gap}}^{\mathrm{full}}[\mathcal{L}] = C_{\mathrm{gap}}[\mathcal{D}_{\mathrm{em}}] + C_{\mathrm{gap}}[M_{\mathrm{mat}}]$, showing $C_{\mathrm{gap},1}[\mathcal{D}_{\mathrm{em}}] = -\operatorname{sgn}(\omega_c) = -1$ is completely universal across all 7 regularized continuum models while 100% of model-dependent integer jumps reside in $C_{\mathrm{gap}}[M_{\mathrm{mat}}]$.
3. **Theorem 2 (Cubic Divergence of Grad/Hermite Truncations vs. Exact Vlasov–Bernstein Selection & Open Gap 2):** Proves the $N_{\max}$-shell Hermite–Vlasov–Maxwell hierarchy converges to Vlasov–Bernstein to $1.51\times 10^{-14}$ in $\overline{\overline{\varepsilon}}(\omega,k)$, yet its full-Hamiltonian Gap 1 Chern number diverges cubically ($C_{\mathrm{gap},1}^{(N_{\max})} \sim +\frac{N_{\max}^3}{12}\operatorname{sgn}(\omega_c)$, exact sequence `[0, 2, 6, 12, 21, 33]` for $N_{\max}=1\dots 6$). Proves the untruncated Vlasov operator obeys $U(\mathbf{k})^\dagger(\mathbf{k}\cdot\mathbf{v} + \omega_c L_z)U(\mathbf{k}) = \omega_c L_z$, giving $C_{\mathrm{gap}}[M_{\mathrm{Vlasov}}] \equiv 0$ and uniquely selecting $C_{\mathrm{gap},1}^{\mathrm{VB}} = -\operatorname{sgn}(\omega_c)$, while keeping Gap 2 strictly open above the FLR threshold with $C_{\mathrm{gap},2}^{\mathrm{VB}} = +1$.
4. **Theorem 3 (2D Dispersive Photonic Crystal on $\mathbb{T}^2$):** Shows local host dispersion yields non-integer $C_{\mathrm{gap},1+}^{\mathrm{loc}} = -0.51282 \notin \mathbb{Z}$ despite $\mathbb{T}^2$ compactness, whereas Full Cutoff quantizes to $-1$ and Hydrodynamic quantizes to $0$ (preserved under weak loss $\gamma = 0.25$).
5. **Theorem 4 (Explicit Weak-Loss Line-Gap Condition & Exact Non-Hermitian EP Ring):** Proves non-Hermitian Green's-function Chern invariance whenever the real-frequency line gap $\Delta_{\mathrm{gap}}(\gamma) > 0$ stays open, proves Gap 1 never closes for any finite $\gamma > 0$, and proves Gap 2 closes at an exact isotropic non-Hermitian EP ring $(\gamma_{\mathrm{EP}}, k_{\mathrm{EP}}, \omega_{\mathrm{EP}})$ with universal limit $\gamma_{\mathrm{EP}}(0^+) = \omega_p^*$, $\omega_{\mathrm{EP}}(0^+) = \omega_p^*(\sqrt{3}/2 - i/2)$.
6. **Interfaces, Energy-Conserving ABCs, Guided Edge Branches & Sensitivity:** Characterizes PEC and $n$-InSb / Si dielectric interfaces across Local, Full Cutoff, Hydrodynamic, Static Odd Viscosity (DS/DD/DM ghost modes), and 2nd-Moment Vlasov specular ABCs, quantifying hydrodynamic backward bend-back ($43.8\times$ slower group velocity, $57.7\times$–$69.9\times$ stronger dissipative attenuation, overdamping crossover at $\gamma/\omega_p^* = 0.15$) versus Full Cutoff bulk-continuum leakage.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof (22 verified opened references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy` verification suite (8 sections).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
