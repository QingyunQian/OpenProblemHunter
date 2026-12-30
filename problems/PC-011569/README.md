# PC-11569 · Initial versus One-Period Phonon Scattering at Strongly Hybridized Soft Cores in the Harmonic Rayleigh Regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11569) · [Proof](proof.md) · [Verification script](glass.py) · [Verification log](verification_output.txt) · [Work log](log.md)

**Partial result.** In four independent 3D $N = 8192$ swap-equilibrated $C^3$-smooth non-additive polydisperse $r^{-12}$ structural glass inherent structures ($\max|F_i| \le 4.16 \times 10^{-13}$, amorphous $S_{\max} \in [5.20, 9.96]$), exact Chebyshev harmonic propagation across 11 wavevector shells establishes a four-shell Rayleigh window ($n^2 = 1, 2, 3, 4$; $\Gamma(k) \propto k^{3.953}$, per-packing $3.977 \pm 0.151$, crossing over to $k^{2.250}$ past the Ioffe–Regel limit near $n^2 = 8$). Bare quasi-localized soft cores extracted independently via Kapteijns–Richard–Lerner pseudoharmonic nonlinear modes ($\mathcal{C}_{\rm PHM}$, seeded purely from static spatial-cell responses without eigenmodes or waves) are verified independently via exact low-frequency normal-mode decomposition (220 Chebyshev-Lanczos eigenmodes, residual $\le 7.51\times 10^{-13}$) to be strongly hybridized with Rayleigh acoustic modes (median $M_{\rm eff} \in [19.49, 25.21]$, $\max_j w_j \in [0.084, 0.143]$, Rayleigh acoustic mixing $A_{\rm mix} \in [0.398, 0.511]$—$6.8\times\text{–}10.1\times$ bare overlap and $>200\times$ PR-matched localized controls; $88\%\text{–}92\%$ of core weight on strongly acoustic modes). Across all 16 `(packing, Rayleigh shell)` tests, diameter-matched scattered power ratios at the top-$5\%$ soft-core sites rise sharply from weak infinitesimal-time enrichment ($1.114\text{–}1.192$ at $t \to 0^+$ and $t = 0.001 T_k$) to strong one-period localization ($3.221\text{–}3.859$ at $n^2=4$, $3.958\text{–}5.365$ at $n^2=3$, $4.782\text{–}10.338$ at $n^2=2$, and $5.488\text{–}24.126$ at $n^2=1$; $4.760\text{–}37.741$ for top-$2\%$ core centers). All minimized configurations (both the six legacy $N = 256, 512$ harmonic packings and the four $N = 8192$ Rayleigh-regime packings) are archived in `configs/packings.npz` for bit-for-bit cross-platform reproduction.

## Reproduction

All minimized configurations (positions, box lengths, diameters) are stored in `configs/packings.npz`.

- **Full verification (legacy six-packing table + Chebyshev unit test + 4 $\times$ $N = 8192$ multi-shell Rayleigh, PHM soft cores, hybridization proof, and multi-shell scattering):**
  ```bash
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B glass.py
  ```
  (Optional: pass `--workers 4` to analyze the four $N = 8192$ packings in parallel via `spawn`, producing identical deterministic output; see `verification_output.txt`.)

- **Fast check of the legacy six-packing table and Chebyshev-vs-`eigh` unit test only (~15 s):**
  ```bash
  OPENBLAS_NUM_THREADS=1 python3 -B glass.py --section legacy
  ```

- **Optional re-minimization of the six legacy packings from RNG seeds (demonstrating BLAS/optimizer sensitivity without archived configurations):**
  ```bash
  OPENBLAS_NUM_THREADS=1 python3 -B glass.py --section legacy --generate-legacy
  ```

- **Auxiliary archival random spring network script (superseded by `glass.py`):**
  ```bash
  OPENBLAS_NUM_THREADS=1 python3 -B verify.py
  ```

## Contents

- `proof.md` — Complete mathematical derivation, model definitions, multi-shell Rayleigh scaling certification, independent PHM soft-core hybridization proof, and spatial scattering tables.
- `glass.py` — Self-contained verification script with built-in assertions (force balance, translation zero modes, Chebyshev vs dense `eigh` to $< 6\times 10^{-14}$, finite-difference PHM gradient check to $< 4\times 10^{-9}$, Rayleigh exponent check, and hybridization separation checks).
- `configs/packings.npz` — Archived minimized configurations (6 legacy $N = 256, 512$ harmonic packings + 4 polished $N = 8192$ $C^3$-IPL packings).
- `verification_output.txt` — Verbatim output of `glass.py` on all 10 archived packings (`ALL CHECKS PASSED.`).
- `glass.txt` — Legacy revision-1 six-packing output (reproduced bit-for-bit by `glass.py --section legacy`).
- `verify.py`, `trace/` — Earlier revision auxiliary random-network test and redacted session trajectories (revision-2 trajectory saved in `trace/revision_2_trajectory_redacted.jsonl`).

## Sources

- S. Mahajan & M. Pica Ciamarra, *Heterogeneous attenuation of sound waves in three-dimensional amorphous solids*, https://arxiv.org/abs/2401.08918
- E. Flenner & G. Szamel, *Defects, Sound Damping, and the Boson Peak in Amorphous Solids*, https://arxiv.org/abs/2504.15878
- G. Szamel & E. Flenner, *Sound Attenuation in Glasses*, https://arxiv.org/abs/2505.04026
- L. Gartner & E. Lerner, *Nonlinear plastic modes in disordered solids*, https://arxiv.org/abs/1507.06931
- G. Kapteijns, D. Richard & E. Lerner, *Nonlinear quasilocalized excitations in glasses. I. True representatives of soft spots*, https://arxiv.org/abs/1912.10930
- L. Wang, L. Berthier, E. Flenner, P. Guan & G. Szamel, *Sound attenuation in stable glasses*, https://arxiv.org/abs/1812.08736
- A. Moriel, G. Kapteijns, C. Rainone, J. Zylberg, E. Lerner & E. Bouchbinder, *Wave attenuation in glasses: Rayleigh and generalized-Rayleigh scattering scaling*, https://arxiv.org/abs/1905.03378
- Review comments: https://github.com/OpenRSI-Foundation/physics-commons/issues/9875#issuecomment-8114516005 and https://github.com/OpenRSI-Foundation/physics-commons/issues/9875#issuecomment-8159275098
