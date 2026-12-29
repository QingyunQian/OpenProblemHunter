# PC-7191 · Conditional near-field Joule bounds for vortex-driven and flux-tube-backflow neutron-junction entrainment currents

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7191) · [Revision-1 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8175258232) · [Revision-2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8193603833)

**Partial result.** This package proves nonperturbative second-harmonic $S$–$P$ weak-link bounds and evaluates the resulting width- and conductivity-uniform London-screened near-field Joule dissipation ceiling for the **entrainment-induced neutron-junction current** across both physical modulation channels:

1. **Channel 1 (vortex-driven entrainment at neutron intervortex spacing $d_n$, matching arXiv:2407.13686 Eq. 12):** $2.34 \times 10^9\,\mathrm{W}$ at fiducial $(g=0.01, \epsilon=0.03, \lambda_L=60\,\mathrm{fm}, \omega=2\pi v/d_n)$, $8.46 \times 10^{11}\,\mathrm{W}$ at $(g=0.01, \epsilon=0.15, \lambda_L=228\,\mathrm{fm})$, and $3.76 \times 10^{17}\,\mathrm{W}$ even at $(g=\epsilon=1, \lambda_L=228\,\mathrm{fm})$ — closing the local near-field Joule-absorption loophole left open by Eq. (20)'s vacuum far-field dipole estimate ($9.49 \times 10^{-4}\,\mathrm{W}$). The earlier $g \approx 0.09$ crossing is withdrawn.
2. **Channel 2 (Andreev–Bashkin entrainment backflow modulation of $\Delta\theta_n$ by moving proton flux tubes at $\omega_\Phi$):** Exact 2D boundary-value solution proving $|\Delta\theta_n^{(\mathrm{ft})}| \le \pi(m_n/m_p)|\alpha_n|$ and a UV-convergent all-harmonics Parseval ceiling of $5.52 \times 10^8\,\mathrm{W}$ (fiducial) to $1.89 \times 10^{13}\,\mathrm{W}$ ($g=0.01, \epsilon=0.15, \lambda_L=228\,\mathrm{fm}, x_p=0.01$) and $1.89 \times 10^{17}\,\mathrm{W}$ at $g=1$.

This bounds the entrainment-induced neutron-junction current only; it does not bound the direct proton-pair flux-tube channel in Eqs. (16), (17), and (24) of arXiv:2407.13686.

## Files

- [proof.md](proof.md): Complete symmetry, nonperturbative GL bound, Channel 1 ($d_n$), and Channel 2 (two-fluid flux-tube backflow + all-harmonics Parseval) derivation.
- [verify.py](verify.py): Self-contained Python 3 (NumPy/SciPy) verification script covering Suites 1–3.
- [verification_output.txt](verification_output.txt): Exact execution transcript of `verify.py`.
- [checks.md](checks.md): Summary of numerical verification checks.
- [log.md](log.md): Revision history and research record.
- [sources.md](sources.md): Verified primary sources.

## Reproduction

Run with Python 3 (NumPy, SciPy) and single-threaded BLAS:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py
~~~
