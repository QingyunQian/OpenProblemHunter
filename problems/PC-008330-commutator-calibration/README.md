# PC-8330 · Local commutators and spectral correlations

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

**Claim:** **Partial result** — calibrated local squared-commutator test for arbitrary probe ranks, exact three-probe local return-probability recovery, explicit error transfer bounds, and a uniform early-time paired-spectrum obstruction.

**Scope and prior results:** The positive spectral-form-factor criterion holds **only** when eigenvector weights are flat or Haar-like, or when their discrepancies ($\epsilon_w, \delta, \delta_2$) are bounded independently at the $1/D$ scale; **no dynamical condition** on a local many-body Hamiltonian is proved to ensure this, and the explicit local-probe realization uses a **single-excitation sector with arbitrary long-range hopping**. The exact relation between operator-averaged OTOCs and spectral form factors is established in Cotler, Hunter-Jones, Liu, and Yoshida ([`arXiv:1706.05400`](https://arxiv.org/abs/1706.05400)), and the identity equating the survival probability of a flat-weight state to the spectral form factor is standard (e.g., del Campo, Molina-Vilaplana, and Sonner, [`arXiv:1702.04350`](https://arxiv.org/abs/1702.04350)). The new contributions here are the three-probe branch-free recovery (Eq. (3)), the explicit weight-discrepancy and saddle-contamination error transfer bounds (Eq. (2) and Section 4), the uniform early-time paired-spectrum obstruction ($O(\sqrt{\log D/D})$ between CUE and Poisson spectra in a fixed eigenbasis), and the nonexponential CUE raw-growth example (Section 5).

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The checker independently takes constant terms of the circular ensemble density, verifies exact commutator inversion in 256 cases and tests several compression ranks. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
