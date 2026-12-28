# Two-electron time-step R matrices and a correlated Be double-continuum test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-4001](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4001) · partial result

I derive the common-trace Schur equations and implement two directional R-matrix solves with Coulomb mixing in all sectors. A screened Be valence pair gives a finite-pulse double-continuum diagnostic of 0.00324 Mb on the finest grid, including 0.00146 Mb in the middle energy-sharing bin.

The calculation extends the helium-type exterior to a model with a frozen Be core fitted to ionic levels. It checks seam independence, norm, resolution, post-pulse time, radial gates and a vanishing independent-particle control.

The demonstration is a two-active-electron, truncated angular model. The molecular extension is formulated but untested. Finite-time breakup projections have residual uncertainty.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3 and NumPy 2.4.3 with single-threaded BLAS. Results are finite-mesh diagnostics.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
