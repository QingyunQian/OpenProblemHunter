# PC-005246: Bulk–Edge Correspondence for Lossy Two-Dimensional Photonic Floquet Lattices

Complete rigorous resolution of Physics Commons problem **PC-005246**, establishing a non-perturbative real-space bulk–edge theory for 2D periodically modulated photonic lattices with arbitrary local linear couplings and spatially nonuniform passive photon loss, including anomalous Floquet topological phases with vanishing bulk band Chern numbers.

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof of Lemmas 1–2 (contractivity, bounded invertibility, annular enclosure, cut pseudospectral gap & non-normal Combes–Thomas locality), Theorems 1–3 & Proposition 4 (real-space nonunitary bulk & edge invariants, Fedosov Fredholm quantization, exact nonunitary bulk–edge correspondence, mandatory cut spectral filling, and nonunitary Chern-difference law for oblique Riesz projectors), Theorem 5 (exact perturbation range, uniform-loss invariance, and asymptotically sharp loss-contrast bound), Theorems 6–8 (exact modal attenuation identity, exponential edge localization, anomalous Floquet skin-topological effect, singular-value stability vs. OBC eigenvalue fragility, and two-regime waveguide transmission law), and Appendix A (complete nonunitary algebraic proofs).
- [verify_all.py](verify_all.py): Standalone Python/NumPy/SciPy verification suite covering all 6 independent numerical tests on the 5-step RLBL 2D bipartite photonic waveguide lattice.
- [verification_output.txt](verification_output.txt): Unedited stdout from `python3 -I -W error verify_all.py` (exit code 0, all 6 tests passing).
- [log.md](log.md): Derivation, debugging, and independent referee-audit log.
- [sources.md](sources.md): Verified bibliography of all directly opened and inspected arXiv sources.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted solving trajectory with timestamps preserved.
- [SHA256SUMS](SHA256SUMS): SHA-256 integrity manifest for all tracked deliverables.

## Reproducing Verification

```bash
python3 -I -W error verify_all.py
```
