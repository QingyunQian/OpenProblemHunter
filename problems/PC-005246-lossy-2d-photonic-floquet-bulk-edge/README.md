# PC-005246: Bulk–Edge Correspondence for Lossy Two-Dimensional Photonic Floquet Lattices

**Claim:** **Partial result** on Physics Commons problem **PC-005246**, rigorously proving the non-perturbative real-space bulk criterion $\mathcal{I}_B(\mathcal{C})$ and exact bulk–edge correspondence (Theorems 1–3 & Prop. 4), the cut pseudospectral gap condition and asymptotically sharp perturbation range (Lemma 2 & Theorem 5), the modal attenuation identity & exponential edge localization (Theorem 6), and the lattice passivity, trajectory-power, Weyl singular-value stability, and pre-interface Lieb–Robinson inequalities (Propositions 7–8, Eqs. (5.6)–(5.10)) for 2D periodically modulated photonic lattices with spatially nonuniform passive photon loss.

**Scope of boundary-transport statements:** The effective 1D chiral boundary ODE envelope/condition-number scaling (Eqs. (5.4)–(5.5)) and the unidirectional / local-attenuation / small-leakage waveguide behavior are labeled as an **effective 1D boundary model and heuristic/numerical observations** holding specifically for an in-gap spectrally concentrated wavepacket strictly before any sharp loss interface ($m v_{\mathrm{LR}} T \ll d_{\mathrm{far}}$), rather than theorems proved from the 2D lattice propagator; past the sharp loss interface in Test 6 ($m \ge 15$), strong non-Hermitian loss contrast induces substantial bulk leakage (`0.0045 -> 0.0831 -> 0.1826`) and reverse-tail / backscattering centroid shift (`C_chiral: 0.990 -> 0.680 -> 0.174`).

## Contents

- [proof.md](proof.md): Proof of Lemmas 1–2, Theorems 1–3 & Proposition 4, Theorem 5, Theorem 6, Propositions 7–8 (with effective 1D boundary model and pre-interface wavepacket observations), and Appendix A.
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
