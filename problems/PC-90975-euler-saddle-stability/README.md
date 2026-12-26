# PC-90975: Sharp Conservation-Law Coefficient for 2D Euler Evolution Near a Cellular Flow

**Result:** **YES** — exact smooth 2D Euler trajectories on the square torus attain the full sharp conservation-law coefficient:
$$
  \lim_{\epsilon \downarrow 0} \frac{M(\epsilon)}{\epsilon^{2/3}[\log(1/\epsilon)]^{1/3}} = 2^{1/3}.
$$

## Contents

- `proof.md` — Complete, self-contained mathematical proof establishing both the sharp conservation-law upper bound $\limsup_{\epsilon \downarrow 0} M(\epsilon)/D_\epsilon \le 2^{1/3}$ and the matching dynamical lower bound $\liminf_{\epsilon \downarrow 0} M(\epsilon)/D_\epsilon \ge 2^{1/3}$ via a smooth two-phase adiabatic–Hamiltonian construction.
- `verify_all.py` — Self-contained Python verification script (NumPy/SciPy, single-threaded BLAS) independently checking all seven analytical and dynamical pillars of the proof: static profile norm and CDF gap, exact double-well potential and derivative identities, exact $\|U\|_A^2$ and Hilbert-space density modulo $A^{1/2}U$, Hellmann–Feynman streamline average and $L^2$ asymptotics, exact streamline test $F_s^{\mathrm{exact}}$ (PDE residual, regularity at $(0,0)$, continuity across the separatrix, and $O(\Delta^{-1})$ derivative bounds), perturbed 1-DOF Hamiltonian crossing, and direct pseudospectral 2D Euler integration comparing saddle-concentrated vs. fixed-direction initial data.
- `verification_output.txt` — Captured stdout from running `python3 verify_all.py`.
- `log.md` — Concise research log of the proof discovery and verification.
- `trace/session_trajectory_redacted.jsonl` — Redacted technical trajectory of the investigation.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
