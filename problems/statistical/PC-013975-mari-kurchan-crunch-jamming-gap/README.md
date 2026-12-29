# Origin of the Jamming-Density Gap Between Hard-Sphere Crunch Protocols

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-13975](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13975) (`PC-013975`) · full solution

## Summary

We resolve the origin of the jamming-density gap between the effective-potential (`EP`) hard-sphere crunch and contact-event overdamped inflation (`ED`) in the Mari–Kurchan (`MK`) model (`arXiv:2304.11100`, `arXiv:2410.05784`), and explain why the exact same mechanism yields relatively low jamming densities in ordinary unshifted hard spheres (`HS`, `arXiv:2009.00492`, `arXiv:2201.07629`):

1. **Zero-inertia pre-contact analytic-center steering (not FIRE inertia or dilute bulk thermalization) drives ~90–100% of the MK gap.** Replacing `FIRE` with strictly monotone, zero-inertia steepest descent (`EP-GD`) or monotone quasi-Newton (`EP-LBFGS`) preserves 95–115% of the `EP`–`ED` gap across MK $d=2, 3, 4$ ($N=64, 128$) and 100% of the gap in the periodic Random Lorentz Gas ($d=2\text{–}8$). A soft-sphere double dissociation confirms that FIRE inertia genuinely lifts `SS-FIRE` by $+6\text{–}11\%$ over `SS-GD` via overlap-driven saddle jumping, whereas hard-core exclusion prevents this mechanism in `EP`. Steepening the barrier $u_p(h) \propto h^{-p}/p$ ($p \to 8\text{–}16$) or shrinking the cutoff to contacting pairs ($z_{\mathrm{cut}} \to 2d$) eliminates 80–100% of the gap, collapsing zero-inertia `EP` quantitatively onto `ED`. Stage-split trajectories (`EP -> ED` and `ED -> EP`) calibrated against planted equilibrium MK fluids show $<10\%$ of the gap forms below $\widehat{\varphi}=2.5$ (88% arises inside the rough-landscape caging window $\widehat{\varphi}\in[2.5, 3.8]$, and `ED(0.2->3.3)->EP` recovers 98.4% of the gap).
2. **Absence of liquid shell structure amplifies the same mechanism by ~5–10× in MK and explains why `EP` sits low in ordinary unshifted `HS`.** The exact same zero-inertia pre-contact steering operates in ordinary `HS` with the same sign (`EP > ED`, collapsing to `ED` as $p\to 8\text{–}16$), but strong first-shell steric caging ($g_{\mathrm{sh}}\approx 3.48$) and triangle/loop clustering ($C_{\triangle}\approx 0.295$) compress its amplitude by $\sim 5\times$ even at fixed wide cutoff ($+3.0\text{–}3.3\%$ vs $+15.6\text{–}21\%$ across continuous shift interpolation $\lambda \in [0, 1]$), while first-shell neighbor concentration collapses the empirical $2d$-neighbor cutoff ($h_c \to 0.003$ in `HS` $d=3$) to $+0.5\text{–}1.1\%$ above `ED`. Because hard-core exclusion forbids overlap-driven barrier crossing, `EP` remains strictly below `SS-FIRE` and `LS` in ordinary `HS` while far exceeding them in `MK`.

## Files

- [proof.md](proof.md): Complete analytical theory (Theorems 1–4) and full quantitative ablation tables across MK, HS, shift interpolation, soft-sphere controls, and the periodic RLG.
- [verify_all.py](verify_all.py): Self-contained independent verification script (Python 3 standard library + embedded C++17 engine compiled on the fly into a temporary directory).
- [verification_output.txt](verification_output.txt): Full captured verification output showing all analytical and numerical assertions passing.
- [log.md](log.md): Concise research log of derivations, controls, and bug fixes.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the solver session transcript.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduce

```bash
python3 -B verify_all.py
```

Requires Python 3 and a C++17 compiler (`g++` or `clang++`; uses OpenMP automatically when available).
