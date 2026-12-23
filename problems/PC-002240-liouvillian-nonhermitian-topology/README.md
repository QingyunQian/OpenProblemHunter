# PC-002240: Topological Correspondence Between Exact Liouvillian Dynamics and Effective Non-Hermitian Hamiltonians

**Claim:** **Partial result** on Physics Commons problem **PC-002240**, establishing sufficient uniform-in-system-size survival theorems (Part A: Theorems A1–A4) and explicit breakdown/interpolation mechanisms (Part B: Mechanisms B1–B5) for the interpolating Liouvillian family $`\mathcal{L}_s(\rho) = -i(H_{\mathrm{eff}}\rho - \rho H_{\mathrm{eff}}^\dagger) + s\sum_a J_a\rho J_a^\dagger`$ ($`s \in [0, 1]`$) beyond block-triangular jump terms. Note that Theorems A1–A4 are **sufficient conditions**: in particular, Theorem A2 assumes (rather than proves) a uniform-in-$`L`$ gap $`\Delta_0`$ and uniformly bounded eigenvector condition number $`K_0`$, and applies only to bounded-excitation sectors ($`N_K, N_B = O(1)`$), so the general interacting many-body classification at extensive filling remains open. Furthermore, in Mechanism B4, the loss/gain-driven skin-effect reversal between postselected ($`s=0`$) and Lindbladian ($`s=1`$) dynamics was already established by Chaduteau, Lee, and Schindler ([`arXiv:2507.07187`](https://arxiv.org/abs/2507.07187)); Mechanism B4 adds the continuous interpolation across $`s \in [0, 1]`$ (with on-site loss $`\gamma_0`$) and the exact critical closing threshold $`s_c`$.

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof of Universal Lemmas 1–2, Part A survival theorems (Proposition A0, Theorems A1–A4), and Part B breakdown mechanisms (Propositions B1–B4 and Mechanism B5).
- [verify_all.py](verify_all.py): Standalone Python/NumPy/SciPy verification suite covering all 8 checks (exact third quantization across all $4^3=64$ eigenvalues, interacting 2D Harper–Hofstadter Hubbard Chern survival across $3\times 2, 3\times 3, 3\times 4$, 2D QWZ survival & universal condition number bound $`\kappa(S_s) \le 1+\sqrt{2}`$, frustration-free dark manifold pumping with normal & mixed jumps, 2D Chern reversal at $`s_c = 1/\sqrt{3}`$ with Hubbard $U=0.25$, exceptional-ring line-gap transmutation on $`[s_{c1}, s_{c2}]`$, interacting 1D Quantum ASEP skin effect, 1D skin reversal/suppression, and tightness/extensive-flow checks).
- [verification_output.txt](verification_output.txt): Unedited stdout from `python3 -I -W error verify_all.py` (exit code 0, all 8 checks passing).
- [log.md](log.md): Derivation, hostile-audit refinement, and numerical verification log.
- [sources.md](sources.md): Verified bibliography of all opened and inspected arXiv sources.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted solving trajectory with timestamps preserved.
- [SHA256SUMS](SHA256SUMS): SHA-256 integrity manifest for all tracked deliverables.

## Reproducing Verification

```bash
python3 -I -W error verify_all.py
```
