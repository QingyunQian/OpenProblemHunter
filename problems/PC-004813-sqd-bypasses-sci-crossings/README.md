# PC-004813: Physical Hamiltonians Where Sample-Based Quantum Diagonalization Bypasses SCI Level Crossings

**Verdict:** **YES — constructive affirmative full solution.** We construct an explicit, completely standard local second-quantized condensed-matter Hubbard family—the **Asymmetric Fano-BIC Double-Quantum-Dot–Superconducting-Island–Normal-Wire Hubbard Model** and its **4-electron interacting coupled two-leg ladder extension**—whose exact ground state is strongly concentrated on a tiny fraction of determinants ($`K_{90} = 0.25\%`$–$`2.71\%`$), exhibits the exact Kirby et al. (`arXiv:2603.03496`) hop-shell branch-crossing mechanism with zero symmetry loopholes, blocks all five standard perturbative SCI variants (**CIPSI**, **EN-PT2 CIPSI**, **HCI**, **ASCI**, **TrimCI**), and is bypassed cleanly by Sample-Based Krylov Quantum Diagonalization (**SKQD**)—both exact and 2nd-order Suzuki–Trotter brickwork circuits—in the **identical occupation basis and equal-or-smaller subspace size $`D`$**.

## Main Theorems & Verified Benchmarks

1. **Theorems 1–2 (Exact Fano-BIC Antiresonance, 1-Body Lock-In, & $r=2 \to r=3$ Hop-Shell Level Crossing):** Proves exact destructive Fano interference with broken spatial permutation symmetry $`P_{01}`$, identical $`(N_\uparrow, N_\downarrow)`$ and spin-singlet $S = 0$ quantum numbers on both branches, positive 1-body lock-in gap ($`0.143570 > 0`$, proving the crossing to Branch B is purely driven by two-body Cooper pairing $`U_{\mathrm{sc}} < 0`$), and permanent trapping of CIPSI, EN-PT2 CIPSI, HCI, ASCI, and TrimCI on Branch A.
2. **Theorems 3–4 (Quantum Krylov Bypass & Lieb–Robinson Scaling to 120 Qubits):** Proves SKQD bypass via the bright gateway state and Lieb–Robinson localization keeping $`K_{90} = O(1)`$ and $`D_{\mathrm{SKQD}} = O(1)`$ constant as $`L_{\mathrm{drain}} \to \infty`$ ($`\dim\mathcal{H} = \Theta(L_{\mathrm{drain}}^2)`$), while SCI remains stuck at $`\Omega(1)`$ energy error.
3. **Controlled Verification Across Four Physical Regimes:**
   - **Instance A (84 qubits, $\dim = 1{,}764$, unique rank-#1 initial determinant $`|x_0\rangle`$):** $`K_{90} = 12`$ ($`0.68\%`$); all 5 SCI variants trapped at error **$`0.489670`$**; exact SKQD (`100/100` trials, $`D_{\mathrm{mean}} = 115.4 = 6.54\%`$) reaches median error **$`0.005047`$** ($`97\times`$ lower), and explicit 2nd-order Suzuki–Trotter SKQD reaches **$`0.005161`$** (`100/100`).
   - **Instance B & Scaling Family (20–120 qubits, $`\dim = 100 \to 3{,}600`$):** At 84q, SKQD ($`D_{\mathrm{mean}} = 86.0 = 4.87\%`$) achieves median error **$`0.000828`$** (**$`591\times`$ lower** than SCI; Trotter-2 `$0.000993$`, `100/100`), and matched-budget Top-$`D`$ SKQD ($`D = 60`$) reaches `$0.007995$`. At 120q, $`K_{90} = 9`$ (`0.25%`) and $`D_{\mathrm{SKQD}} = 86.3`$ (`2.40%`), beating SCI `50/50` at every system size.
   - **Broken-Symmetry Robustness ($`U_{\mathrm{dot}} = +0.005`$ / $\delta t = 0.003$, zero exact dark conservation):** All 5 SCI methods stay trapped at `0.491–0.493`; SKQD reaches `0.000657–0.000779` (`100/100`).
   - **Instance C (4-Electron Interacting Coupled Two-Leg Ladder, 24q $\dim = 4{,}356$ & 28q $`\dim = 8{,}281`$):** Even with broken dark-state symmetry ($`U_{\mathrm{dot}} = 0.015`$) at strictly matched realized size $D = 1{,}300$ ($`\varepsilon = 10^{-12}`$), CIPSI & HCI incur error **$`0.208672`$**, whereas SKQD ($`D_{\mathrm{mean}} = 1{,}296.1 < 1{,}300`$) achieves **$`0.022730`$** (**$`9.2\times`$ lower**, `10/10`).

## Contents

- [`proof.md`](proof.md): Complete self-contained proof of Theorems 1–4 and detailed benchmark tables.
- [`verify_all.py`](verify_all.py): Self-contained deterministic verification suite (`numpy`/`scipy` only, ~21 s).
- [`verification_output.txt`](verification_output.txt): Verbatim output of `python3 -B verify_all.py` (`ALL VERIFICATION CHECKS PASSED SUCCESSFULLY!`).
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
