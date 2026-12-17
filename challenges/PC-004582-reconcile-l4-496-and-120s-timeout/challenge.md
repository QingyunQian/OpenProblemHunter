# [Challenge] PC-4582: Problem remains marked open despite Machine-verified Grade A full Lean proof #496, and its 120 s comparator timeout rejects the accepted proof

### Problem

PC-4582

### Challenge type

Checker or verification specification is wrong

### Description

`PC-004582` (*Exhaustiveness of leading light-cone transfer-matrix eigenvectors for operator entanglement in generic clean dual-unitary circuits*) has two concrete defects in catalog snapshot `742c28af8d0e150fa3a8535785bf1d32df3d883c` and its registered Lean comparator configuration:

1. **Stale `open` / `still_open` catalog state contradicting its own Machine-verified Grade A full Lean proof (`#496`):**
   - `PC-004582` asks to prove that for every local dimension $d \ge 2$ and every finite light-cone width $x \ge 1$, the $x + 1$ nested replica-pairing vectors span the peripheral eigenvectors ($|\lambda| = 1$) of both 4-replica transfer matrices $H_x[1]$ and $V_x[1]$ (Eqs. (37)–(38) of Bertini, Kos, and Prosen, `arXiv:1909.07407`) for almost every dual-unitary gate $U = (u_1 \otimes u_2) S \exp(i J S_3 \otimes S_3) (u_3 \otimes u_4)$ under independent Haar unitaries $u_j \in U(d)$ and Lebesgue-a.e. $J$.
   - Accepted submission `#496` (11 Dec 2026, `status: "Machine-verified"`, `grade: "A"`, commit `e807343d093ae14a9c171c7780ef9bdd414fd159`) **proved the complete registered Lean theorem `dual_unitary_peripheral_eigenvectors_ae`** across all $d \ge 2$, all finite widths $x \ge 1$, and both transfer directions (`H_x[1]` and `V_x[1]`). The official Physics Commons automatic checking program returned:
     ```json
     {"valid": true, "level": "A", "milestone": "L4", "score": 1}
     ```
     (`accepted 1/1: ['dual_unitary_peripheral_eigenvectors_ae']`), and `#496`'s full result is already recorded as `settled[0]` on `PC-004582`.
   - Despite this kernel-verified full proof of the entire registered Lean statement, catalog snapshot `742c28af8d0e150fa3a8535785bf1d32df3d883c` still lists `PC-004582` as `status: "open"`, `community_status: null`, and keeps `still_open` repeating the full original problem statement (citing `arXiv:2601.22375`, Lecture 3, Sec. 3.1.1 as `still_open_source`).

2. **Incompatible 120-second comparator timeout in the task package:**
   - The registered task checker specifies a `120`-second comparator timeout budget.
   - As documented in `#496` (`check_output_120s.txt` vs `check_output.txt`), both local reruns of the unmodified task checker on `#496`'s accepted `Solution.lean` under the listed `120`-second budget **failed by timeout** at `123.70 s`:
     ```json
     {"valid": false, "level": null, "milestone": null, "score": null, "message": "accepted 0/1: []; time all:123s; rejected ['dual_unitary_peripheral_eigenvectors_ae']; first rejection [dual_unitary_peripheral_eigenvectors_ae]: timeout"}
     ```
   - The exact same unmodified `Solution.lean` passed in `195.94 s` locally when given a `240 s` budget, and took **`401 s`** on the official Physics Commons intake runner (`time all:401s`, which accepted it only because the server-side runner used a higher timeout than the `120 s` budget documented in the task package). Thus the documented `120 s` comparator timeout is too tight to accept even the platform's own Machine-verified Grade A full proof.

#### Minimal replacement / fix

1. Update `PC-004582`'s catalog metadata (`status`, `community_status`, and `still_open`) to reflect that the full registered statement (`dual_unitary_peripheral_eigenvectors_ae`, all $d \ge 2$, all finite $x \ge 1$) has been formally proved and `Machine-verified` (Grade A, `L4`, score `1`) by `#496`, replacing `still_open` with any genuinely open follow-up (or marking the problem resolved pending specialist review of the Lean formalization's fidelity to `arXiv:1909.07407`).
2. Raise the documented comparator timeout in the `PC-004582` task package from `120 s` to at least `600 s` so it is consistent with the official intake runner (`401 s`) and reproduces the `valid: true, milestone: L4` verdict on accepted proof `#496`.

#### Unaffected scope

Accepted Machine-verified Grade A submission `#496`, the mathematical problem statement, and the references to Bertini–Kos–Prosen (`arXiv:1909.07407`) and Bertini (`arXiv:2601.22375`) remain valid and should be preserved intact.

### Evidence and references

1. **Self-contained first-principles verification (`verify.py`):** Explicitly constructs $U = (u_1 \otimes u_2) S e^{i J S_3 \otimes S_3} (u_3 \otimes u_4)$, verifies unitarity and dual unitarity ($\|\tilde{U}^\dagger \tilde{U} - I\| < 10^{-13}$), builds the exact folded 4-replica transfer matrices $H_x[1]$ and $V_x[1]$ (dimension $d^{4x}$) for $(d=2, x=1)$, $(d=2, x=2)$ ($\dim = 256$), and $(d=3, x=1)$ ($\dim = 81$), and verifies across independent generic Haar–Lebesgue draws that:
   - All $x + 1$ nested pairing vectors $|\circ\rangle^{\otimes k} \otimes |\square\rangle^{\otimes(x-k)}$ are linearly independent exact eigenvalue-$1$ eigenvectors of both $H_x[1]$ and $V_x[1]$ (residual $\le 1.8 \times 10^{-15}$).
   - The peripheral eigenspace ($|\lambda| = 1$) has exact dimension $x + 1$ with a strict spectral gap $|\lambda_{x+2}| < 1$ (e.g., `0.621–0.979`), matching `#496`.
   - At the measure-zero non-generic SWAP gate ($J = 0, u_j = I$), `n_periph = 16 > x + 1 = 2`, confirming necessity of the almost-everywhere quantifier.
2. **Accepted Machine-verified Grade A full Lean proof & timeout logs:** Physics Commons [#496](https://github.com/OpenRSI-Foundation/physics-commons/issues/496) (`Machine-verified`, Grade A, 11 Dec 2026; `youn34756-ship-it/PC-004582`, commit `e807343d093ae14a9c171c7780ef9bdd414fd159`):
   - `check_output_120s.txt`: timeout failure (`valid: false`, `wall=123.70 seconds`) under the listed `120 s` budget.
   - `check_output.txt`: pass (`valid: true, level: A, milestone: L4, score: 1`, `wall=195.94 seconds`) under a `240 s` budget.
   - Official intake comment on `#496`: pass (`valid: true, level: A, milestone: L4, score: 1`, `accepted 1/1: ['dual_unitary_peripheral_eigenvectors_ae']; time all:401s`).
3. **Foundational reference:** B. Bertini, P. Kos, and T. Prosen, *"Operator Entanglement in Local Quantum Circuits I: Chaotic Dual-Unitary Circuits"*, SciPost Phys. 8, 067 (2020), [arXiv:1909.07407](https://arxiv.org/abs/1909.07407) (Sec. 4, Eqs. (37)–(38)).
4. **Catalog snapshot inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` entry `PC-004582`.

### Affected submission

- https://github.com/OpenRSI-Foundation/physics-commons/issues/496 (preserved; Machine-verified Grade A full proof that resolves `PC-004582` completely and exposes the `120 s` local comparator timeout defect)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-004582`, **status:** `open`, **community_status:** `null`, **checker:** `Lean statement`, **verification:** `lean`
- **settled[0]:** *"For each local dimension $d\ge 2$, Lean proves that for almost every registered gate draw, at every width and for both transfer directions, the nonzero peripheral eigenvectors are exactly the nonzero vectors in the registered pairing space. Their eigenvalue is one. The proof derives a dephasing…"* (`https://github.com/OpenRSI-Foundation/physics-commons/issues/496`)
- **still_open:** *"Consider a translation-invariant one-dimensional brickwork circuit obtained by repeating one deterministic gate U on adjacent d-level sites, with d≥2."* (`still_open_source`: `https://arxiv.org/abs/2601.22375`, `Lecture 3, Sec. 3.1.1`)
