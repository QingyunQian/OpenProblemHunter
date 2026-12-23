# PC-90148 — Independent Solution Review of Physics Commons #2191

Independent mathematical, computational, and literature review of Physics Commons solution issue [#2191](https://github.com/OpenRSI-Foundation/physics-commons/issues/2191) (`[PC-90148] Solution: no transitive local symmetry group for any complete two-qutrit MUB`) by Xinglang Zhang and Zhiqing Cui, pinned at commit [`04a88326731d60d3d3580e1ae9d24bbd056709fb`](https://github.com/DelicateNorman/pc-90148/tree/04a88326731d60d3d3580e1ae9d24bbd056709fb), addressing problem [#1804](https://github.com/OpenRSI-Foundation/physics-commons/issues/1804) (`PC-90148`).

## Verdict

**Confirmed correct.** Every step of the proof (`proof.md` / `proof.pdf` Sections 1–5), the projective $`A_6`$ and $`3.A_6`$ reduction, both projective commutator signs $e=\pm 1$ and both charts ($`c=0, c\ne 0`$), all eight Nullstellensatz integer certificates (`cert.json`), the verbatim script replays (`verify.py`, `audit.py`, `derive.py`), and all cited literature references hold without gap or error. The submission accurately labels itself as a `partial result` and does not overclaim an unrestricted disproof of `PC-90148`.

## Files in this directory

- `review_report.md` — Line-by-line mathematical audit, problem-solution alignment check, replay summary, and literature verification.
- `independent_check.py` — Standalone Python 3.12 verification script (`sympy`, `numpy`) built from scratch without reusing any author code. Includes a positive control at $d=4$ (two qubits, 5 iso-entangled MUBs with transitive $`A_5 \le PU(2)\times PU(2)`$), $`3.A_6 \le SU(3)`$ projective group closure checks ($`|\text{proj}|=360`$), direct SymPy `Poly` expansion of all eight Nullstellensatz identities, and simplex unisolvence verification.
- `replay_output.txt` — Verbatim stdout and timings from replaying `#2191` (`verify.py`, `audit.py`, `derive.py`) and `independent_check.py`.
- `issue.md` — Formatted Physics Commons `[Solution review]` issue body.
- `SHA256SUMS` — Checksums for all artifacts (excluding `issue.md` and `SHA256SUMS`).

## Reproduce

Place `cert.json` from `DelicateNorman/pc-90148` commit `04a88326731d60d3d3580e1ae9d24bbd056709fb` in the working directory and run with Python 3.12+ (`sympy`, `numpy`) and assertions enabled (`-B` without `-O`):

```sh
python3 -B independent_check.py
```

Expected runtime is ~17–19 seconds (single-threaded) and exit code `0`, confirming:
1. **$`d=4`$ positive control**: Czartowski et al. Appendix A 20-ray 5-MUBs, $`H_{\text{sym}} \cong A_5`$ ($`|G|=60`$), exact local factorization $`T H_{\text{sym}} T^\dagger \le PU(2)\times PU(2)`$, uniform purity $4/5$, and exact verification of Eqs. (1)–(2) across all 60 group elements.
2. **Five-cycle norms & $`A_6`$ combinatorics**: Exhaustive verification of the five-cycle $`|\operatorname{tr}|^2`$ spectrum $`\{9, 4\pm\sqrt{5}, (3\pm\sqrt{5})/2\}`$, rational products $\{1, 11\}$, and all $`A_6`$ permutation relations ($`360`$ elements, $80$ order-$`3`$ elements conjugate into $P$, $`N_{A_6}(P)=36`$, $10$ partitions).
3. **$`3.A_6 \le SU(3)`$ closure & compressions**: Exact projective closure $`|3.A_6/Z| = 360`$ for all four $`(s,j)\in\{\pm 1\}^2`$, eigenspace $E$ of $`R_1\otimes R_e`$, reflection $H$, and compressions of $X\otimes X$ and $`XZ_1\otimes XZ_e`$.
4. **Symbolic polynomial certificates & unisolvence**: Exact zero residual in $`\mathbb{Q}[x,y,u,v]`$ (or $`\mathbb{Q}[u,v]`$) for all 8 identities in `cert.json`, plus unit-lower-triangular simplex unisolvence at $`(n=2,D=5)`$ ($`21\times 21`$) and $`(n=4,D=7)`$ ($`330\times 330`$).
