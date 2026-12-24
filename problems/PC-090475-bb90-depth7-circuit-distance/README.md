# PC-090475 · Exact Order-720 Symmetry Obstruction and Zero-Symmetry Mixing Bounds for BB90 at Depth 7

[Proof](proof.md) · [Proposal #3708](https://github.com/OpenRSI-Foundation/physics-commons/issues/3708) · [Prior partial result #4294](https://github.com/OpenRSI-Foundation/physics-commons/issues/4294) · [Verification output](verification_output.txt) · [Research log](trace/log.md)

**Author:** Qingyun Qian (`QingyunQian`), The Hong Kong University of Science and Technology (Guangzhou)

**Status.** Major partial result building directly on Physics Commons `#4294` for the 6-cycle, one-ancilla, depth-7 circuit-level distance problem on the `[[90, 8, 10]]_2` bivariate bicycle (BB90) code. This work proves three machine-verified theorems backed by **48 independently checked positive-hint LRAT proofs**, an exact standalone C++20 6-cycle detector error model (DEM) certifier, and explicit physical witness schedules:

1. **Theorem 1 (1-Literal Cut-2 Theorem, Complete $4^8$ Repair Basis, and Multi-Hook Conservation Law):**
   - For any data qubit $q$ with opposite-check order $`(a, b, c)`$, toggling the length-2 prefix $\{a, b\}$ depends solely on the single literal $`\mathrm{el}(c, q, 1-r)`$, sharpening all 146,880 four-literal two-repair clauses of `#4294` into three-literal clauses.
   - Exhaustive meet-in-the-middle classification of all $4^8 = 65{,}536$ timing patterns across all 558 weight-10 $`X`$-logicals yields the exact subsumption-minimal repair basis per check-direction (`len1 = 0`, `len2 = 266`, `len3 = 1,626`, `len4 = 7,884`). Combined with the exact same-block binary clause `(-w, light)` (`6,480` clauses), this yields the strengthened relaxation `ex3` (`18,855` variables, `506,160` clauses; 3.3x-5.2x faster than `#4294`), with all 1,892 `len<=3` clauses independently certified across all 7,036 satisfying local orderings.
   - Establishes the exact Multi-Hook Conservation Law (`#faults + #discrepant_checks = 10` for any disjoint weight-2/weight-3 hook decomposition without collisions or timing repairs), demonstrated on an explicit aperiodic valid depth-7 schedule ([`sched_aperiodic_w7.json`](sched_aperiodic_w7.json)) obeying all local-potential equations yet having exact 6-cycle distance $`d_Z = 7`$ (6 weight-7 undetectable logical fault sets).

2. **Theorem 2 (Exact Order-720 Space-Time Automorphism Group and Complete Symmetry Obstruction):**
   - Exhaustive Tanner-graph backtracking proves $`|\operatorname{Aut}_{\mathrm{CSS}}(\mathrm{BB90})| = 360`$ — identifying the hidden Frobenius involution $`\phi_x: (i, j) \mapsto (11i \bmod 15, j)`$ alongside translations $`G = \mathbb{Z}_{15}\times\mathbb{Z}_3`$, vertical reflection $`\rho_y`$, and CSS duality $\sigma$ — and $`|\operatorname{Aut}_{\mathrm{st}}(\mathrm{BB90})| = 720`$ with time reversal $\tau$.
   - Eliminates **all 719 non-identity space-time automorphisms** of the data-order array $D$ (even when ancilla orders and idle slots break the symmetry arbitrarily): 5 prime-order translation LRAT proofs (all order-3 and order-5 elements), 11 exact fixed-point lemmas eliminating 111 involutions, and 4 LRAT proofs eliminating the remaining 80 realizable time-reversing CSS-dual involutions (with physical non-vacuity schedules in [`nonvac_schedules.json`](nonvac_schedules.json)).
   - **Corollary:** Any depth-7 schedule with $`d_{\mathrm{circ}} = 10`$ must have trivial stabilizer in $`\operatorname{Aut}_{\mathrm{st}}(\mathrm{BB90})`$ — all **720** space-time symmetry images of its data-order array $D$ must be pairwise distinct (a 16x strengthening of `#4294`'s 45-translate result).

3. **Theorem 3 (Zero-Symmetry Quantitative Mixing Bounds for Unrestricted Aperiodic Schedules):**
   - With **zero** symmetry assumptions of any kind, every depth-7 schedule with $`d_{\mathrm{circ}} = 10`$ must satisfy both:
     - **Idle-half mixing:** $`3 \le N_{011123}(X) \le 42`$ and $`3 \le N_{011123}(Z) \le 42`$ (13 LRAT proofs via exact 11-orbit reduction modulo $`G \rtimes \langle \rho_y, \phi_x \rangle`$ plus time reversal $`\tau`$), eliminating the entire generalized late-$`X`$/early-$`Z`$ family of Bravyi et al. and Cheng-Guo-Pan even with arbitrary aperiodic gate orders and up to 2 defect checks;
     - **Extreme-block mixing:** $`4 \le N_{\mathrm{blk}, L}(X) \le 41`$ and $`4 \le N_{\mathrm{blk}, L}(Z) \le 41`$ (26 LRAT proofs via exact 11-orbit reduction on both `blkXR` and `blkXL`), proving that extreme-gate block assignments must also mix strongly across checks of each type.

**Remaining Open Gap:** The unrestricted aperiodic regime with trivial stabilizer in $`\operatorname{Aut}_{\mathrm{st}}(\mathrm{BB90})`$, $`3 \le N_{011123}(X) \le 42`$, and $`4 \le N_{\mathrm{blk}, L}(X) \le 41`$ remains open.

## Package Contents

- [`proof.md`](proof.md) — Complete self-contained mathematical proof of Theorems 1-3, full 48-proof LRAT certificate table, DEM calibration table, and discussion of the open gap.
- [`verify_all.py`](verify_all.py) — Standalone Python 3 standard-library verifier (code/ranks/logicals, exact order-720 automorphism group & fixed-point lemmas, exact $4^8$ repair basis & 100% soundness certification of all 1,892 clauses, zero cross-check `nx`/`w` coupling audit, physical schedule & uniform non-vacuity checks, and deterministic `--emit-cnfs` generator for all 48 CNFs).
- [`check_lrat.cpp`](check_lrat.cpp) — Standalone C++20 positive-hint RUP/LRAT proof checker (no RAT steps, no solver trust).
- [`enum_log.cpp`](enum_log.cpp) — Standalone C++20 exhaustive low-weight logical enumerator proving $0$ logicals of weight $\le 9$, exactly $558$ of weight $10$, and $0$ of weight $11$.
- [`bb90_dem.cpp`](bb90_dem.cpp) — Standalone C++20 + OpenMP exact 6-cycle circuit-level depolarizing DEM builder and distance certifier (calibrates `bb72-ibm`, `bb90-ibm`, `bb90-cgp`, and certifies arbitrary JSON schedules).
- [`words.txt`](words.txt) — Canonical list of all 558 weight-10 $`X`$-logical bitmasks of `[[90, 8, 10]]_2`.
- [`sched_aperiodic_w7.json`](sched_aperiodic_w7.json) — Explicit aperiodic local-potential-satisfying depth-7 schedule with certified 6-cycle distance $`d_Z = 7`$ via weight-2 + weight-3 hook interaction.
- [`nonvac_schedules.json`](nonvac_schedules.json) — Four explicit valid depth-7 physical schedules satisfying all local-potential constraints and exact physical symmetry in the four realizable involution classes (`inv_class1`, `inv_class5`, `inv_class6`, `inv_class8`).
- [`run_lrat_repro.sh`](run_lrat_repro.sh) — End-to-end reproduction script regenerating all 48 deterministic CNFs, solving with CaDiCaL 2.1.2 (`--lrat=true`), checking all 48 LRAT proofs with `check_lrat`, running the truncated-proof negative control, and running `enum_log` and `bb90_dem`.
- [`verification_output.txt`](verification_output.txt) — Complete recorded output from running `run_lrat_repro.sh`, including all 48 deterministic CNF SHA-256 hashes, LRAT empty-clause IDs, RUP step counts, negative control rejection, and exact 6-cycle DEM calibrations.
- [`trace/log.md`](trace/log.md) — Chronological research and verification log.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 checksums of all package files.

## Reproduction

Requirements: Python 3.10+ (standard library only, run with assertions enabled — do not pass `-O`), `g++` with C++20 and OpenMP, and CaDiCaL 2.1.2+ on `PATH` (or passed via `CADICAL=/path/to/cadical`) for regenerating the 48 text LRAT proofs (~8 GiB temporary disk if `KEEP_LRAT=1`; deleted per-proof after verification by default).

Quick verification without re-solving SAT (~10 seconds):
```sh
python3 verify_all.py --check-len4
g++ -O3 -std=c++20 -o enum_log enum_log.cpp && ./enum_log words.txt
```

Full end-to-end reproduction (all 48 LRAT proofs + negative control + exact 6-cycle DEM calibrations):
```sh
JOBS=16 DEM_THREADS=16 bash run_lrat_repro.sh
```

## References

- Sergey Bravyi, Andrew W. Cross, Jay M. Gambetta, Dmitri Maslov, Patrick Rall, and Theodore J. Yoder, *High-threshold and low-overhead fault-tolerant quantum memory*, Nature **627**, 778–782 (2024), [doi:10.1038/s41586-024-07107-7](https://doi.org/10.1038/s41586-024-07107-7), [arXiv:2308.07915](https://arxiv.org/abs/2308.07915).
- Eugenio Durazo Rocha, Olai Å. Mostad, Hsuan-Yin Lin, and Eirik Rosnes, *Local Automorphism-Aware Syndrome Compilation for General Quantum LDPC Codes*, [arXiv:2609.40319](https://arxiv.org/abs/2609.40319) (2026).
- Bin Cheng, Naixu Guo, and Feng Pan, *Certifying quantum code and circuit distances at scale*, [arXiv:2611.08247](https://arxiv.org/abs/2611.08247) (2026).
- QArena BB90 circuit-distance benchmark, [https://qarena.ai/b/bbdcirc](https://qarena.ai/b/bbdcirc).
- Physics Commons Proposal `#3708` (`PC-90475`), [https://github.com/OpenRSI-Foundation/physics-commons/issues/3708](https://github.com/OpenRSI-Foundation/physics-commons/issues/3708).
- Physics Commons Partial Solution `#4294`, [https://github.com/OpenRSI-Foundation/physics-commons/issues/4294](https://github.com/OpenRSI-Foundation/physics-commons/issues/4294).

## License

Text and data are licensed under CC BY 4.0. Code is licensed under Apache-2.0.
