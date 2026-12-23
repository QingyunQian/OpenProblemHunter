# Research and Verification Log — PC-090475 (BB90 Depth-7 Circuit Distance)

**Author:** Qingyun Qian (`QingyunQian`)
**Target problem:** `PC-090475` / `PC-90475` (Physics Commons `#3708`), building directly on partial result `#4294`.

## Chronological Summary of Derivations, Experiments, and Dead Ends

1. **Exact 6-Cycle DEM Implementation and Calibration (`bb90_dem.cpp`):**
   - Built a standalone C++20 + OpenMP exact 6-cycle circuit-level depolarizing detector error model (DEM) builder and branch-and-bound distance certifier with a sound greedy detector-packing lower bound (no Stim or external libraries).
   - Calibrated against all published reference schedules:
     - `[[72, 12, 6]]_2` (`bb72-d7`) IBM standard schedule: 252 detectors, 2,232 merged columns, certified $d_Z = 6$ (912 fault sets) and $d_X = 6$ (1,524 fault sets).
     - `[[90, 8, 10]]_2` (`bb90-d7`) IBM standard schedule: 315 detectors, 2,790 merged columns, certified $d_Z = 8$ (1,665 fault sets) and $d_X = 8$ (3,240 fault sets).
     - `[[90, 8, 10]]_2` (`bb90-d7`) Cheng-Guo-Pan optimal uniform schedule (`arXiv:2611.08247`): 315 detectors, 2,790 merged columns, certified $d_Z = 9$ (7,470 fault sets) and $d_X = 9$ (9,135 fault sets), matching the exact total 16,605 minimum-weight fault sets.

2. **Exhaustive Low-Weight Logical Enumeration (`enum_log.cpp`):**
   - Verified $\operatorname{rank}(H_X) = \operatorname{rank}(H_Z) = 41$ ($k = 8$) and $\mathbf{1}^{90} = \sum_{c=0}^{44} H_Z[c] = \sum_{c=0}^{44} H_X[c]$, proving all logical operators have even weight.
   - Exhaustively enumerated all $X$-logicals of weight $\le 11$ by backtracking over translation representatives: 0 logicals of weight $\le 9$ ($d_{\mathrm{code}} = 10$), exactly 558 distinct weight-10 $X$-logicals (overlap distribution with $X_0$: `{0: 298, 1: 156, 2: 96, 3: 8}`, covering all 15 site pairs and 8 site triples), and 0 weight-11 $X$-logicals.

3. **1-Literal Cut-2 Theorem, Exact $4^8$ Repair Basis, and Multi-Hook Analysis (`verify_all.py`):**
   - Observed that for any data qubit $q$ with opposite-check order $(a, b, c)$ in reading direction $r$, toggling the prefix $\{a, b\}$ (`cut=2`) depends solely on the single literal $\mathrm{el}(c, q, 1-r)$ ($c$ is last on $q$), eliminating one redundant literal from every 4-literal two-repair clause in `#4294`.
   - Ran an exhaustive meet-in-the-middle search over all $4^8 = 65,536$ timing combinations on $S = W \setminus \{q_k, q_l\}$ across all 558 weight-10 logicals, yielding the exact subsumption-minimal repair basis per check-direction: `len1 = 0`, `len2 = 266`, `len3 = 1,626`, `len4 = 7,884`.
   - Combined the 1,892 minimal `len<=3` exact repair clauses with the exact same-block binary clause `(-w(c,k,l,z,r), light(c,r))` (6,480 clauses) to obtain the strengthened relaxation `ex3` (18,855 variables, 506,160 clauses), achieving a 3.3x-5.2x SAT speedup over `#4294`'s encoding on the prime-order translation benchmarks.
   - Independently certified all 1,892 minimal repair clauses across all 7,036 satisfying local opposite-check orderings and verified zero cross-check coupling of ancilla-dependent variables (`nx`, `w`).
   - Derived the Multi-Hook Conservation Law (`#faults + #discrepant_checks = 10` for any disjoint decomposition of a weight-10 logical into weight-2/weight-3 hooks and data faults without collisions or timing repairs). Using parallel tempering over the local-potential manifold, constructed an explicit aperiodic valid depth-7 schedule (`sched_aperiodic_w7.json`, trivial automorphism stabilizer) that obeys all local-potential equations yet has exact $d_Z = 7$ via 6 weight-7 undetectable logical fault sets combining one weight-2 hook, one weight-3 hook, and 5 data faults.

4. **Search and Solver Benchmarks on Unrestricted Aperiodic Schedules (Negative / Undecided Results):**
   - Benchmarked CaDiCaL 2.1.2 (`--stabilizeonly=true`) vs Kissat 4.0.2 on `ex3`; CaDiCaL was 3.0x-4.6x faster and natively produces positive-hint LRAT proofs.
   - Tested compact 72-state per-check encodings, global Sinz cardinality counters for $\sum_c L(c) = 45$, and multi-threaded clause-sharing CaDiCaL portfolios; all degraded conflict rate compared to standalone `--stabilizeonly=true` CaDiCaL on `ex3`.
   - Ran a 44-core standalone CaDiCaL portfolio (~11 CPU-hours) on the completely unrestricted `ex3` and `ex3 + weight-3` formulas; all workers remained undecided (`UNKNOWN`).
   - Ran 80-core parallel tempering (`pt_bb90_v3`) in the local-potential manifold: found aperiodic near-misses surviving 163/180 of `#4294`'s 1-repair+2-repair checks, of which 151/180 were killed by `ex3` (67 by 3-literal cut-2 forks, 67 by 3-chain/4+ exact repairs, 17 by `#4294` checks).
   - These negative experiments are documented openly and excluded from the formal proofs.

5. **Exact Order-720 Space-Time Automorphism Group and Complete Symmetry Obstruction:**
   - Exhaustive Tanner-graph backtracking established $|\operatorname{Aut}_{\mathrm{CSS}}(\mathrm{BB90})| = 360$, identifying a previously unexploited order-2 Frobenius automorphism $\phi_x: (i, j) \mapsto (11i \bmod 15, j)$ that fixes $A = x^9 + y + y^2$ pointwise and swaps $x^2 \leftrightarrow x^7$ in $B = 1 + x^2 + x^7$, alongside translations $G = \mathbb{Z}_{15} \times \mathbb{Z}_3$, vertical reflection $\rho_y: (i, j) \mapsto (i, -j)$, and CSS duality $\sigma$.
   - Including time reversal $\tau$ gives $|\operatorname{Aut}_{\mathrm{st}}(\mathrm{BB90})| = 720$ with exact order histogram `{1:1, 2:191, 3:8, 5:4, 6:232, 10:124, 15:32, 30:128}`.
   - Proved all 8 order-3 and 4 order-5 elements are pure translations (5 LRAT UNSAT proofs).
   - Partitioned all 191 involutions into 15 conjugacy classes: 11 classes (111 involutions) were eliminated by exact fixed-point lemmas (time-reversal fixed checks, spatial fixed data qubits with swapped incident checks, or non-time-reversed duality swapping an overlapping $(X_c, Z_d)$ pair).
   - The remaining 4 conjugacy classes (80 time-reversing CSS-dual involutions, sizes 45, 15, 15, 5, all free on checks and data qubits) were proved nonempty under physical depth-7 + local-potential rules via explicit witnesses (`nonvac_schedules.json`) and proved UNSAT at $d_{\mathrm{circ}} = 10$ via 4 independently verified LRAT proofs, proving that every $d_{\mathrm{circ}} = 10$ schedule must have trivial stabilizer in $\operatorname{Aut}_{\mathrm{st}}(\mathrm{BB90})$ (720 distinct data-order images).

6. **Zero-Symmetry Quantitative Mixing Bounds (Completely Aperiodic):**
   - Established the unconditional conservation laws $N_{011123}(X) + N_{011123}(Z) = 45$ and $N_{\mathrm{blk}, L}(X) + N_{\mathrm{blk}, L}(Z) = 45$ (from the $f = 0$ perfect matching between checks and data qubits).
   - Derived the exact 11-orbit symmetry reduction modulo $G \rtimes \langle \rho_y, \phi_x \rangle$ for unordered defect pairs $\{c_1, c_2\} \subset G$: canonical representatives `u in {1, 3, 4, 6, 7, 9, 10, 15, 16, 18, 19}`.
   - Proved $3 \le N_{011123}(X) \le 42$ and $3 \le N_{011123}(Z) \le 42$ via 13 LRAT proofs (`m=0`, `m=1`, and all 11 `m=2` orbits + time reversal $\tau$).
   - Proved $4 \le N_{\mathrm{blk}, L}(X) \le 41$ and $4 \le N_{\mathrm{blk}, L}(Z) \le 41$ via 26 LRAT proofs (`m=0`, `m=1`, and all 11 `m=3` orbits on both `blkXR` and `blkXL`).
   - Also tested `m=3` for `MIX_L`, layer-3 block-synchronization, and block-only periodicity; these timed out within our per-instance budget and are excluded from the proved theorems.

7. **End-to-End Deterministic Reproduction and Independent Verification:**
   - Verified byte-for-byte determinism of all 48 emitted CNFs across distinct `PYTHONHASHSEED` values.
   - Regenerated and independently verified all 48/48 positive-hint LRAT proofs with `check_lrat.cpp`, confirmed rejection of a truncated LRAT proof (negative control), and ran `enum_log` and `bb90_dem` calibrations and physical controls end-to-end.
