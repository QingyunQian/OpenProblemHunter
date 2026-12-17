# Engineering & Verification Log · PC-090091 (`BB_1080_4`)

1. **Frozen input & algebraic verification:**
   - Downloaded `BB_1080_4_34to48_Hx.txt` (SHA-256 `07a8c382a2274214d734458812d4820aaa989eee43479bca47d9b22b493e21b2`) and `BB_1080_4_34to48_Hz.txt` (SHA-256 `d71244b60ae08179b5dfe6ad05baec8bf64aa232aaa87212abee8b3fdc62f88e`) from `guluchen/DistQLDPC` commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e`.
   - Verified exact bit-for-bit equality with $A = X^{15} + Y^{13} + Y^{14}$, $B = Y^{23} + X^9 + X^{17}$ on $\mathbb{Z}_{18} \times \mathbb{Z}_{30}$ under $(i, j) \mapsto 30i + j$.
   - Verified $\operatorname{rank}(H_X) = \operatorname{rank}(H_Z) = 538$, $k = 4$, $H_X H_Z^T = 0$, $\mathbf{1}_{1080} \in \operatorname{row}(H_X) \cap \operatorname{row}(H_Z)$ (even-weight parity), zero 4-cycles in $H_Z$ (girth $\ge 6$), $p_{\text{dual}}$ $X \leftrightarrow Z$ isomorphism ($d_X = d_Z$), and 5 logical coset orbits of size 3 under $\mathbb{Z}_{18} \times \mathbb{Z}_{30}$.
   - Discovered the exact $i \bmod 3$ conservation in $A^T = X^3 + Y^{17} + Y^{16}$, splitting $A^T v_R = s$ into three disjoint $180 \times 180$ blocks of rank $168$ and nullity $12$, and exhaustively proved $\min_{u \in K_c \setminus \{0\}} |u| = 66$ (so $v_L = 0 \implies |v| \ge 66$).

2. **Upper-bound search across all 15 logical cosets:**
   - Exhaustive subgroup quotient checks across all cyclic subgroups of $\mathbb{Z}_{18} \times \mathbb{Z}_{30}$ (orders $2, 3, 5, 6, 9, 10, 15, 18, 30$) found no invariant logical of weight $< 144$.
   - Parallel Stern ISD ($p = 4$), logical-augmented `QDistRnd` + OSD-2, localized Torus-Patch LNS-OSD, and Parallel Tempering Simulated Annealing (with 1-, 2-, and 3-row stabilizer moves of weight $\le 12$) across all $15$ cosets reached weight $54$ in the four non-witness coset orbits ($\{1,2,3\}, \{4,10,14\}, \{6,11,13\}, \{7,8,15\}$) and weight $48$ (and $52$ from scratch) in orbit $\{5,9,12\}$, matching the published DistQLDPC GH-146 weight-48 witness and finding no witness of weight $\le 46$.

3. **Exact lower-bound solver engineering:**
   - **v1 (`solve_pc90091.cpp` prototype):** 271 canonical `q2` classes + unit propagation + disjoint check packing; `W = 18` visited `2,803,092` nodes in `21.095 s` (skewed on `q2 = 1`).
   - **v2 (incremental `unk_cnt` + depth-4 OpenMP worklist + `rem <= 3` exact lookup):** `W = 18` dropped from `21.095 s` to `0.090 s` (`234x` speedup), reaching `W = 24` (`709,459,391` nodes) in `11.400 s` (`62.2M nodes/s`). Global 538x1080 RREF erasure gave $<1\%$ pruning at high overhead.
   - **v3–v6 (Cercelescu erasure $\text{extra} \le 3$ + Girth-$\ge 6$ pruning + peeling + exact MIS + BFS tie-break):**
     - Implementing Cercelescu's erasure bound ($\text{extra} = \text{rem} - p \le 2$) cut `W = 22` from `97.4M` to `7.0M` nodes and `W = 24` from `709.5M` to `40.15M` nodes.
     - Extending Cercelescu erasure to $\text{extra} = 3$ via Girth-$\ge 6$ untouched-check exclusions (eliminating `ucnt = 3` and constraining `ucnt = 2` and `(1,1,0)` triples) and adding sparse weight-1 row peeling + `extra = 0` fast path + `hit_syn` branching order + depth-6 task splitting cut `W = 24` further to `17,012,715` nodes (`5.715 s`) and `W = 26` to `97,253,418` nodes (`35.058 s`).

4. **Production run & independent verification:**
   - Executed `solve_pc90091 --max-w 30 --transcript-dir transcripts` (48 OpenMP threads, `nice -n 10`), certifying all even weights $W = 2, 4, \dots, 30$ as `EMPTY` (`W=28`: `568,685,237` nodes in `234.743 s`; `W=30`: `3,474,428,762` nodes in `1,566 s`, `2,453,311,419 / 2,352,582,312` erasure calls/prunes), proving $d_X = d_Z = d \ge 32$.
   - Passed `verify_all.py --ubsan --replay-w24` (pure Python invariants, witnesses, all 15 transcripts, UBSan+ASan clean replay through $W = 20$, and `-O3 -march=native` bit-exact replay through $W = 24$), `positive_controls.py` (`4 / 4`), `audit_transcripts.py` (`20,505 / 20,505` malformed mutations rejected), `sha256sum -c SHA256SUMS`, and strict zero-leak audit.
