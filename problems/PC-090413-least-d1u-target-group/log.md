# Research and Verification Log — PC-90413

## 1. Baseline Audit and Problem Setup
- Inspected Physics Commons issue `#3543` (`PC-90413`), related issues `#3041`, `#3243`, and `#3301`, and the pinned baseline repository (`hmyuuu/OP`, commit `c69c0c2ad698e907a82ca092f3fd0a089de5f190`, `research/OP-0001-least-d1u-target/{proposal.md,README.md,verify_all.py,log.md,sources.md}`).
- Confirmed zero concurrent submissions on `PC-90413` / `PC-090413` / `#3543`.
- Baseline state: $d + 2 \le N(d) \le C(d) \le 2p$ ($d$ odd) / $3p$ ($d$ even) via McConnell–Gross, plus Roy–Scott $q \equiv 1 \pmod d$; $N(14) = 20$; $23 \le N(20) \le 31$; $25 \le N(21) \le 31$; $35 \le N(33) \le 61$; `#3243` cyclotomic witnesses $N(34) \le 79$ and $N(38) \le 97$.

## 2. Analytic Frontier A — General Upper Bound (Theorem 2)
- Analyzed why McConnell–Gross suffers a factor-$3$ penalty on even $d$ (using $C_3$ to separate wrap-around shifts when $d$ is even, since $x \bmod 2$ fails to change parity on wrap-around when $d$ is even).
- Constructed a hybrid parity-plus-multiplicative map factoring $d = h t$ with $t$ odd (optimally $h = 2^e$, the exact $2$-part of $d$) and using $f(j t + u) = (u \bmod 2,\; \omega^j r^u) \in C_2 \times \mathbb{F}_q^+$ for any prime power $q \ge d + 1$ with $h \mid (q - 1)$.
- Because $t$ is odd, wrap-around in $u$ flips the $C_2$ coordinate while the carry into $j$ shifts $\omega^j$ cleanly inside $\mathbb{F}_q^\times$; exact exponent bounds $1 \le kM + s \le q - 2$ and $1 \le (k+1)M + s - t \le q - 2$ establish d1u injectivity for both cyclic $C_d$ and direct-product $C_h \times C_t$ domains.
- Proved Corollary 2.2 ($2q$ for all $d \equiv 2 \pmod 4$) and Corollary 2.3 ($N(d) \le C(d) \le (2 + o(1))d$ on natural density $1$ of all integers via PNT in arithmetic progressions modulo $2^e$).
- Audited Theorem 2 across all $2 \le d \le 60$ and all open $d \le 125$ in `verify_all.py` using explicit finite-field polynomial arithmetic.
  - **Honesty catch during audit:** Comparing against *all* prime-power Roy–Scott fields $q = p^r \equiv 1 \pmod d$ revealed that $d = 62$ already admits $q = 125 = 5^3 \equiv 1 \pmod{62}$ ($< 134$) and $d = 119$ already admits $q = 239 \equiv 1 \pmod{119}$ ($< 242$). Both were cleanly excluded from the "beats both MG and RS" record list, leaving **12** verified open dimensions $d \le 125$ where Theorem 2 strictly improves on *both* McConnell–Gross and Roy–Scott (`34, 38, 76, 92, 94, 104, 110, 115, 117, 118, 122, 123`), including slashing `#3243`'s cyclotomic records at $d = 34$ ($79 \to 74$) and $d = 38$ ($97 \to 82$).

## 3. Analytic Frontier B — General $n = d + 2$ Lower Bound (Theorem 1) & Proposition 3
- Generalized the `#3301` sign-sum observation at $d = 20 \to 22$ to all even $d$ at $n = d + 2 = 2^k m$: unique involution $t$ forces $B \cong C_{2^k} \times B_{\mathrm{odd}}$ and $u_a + v_a = t$, making every autocorrelation $R_\eta(a)$ purely imaginary for $\eta = \eta_0 \otimes \chi$ ($\eta_0$ faithful on $C_{2^k}$), which cancels in $|S_{\psi,\chi}|^2 = d$ for every real $\psi \in \widehat{A}$ and every $\chi \in \widehat{B_{\mathrm{odd}}}$.
- Derived Corollary 1.1 (Menon–Hadamard difference set for $k = 1$, forcing every non-square $d \equiv 0 \pmod 4$ to satisfy $N(d) \ge d + 3$), Corollary 1.2 (Galois-theoretic prime-splitting obstruction forcing $2 \mid v_p(d)$ for every odd prime $p \equiv -1 \pmod{2^k}$ when $k \ge 2$), and Corollary 1.3 (natural density $1$ of all even integers via CRT and Dirichlet's $\sum_{p \equiv -1 \pmod{2^k}} 1/p = \infty$).
- Verified sharpness at both $k = 1$ ($C_4 \to C_6$) and $k = 2$ ($C_2 \to C_4$), including direct numerical verification of $u_a + v_a = t$, $R_\eta(a) \in i\mathbb{R}$, $|S_{\psi,\chi}|^2 = d$, and zero off-zero autocorrelation on $B_{\mathrm{odd}}$.
- **Bug catch leading to Proposition 3:** An early exploratory Python check for coset-exponential maps on $C_2 \times C_{10}$ skipped pairs with $u + v = 0$, falsely suggesting an antiperiodic map $C_2 \times C_{10} \to C_{31}$. When fed into our C++ block solver's live positive-control assertion, `valid_block_internal` immediately rejected it. Investigating the collision led directly to proving **Proposition 3**: no d1u map on any abelian group $A$ with $\operatorname{rank}_2(A) \ge 2$ can be antiperiodic ($f(x + a_0) = -f(x)$). General tabu search without antiperiodicity then found the verified non-cyclic witness $C_2 \times C_{10} \to C_{37}$.

## 4. Computational Frontier C — Exact Exclusions & Heuristic Searches

### 4.1 Exact $2$-Adic Quotient Lifting for $d = 20 \to |B| = 24$
- Excluded $C_2^2 \times C_6$ analytically ($|B[2]| = 8 > 4$).
- Implemented exact $2$-adic lifting through $H_2 \leftarrow H_4 \leftarrow H_8$ in both C++ (`cpp/excl_20_24_quot.cpp`, brute-force $Y$ at stage 2) and pure standard-library Python (`verify_all.py`, $\mathbb{F}_2$-linearly accelerated Gray-code enumeration at stage 2).
- Both independent implementations agreed bit-for-bit on all four remaining pairs:
  - $C_2 \times C_{10} \to C_2 \times C_{12}$: `bin=12, c4=4, h8=0`
  - $C_2 \times C_{10} \to C_{24}$: `bin=37, c4=74, h8=0`
  - $C_{20} \to C_2 \times C_{12}$: `bin=203, c4=468, h8=0`
  - $C_{20} \to C_{24}$: `bin=436, c4=1256, h8=0`

### 4.2 Exact Block Exhaustions for $d = 20$ ($|B| \in \{23, 25, 26, 27\}$) and $d = 21$ ($|B| \in \{25, 26\}$, $C_3^3$)
- Designed and implemented OpenMP C++ block-decomposition branch-and-bound solvers (`cpp/excl_20_blocks.cpp` on $C_5 \times H$ and `cpp/excl_21_blocks.cpp` on $C_7 \times C_3$) executed on multi-core x86_64 Linux compute nodes.
- **Verification & bug-catch discipline:**
  - Verified live positive controls (`C20 -> C31`, `C2xC10 -> C37`, `C21 -> C31`) in both solvers.
  - Cross-checked `C20 -> C23` (`1,468,544,905` nodes with lookahead vs `1,513,804,332` without) and `C21 -> C23` (`3,102,459,618` nodes with stabilizer + lookahead vs `3,199,105,330` without; reproducing the baseline `#3543` exclusion).
  - **Subgroup audit catch:** While testing extensions to $|B| = 28$ (`C2 x C14`), an audit revealed that our prototype automorphism enumeration for `facs = {2, 14}` listed $24$ maps instead of the full $36$-element group $\mathrm{GL}(2, 2) \times C_7^\times$ and was not closed under composition. The order-$28$ test was immediately aborted and zero order-$28$ claims were made. We fixed the representation to elementary divisors `{2, 2, 7}`, added explicit runtime homomorphism and subgroup-closure assertions to `GroupB::init()`, and independently audited all $7$ automorphism groups used in Theorem 4 (`C23: 22`, `C25: 20`, `C5^2: 480`, `C26: 12`, `C27: 18`, `C3xC9: 108`, `C3^3: 11232`) inside `verify_all.py`.
- Completed all $14$ remaining $(A, B)$ pairs for $d = 20, |B| \in \{23, 25, 26, 27\}$ (all `found = 0`, establishing $N(20) \ge 28$) and all $3$ targets for $d = 21, |B| \in \{25, 26\}$ plus $C_3^3$ at $|B| = 27$ (all `found = 0`, establishing $N(21) \ge 27$).

### 4.3 Unsuccessful / Incomplete Searches (Recorded for Completeness)
- **Heuristic local/tabu/equivariant witness searches** (all with collision-energy objective $E = 0$ required for d1u):
  - Found genuine $E = 0$ cyclic-target antiperiodic witnesses $C_{34} \to C_{75}$ and $C_{38} \to C_{95}$, and non-cyclic $C_2 \times C_{10} \to C_{37}$.
  - Did **not** reach $E = 0$ below baseline witnesses on $d = 20$ (`best E = 5` at $C_{29}$ antiperiodic), $d = 21$ (`best E = 3` at $C_{30}$ even), $d = 33$ (`best E = 7` at $C_2^2 \times C_{13}$, `10` at $C_{49}$, `12` at $C_{59}$ even; equivariant solver reproduced $d = 33 \to C_{61}$ with $h = 3$ in $4.00\text{s}$ as a positive control after fixing a `move_delta` state-restore bug), or $d = 35$ (`best E = 3` at $C_{61}$ with $h = 5$).
- **Abandoned / incomplete exclusions:**
  - Pure-Python profile enumeration for $d = 33 \to C_{35}$ stalled at weight $w = 21$ and was abandoned.
  - Exhaustive block searches at $d = 21 \to C_3 \times C_9, C_{27}$ and $d = 20 \to |B| = 28$ were not completed and are left honestly open.

## 5. Final Verification Run
- Executed `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B -IS -W error verify_all.py > verification_output.txt`: completed in `14.94s`, exit code `0`, ending with `ALL CHECKS PASSED`.
- Executed `--python-only` mode: completed in `9.84s`, exit code `0`, ending with `ALL CHECKS PASSED`.
- Piped all $19$ explicit witnesses through the proposal's standalone checker (`hmyuuu/OP` commit `c69c0c2ad698e907a82ca092f3fd0a089de5f190`, `verify_all.py --check-map -`): all $19$ returned `PASS d1u` with exit code `0`.

Revision of #3920. The historical comparison omitted the odd prime-power lift. Tables 3–4 and block_replay.txt supersede historical search counts. All shape denominators match the completed counts. The default verifier now tests both order-d+1 counterexamples, the q=d=3 example, and the comparison lists.
