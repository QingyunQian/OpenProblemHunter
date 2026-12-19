# PC-90413 · Structural Bounds and Exact Finite Exclusions for the Least d1u Target Group

Partial result package for Physics Commons problem **PC-90413** (`OpenRSI-Foundation/physics-commons#3543`): *"How small can the target group be in the Roy–Scott construction of weighted 2-designs?"*

## Headline Results

- **Theorem 1 (Universal $n = d + 2$ Cyclotomic Obstruction for Even $d$):** For any even $d$ with $d + 2 = 2^k m$ ($m$ odd, $k \ge 1$), any d1u map $f : A \to B$ with $|B| = d + 2$ forces $B \cong C_{2^k} \times B_{\mathrm{odd}}$ and $|S_{\psi,\chi}|^2 = d$ for every real $\psi \in \widehat{A}$ and $\chi \in \widehat{B_{\mathrm{odd}}}$. This excludes $n = d + 2$ for **every non-square $d \equiv 0 \pmod 4$** (Corollary 1.1), forces $2 \mid v_p(d)$ for every prime $p \equiv -1 \pmod{2^k}$ when $k \ge 2$ (Corollary 1.2), and proves **$N(d) \ge d + 3$ for natural density $1$ of all even integers** (Corollary 1.3). Both $k = 1$ ($C_4 \to C_6$) and $k = 2$ ($C_2 \to C_4$) are sharp.
- **Theorem 2 (Universal $2q$ Upper-Bound Construction):** Writing $d = h t$ with $t$ odd (optimally $h = 2^e$, the exact $2$-part of $d$), any prime power $q \ge d + 1$ with $h \mid (q - 1)$ yields an explicit d1u map $C_d \to C_2 \times \mathbb{F}_q^+$ (and $C_h \times C_t \to C_2 \times \mathbb{F}_q^+$). This gives $N(d) \le C(d) \le 2q$ for every $d \equiv 2 \pmod 4$ (slashing McConnell–Gross's $3p$ by $3/2$), proves **$N(d) \le C(d) \le (2 + o(1))d$ on natural density $1$ of all integers**, and sets **12 new upper-bound records** on open dimensions $d \le 125$ strictly beating *both* McConnell–Gross and Roy–Scott (including $N(34) \le \mathbf{74}$ beating `#3243`'s $79$, $N(38) \le \mathbf{82}$ beating `#3243`'s $97$, $N(76) \le \mathbf{162}$, $N(92) \le \mathbf{194}$, $N(94) \le \mathbf{194}$, $N(104) \le \mathbf{226}$, $N(110) \le \mathbf{226}$, $N(115), N(117), N(118) \le \mathbf{242}$, and $N(122), N(123) \le \mathbf{250}$).
- **Proposition 3 (Antiperiodicity Obstruction for $\operatorname{rank}_2(A) \ge 2$) & Non-Cyclic Witness:** No d1u map on an abelian group $A$ with $\operatorname{rank}_2(A) \ge 2$ can satisfy $f(x + a_0) = -f(x)$; we give an explicit non-cyclic witness $C_2 \times C_{10} \to C_{37}$.
- **Theorem 4 (Exact Lower-Bound Breakthroughs at $d = 20$ and $d = 21$):**
  - **$28 \le N(20) \le 31$** (up from $23 \le N(20) \le 31$), covering **both** $C_{20}$ and $C_2 \times C_{10}$ and all $10$ abelian target groups of orders $23$–$27$.
  - **$27 \le N(21) \le 31$** (up from $25 \le N(21) \le 31$), covering $C_5^2, C_{25}, C_{26}$ (plus $C_3^3$ at order $27$, and reproducing baseline $C_{23}$).

## File Inventory

| File | Description |
|:---|:---|
| [`proof.md`](proof.md) | Self-contained mathematical proofs of Theorems 1–2, Proposition 3, and Theorem 4, including complete symmetry-breaking soundness proofs and tables |
| [`verify_all.py`](verify_all.py) | Standalone Python 3.10+ stdlib verification suite (negative controls, 19 explicit witnesses, exact Fourier moments, Theorem 1 & 2 checks, pure-Python $d = 20 \to 24$ replay, $\operatorname{Aut}(B)$ & stabilizer audits, and C++ cross-check) |
| [`verification_output.txt`](verification_output.txt) | Verbatim output of the deterministic verification run (`14.94s`, `ALL CHECKS PASSED`) |
| [`log.md`](log.md) | Chronological research, audit, and computation log (including catches and unsuccessful searches) |
| [`cpp/excl_20_24_quot.cpp`](cpp/excl_20_24_quot.cpp) | Exact $2$-adic quotient-lifting solver for $d = 20 \to |B| = 24$ (both $C_{20}$ and $C_2 \times C_{10}$) |
| [`cpp/excl_20_blocks.cpp`](cpp/excl_20_blocks.cpp) | Exact $5$-block OpenMP C++ exhaustive solver for $d = 20 \to |B| \in \{23, 25, 26, 27\}$ with `--pos-ctrl` |
| [`cpp/excl_21_blocks.cpp`](cpp/excl_21_blocks.cpp) | Exact $7$-block OpenMP C++ exhaustive solver for $d = 21 \to |B| \in \{25, 26\}, C_3^3$ with `--pos-ctrl` |

## Reproduce Verification

Default single-thread verification (pure-Python checks + C++ compilation, bit-for-bit `20 -> 24` cross-check, and live `--pos-ctrl` runs; ~15 seconds):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
```

Pure-Python verification only (no C++ compiler required; ~10 seconds):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B -IS -W error verify_all.py --python-only
```

Check any individual map certificate (JSON schema compatible with the proposal's `--check-map`):

```sh
python3 -B -IS -W error verify_all.py --check-map '{"A":[2,10],"B":[37],"f":[0,13,36,15,7,31,20,31,2,9,33,8,17,31,31,34,19,3,4,35]}'
```

Full multi-core replay of all $14$ $d = 20$ block exclusions and $d = 21$ block exclusions (OpenMP recommended):

```sh
python3 -B -IS -W error verify_all.py --full-cpp
```
