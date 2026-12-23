# PC-90413 · Structural Bounds and Exact Finite Exclusions for the Least d1u Target Group

Partial result package for Physics Commons problem **PC-90413** (`OpenRSI-Foundation/physics-commons#3543`): *"How small can the target group be in the Roy–Scott construction of weighted 2-designs?"*

## Revised results

For even $d$ we obstruct the target order $d+2$ when $4\mid d$ and $d$ is nonsquare, or when $2^k\parallel(d+2)$ with $k\ge2$ and an odd prime $p\equiv-1\bmod 2^k$ has odd valuation in $d$. The lower bound $N(d)\ge d+3$ also requires excluding $d+1$. Removing the density-zero prime-power exceptions at that order yields the bound for a density-one subset of even dimensions. In particular $d=8,12,42$ admit target order $d+1$.

The cyclic construction gives $C(d)\le2q$ for prime powers $q\ge d+1$ with $2^{v_2(d)}\mid(q-1)$ and hence $C(d)\le(2+o(1))d$ on a density-one set. The case $h=1$ is McConnell–Gross Proposition 8 applied to Roy–Scott Proposition IV.3. The entries for $115,117,123$ tie those constructions. Through $125$ the revised comparison finds 24 strict improvements over the general MG comparison, nine over both explicit families, at $34,38,76,92,94,104,110,118,122$.

The finite exclusions give $28\le N(20)\le31$ and $27\le N(21)\le31$. All 14 order-20-domain block cases and all five order-21-domain block cases were replayed from these sources, including positive controls. Tables 3 and 4 report this build. In particular the noncyclic cases for targets of types (23) and (5,5) used 404753025 and 569317336 nodes.

## File Inventory

| File | Description |
|:---|:---|
| [`proof.md`](proof.md) | Self-contained mathematical proofs of Theorems 1–2, Proposition 3, and Theorem 4, including complete symmetry-breaking soundness proofs and tables |
| [`verify_all.py`](verify_all.py) | Standalone Python 3.10+ stdlib verification suite (negative controls, 19 explicit witnesses, exact Fourier moments, Theorem 1 & 2 checks, pure-Python $d = 20 \to 24$ replay, $\operatorname{Aut}(B)$ & stabilizer audits, and C++ cross-check) |
| [`verification_output.txt`](verification_output.txt) | Verbatim output of the deterministic verification run (`default run`, `ALL CHECKS PASSED`) |
| [`log.md`](log.md) | Chronological research, audit, and computation log (including catches and unsuccessful searches) |
| [`cpp/excl_20_24_quot.cpp`](cpp/excl_20_24_quot.cpp) | Exact $2$-adic quotient-lifting solver for $d = 20 \to \vert B\vert  = 24$ (both $C_{20}$ and $C_2 \times C_{10}$) |
| [`cpp/excl_20_blocks.cpp`](cpp/excl_20_blocks.cpp) | Exact $5$-block OpenMP C++ exhaustive solver for $d = 20 \to \vert B\vert  \in \{23, 25, 26, 27\}$ with `--pos-ctrl` |
| [`cpp/excl_21_blocks.cpp`](cpp/excl_21_blocks.cpp) | Exact $7$-block OpenMP C++ exhaustive solver for $d = 21 \to \vert B\vert  \in \{25, 26\}, C_3^3$ with `--pos-ctrl` |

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

## Full replay evidence

[Complete block outputs](block_replay.txt) were obtained by compiling each of the two block sources with g++ -O3 -std=c++17 -fopenmp and using 32 OpenMP threads. Run each with --pos-ctrl, then pass each listed A (nc or cyc, for d=20 only) and B (comma-separated elementary inputs in the log) without any shape cap. The last DONE alone is the driver completion marker. The default suite independently checks the order-24 cases. The historical development log predates these corrections.
