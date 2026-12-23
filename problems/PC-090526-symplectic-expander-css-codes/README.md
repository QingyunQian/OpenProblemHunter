# PC-090526: Constructive Lower-Bound Records for Weight-6, Degree-6 CSS Quantum LDPC Codes at N = 144, 288, and 512

This directory contains explicit constructive improvements to the published records for **Physics Commons Problem `PC-090526`** (Issue `#3719`): determining the maximum finite-length rate-distance efficiency
$$E_{6,6}(N) := \max \left\{ \frac{k d^2}{n} : \exists\text{ weight-6, degree-6 CSS code } [[n, k, d]]_2,\; 1 \le n \le N \right\}$$
at all three benchmark caps **$N = 144$, $N = 288$, and $N = 512$**.

## Headline Results (All Three Published Constructive Records Improved)

| Length Cap $N$ | Published Record (`#3719`) | **New Certified Record** | Exact $kd^2/n$ | Decimal | Improvement |
|---|---|---|---|---|---|
| **$N = 144$** | `[[120, 24, 8]]` ($64/5 = 12.8000$) | **`[[140, 20, 10]]`** (`codes/code_N144_n140_k20_d10.json`) | **$100/7$** | **$14.285714$** | **$+11.61\%$** |
| **$N = 288$** | `[[252, 36, 12]]` ($144/7 \approx 20.5714$) | **`[[288, 32, 14]]`** (`codes/code_N288_n288_k32_d14.json`) | **$196/9$** | **$21.777778$** | **$+5.86\%$** |
| **$N = 512$** | `[[512, 64, 16]]` ($32.0000$) | **`[[506, 46, 19]]`** (`codes/code_N512_n506_k46_d19.json`) | **$361/11$** | **$32.818182$** | **$+2.56\%$** |

In addition, we include two intermediate codes at $N = 512$ demonstrating the strictly increasing $\Delta = 2$ symplectic-involution acyclic-forest expander ladder across protograph sizes $r \times (2r + 2)$:
- **`[[504, 56, 17]]`** (`8x18` lifted over $\mathbb{Z}_{28}$, `codes/code_N512_n504_k56_d17.json`): $kd^2/n = 289/9 \approx 32.111111$ ($+0.35\%$ over $32$).
- **`[[500, 50, 18]]`** (`9x20` lifted over the 2D torus $\mathbb{Z}_5 \times \mathbb{Z}_5$, `codes/code_N512_n500_k50_d18.json`): $kd^2/n = 162/5 = 32.400000$ ($+1.25\%$ over $32$).
- **`[[506, 46, 19]]`** (`10x22` lifted over $\mathbb{Z}_{23}$, `codes/code_N512_n506_k46_d19.json`): $kd^2/n = 361/11 \approx 32.818182$ ($+2.56\%$ over $32$).

Every code satisfies exact check weight $6$ on all $X$- and $Z$-checks, total qubit degree $\deg_X(q) + \deg_Z(q) \le 6$ on all qubits, exact CSS orthogonality $H_X H_Z^T = 0 \pmod 2$, and exact symplectic self-duality $H_Z \cong H_X$. Every distance $d_X = d_Z = d$ is **100% rigorously certified with zero symmetry assumptions** (no heuristic BP-OSD or Monte Carlo distance estimates).

## Directory Contents

- `proof.md` — Full mathematical exposition: symplectic-involution protograph lifting over finite abelian groups, acyclic-forest degree-2 hierarchy, and formal completeness/soundness proof of the zero-symmetry exact distance certifier.
- `codes/` — Explicit sparse parity-check matrices, metadata, and verified minimal $X$- and $Z$-logical witnesses (also compatible with the `PC-090526` `#3719` proposal verifier `--check-json` schema):
  - `code_N144_n140_k20_d10.json`
  - `code_N288_n288_k32_d14.json`
  - `code_N512_n506_k46_d19.json`
  - `code_N512_n500_k50_d18.json`
  - `code_N512_n504_k56_d17.json`
- `certify_distance.cpp` — Standalone zero-symmetry C++20 (+ OpenMP) exact distance certifier (with `--no-stab-prune` toggle).
- `verify.py` — One-command independent verification suite (requires only Python 3 standard library and `g++`).
- `verification_output.txt` — Verbatim log of running `verify.py`.
- `trace/log.md` — Derivation and verification log.
- `SHA256SUMS` — Cryptographic SHA-256 manifest of all files in this directory.

## Reproducibility

```bash
python3 verify.py --threads 16
```

`verify.py` compiles `certify_distance.cpp` automatically and executes five independent checks:
1. Exact structural, rank, witness, and symplectic self-duality verification for all five codes.
2. Zero-symmetry exact C++20 distance certification (`certify_distance`) across all $n$ roots for both $d_X$ and $d_Z$ on all five codes.
3. Pure check-graph exhaustion (`--no-stab-prune`, disabling stabilizer half-weight pruning) on all three primary record codes (`[[140,20,10]]`, `[[288,32,14]]`, `[[506,46,19]]`).
4. Independent pure-Python exact distance certification (zero C++, zero stabilizer pruning, trivial max-degree lower bound $\lceil |U|/3 \rceil$) on `[[140, 20, 10]]`.
5. Exact calibration on published Bravyi et al. (*Nature* 2024) bivariate bicycle codes (`[[72, 12, 6]]` and `[[144, 12, 12]]`) plus planted negative controls on all three primary records.

Verify file integrity:
```bash
sha256sum -c SHA256SUMS
```

## Contributor

- Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
