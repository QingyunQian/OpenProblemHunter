# PC-90420: Regularized Robustness of Magic of the Hadamard Magic State

Solution package for Physics Commons problem **PC-90420** (`OpenRSI-Foundation/physics-commons#3509`):
*"What is the exact regularized robustness of magic of the Hadamard magic state?"*

## Main Results

We tighten the rigorous asymptotic bracket on $\mathcal{R}_{\mathrm{reg}}(H) = \lim_{n\to\infty} \mathcal{R}(H^{\otimes n})^{1/n}$ on **both** ends, closing **$90.51\%$** of the prior 2017–2026 gap ($10.53\times$ reduction):

| Quantity | Prior Best (2017–2026) | This Work (Rigorous) |
|---|---|---|
| Universal lower bound on $\mathcal{R}_{\mathrm{reg}}(H)$ | $\frac{1+\sqrt{2}}{2} \approx 1.20710678$ (HC17) | **$\frac{1+2\sqrt{2}}{3} \approx 1.2761423749$** (Theorem 1) |
| Upper bound on $\mathcal{R}_{\mathrm{reg}}(H)$ | $(r_{24}^H)^{1/24} \approx 1.28608558$ (HG19) | **$\alpha^* \approx 1.2836407269$** (Theorem 2, exact limit of $Q_n^H$) |
| Rigorous bracket width | $0.078979$ | **$0.007498$** ($10.53\times$ narrower) |
| Exact $k$-body subpolytope limits ($k = 2..7$) | Empirical fit $1.2829 \pm 0.0017$ ($k=2$) | **$\lim_{n\to\infty} (r_n^{(k)})^{1/n} = \alpha^*$** (Theorems 2 & 3) |
| Exact $\mathcal{R}(H^{\otimes 5}), \mathcal{R}(H^{\otimes 6})$ | 5-digit floats (`3.68705`, `4.73894`) | **$\frac{1075+1701\sqrt{2}}{944}$**, **$\frac{21804+26107\sqrt{2}}{12392}$** (Theorem 4) |

Here $\alpha^* = \sqrt{\frac{1 + 2a^* + 2(a^*)^2}{1 + \sqrt{2}\,a^* + (a^*)^2}} = 1.283640726946197978102576\dots$, where $a^* \approx 1.90348751082097361057$ is the unique positive root of $9 a^6 - 32 a^4 - 8 = 0$ (Cardano radical $(a^*)^2 = \frac{1}{27}(32 + \sqrt[3]{41516 + 756\sqrt{1137}} + \sqrt[3]{41516 - 756\sqrt{1137}})$), and $u = (\alpha^*)^2$ satisfies $9 u^6 - 30 u^5 + 535 u^4 - 1156 u^3 + 535 u^2 - 30 u + 9 = 0$.

## Package Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proofs of Theorems 1–4.
- [`verify_all.py`](verify_all.py): Deterministic, zero-dependency Python 3 verification suite (exact arithmetic over $\mathbb{Q}$, $\mathbb{Q}(\sqrt{2})$, $\mathbb{Q}(a^*)$, and outward-rounded rational intervals; ~5 s).
- [`cpp/verify_exhaustive_n6_n7.cpp`](cpp/verify_exhaustive_n6_n7.cpp): Standard C++17 + OpenMP exhaustive verifier regenerating all $n=5$ ($441$) and $n=6$ ($2{,}766$) exact integer orbits and certifying all $81{,}284{,}860{,}800$ pure 7-qubit stabilizer states in strict IEEE-754 arithmetic plus exact integer extremizer recovery.
- [`data/certificates_data.json`](data/certificates_data.json): Exact integer orbit tables for $n = 5, 6$, concrete Pauli stabilizer generator sets for $\mathcal{R}(H^{\otimes 5})$ and $\mathcal{R}(H^{\otimes 6})$, and exact $\mathbb{Q}(\sqrt{2})$ optimal bases for $r_{32}^H, r_{40}^H, r_{46}^H$.
- [`verification_output.txt`](verification_output.txt): Captured verification logs from `verify_all.py`, the proposer's standalone `--check-json` checker, and `cpp/verify_exhaustive_n6_n7.cpp`.
- [`log.md`](log.md): Chronological research and verification log.

## Quick Reproduction

```bash
# 1. Pure-Python exact verification (~5 s, standard library only)
python3 -B -IS -W error verify_all.py

# 2. Optional: export JSON certificates for the proposer's standalone --check-json checker
python3 -B -IS -W error verify_all.py --export-proposer-json ./exported_json

# 3. Optional: compile and run C++17 exhaustive verifier (strict IEEE-754, NO -ffast-math)
g++ -O3 -std=c++17 -fopenmp cpp/verify_exhaustive_n6_n7.cpp -o verify_exhaustive_n6_n7
./verify_exhaustive_n6_n7 --all --json data/certificates_data.json
```
