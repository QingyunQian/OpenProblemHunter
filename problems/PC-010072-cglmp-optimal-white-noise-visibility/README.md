# PC-010072: Optimal White-Noise Visibility of Projective CGLMP Measurements Against All Local Models

**Status:** Full solution (negative answer: **No**, with explicit counterexamples, universal disproof for all $d \ge 5760$, and exact asymptotic limit $\lim_{d\to\infty} v_c^*(d) = 1/2$).

## Problem Statement

For $d \ge 5$, Alice and Bob share $\rho_v = v|\Phi_d\rangle\langle\Phi_d| + (1-v)I/d^2$ ($v \in [0, 1]$) and each performs one of two projective measurements given by rank-one projectors of orthonormal bases of $\mathbb{C}^d$. Let $v_c$ be the largest $v$ for which the Born-rule outcome table belongs to the local polytope $\mathcal{L}(2, 2, d, d)$ (testing against all Bell inequalities). Do the Durt–Kaszlikowski–Żukowski (DKZ) bases attain the least $v_c$ over all four orthonormal bases for every $d \ge 5$?

## Main Results

1. **Self-contained uniform DKZ lower bound (Theorem 1):** An explicit four-family closed-form local hidden-variable model proves
   $$v_c(\mathrm{DKZ}_d) \ge \frac{1}{2 - 4 S(d)} > \frac{\pi^2}{16 G} = 0.6734426260\ldots \qquad \forall\, d \ge 3,$$
   where $G$ is Catalan's constant (no computer assistance and no external theorem dependencies).
2. **Concrete counterexample at $d = 1408 = 11 \times 2^7$ (Theorem 2a):** The direct sum $P_{7,1408} = \bigoplus_{\ell=1}^{11} \mathrm{CHSH}^{\otimes 7}$ on $\mathbb{C}^{1408}$, witnessed by the explicit integer Bell inequality $B_{7,11} \le 18$ (on-block weights $g = (6, 6, 4, 2, 0, 0, 0, 0)$, off-block weight $3$), satisfies in exact $\mathbb{Q}(\sqrt{2})$ arithmetic:
   $$v_c(P_{7, 1408}) \le \frac{21967344 + 192484952\sqrt{2}}{437168911} = 0.672925650175\ldots < \frac{673}{1000} < \frac{\pi^2}{16 G} < v_c(\mathrm{DKZ}_{1408}).$$
3. **Universal disproof for every integer $d \ge 5760$ (Theorem 2b):** Extending the $k = 7$ block construction via $d = 128 q + r$ ($0 \le r < 128$) with identity remainder basis beats $\pi^2 / (16 G) < v_c(\mathrm{DKZ}_d)$ for **every single integer $d \ge 5760$**.
4. **Pure tensor-product disproof and exact asymptotic limit $1/2$ (Theorem 3):** Pure $\mathrm{CHSH}^{\otimes k}$ on $|\Phi_{2^k}\rangle$ with the two-threshold Bell inequality $B_{k,t,s} \le 6$ ($3t + s < k$) beats $\pi^2 / (16 G)$ at $k = 555$ ($v_c \le 0.67330120\ldots$), reaches $v_c \le 0.50287924\ldots$ at $k = 5000$, and proves along **all** integers $d \to \infty$:
   $$\lim_{d \to \infty} \inf_{\text{4 orthonormal bases on } \mathbb{C}^d} v_c(d) = \frac{1}{2} < \frac{\pi^2}{16 G} = \lim_{d \to \infty} v_c(\mathrm{DKZ}_d),$$
   matching the universal uniform-marginal no-signalling lower bound $v_c \ge 1/2$ (Lemma 1).

## Files

- `proof.md` — Complete self-contained mathematical proof of Lemma 1 and Theorems 1–3.
- `verify_all.py` — Deterministic exact verification suite (7 modules: exact rational enclosures of $\pi$, $G$, $\pi^2/(16G)$; verbatim DKZ bases & full $d^4$ LHV reconstruction; Lemma 1 check; exact $\mathbb{Q}(\sqrt{2})$ & direct $1408 \times 1408$ matrix certification of $d = 1408$; exact certification of all $d \ge 5760$; exact $\mathbb{Z}[\sqrt{2}]$ certification of $\mathrm{CHSH}^{\otimes k}$ up to $k = 5000$; negative controls).
- `verification_output.txt` — Captured deterministic output of `python3 verify_all.py` (all 7 modules pass).
- `log.md` — Development and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted research trajectory showing how the proof was discovered and verified.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3.10+ with `numpy` and `scipy`. All 7 modules complete in ~10 seconds on a single CPU core.
