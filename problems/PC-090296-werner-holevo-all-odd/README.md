# PC-090296: Minimal Mixed-Unitary Rank of Symmetric Werner–Holevo Channels in All Odd Dimensions

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-090296` (Issue `#2869`)  
**Status:** Complete resolution for **every odd integer $`d \ge 3`$** (and hence every integer $`d \ge 2`$).

---

## Main Result

For every odd integer $d \ge 3$, the symmetric Werner–Holevo channel

$$
\Phi_d(X) = \frac{\operatorname{Tr}(X)\, I_d + X^T}{d + 1}
$$

has minimal mixed-unitary rank equal to its Choi rank $`r_d = \frac{d(d+1)}{2}`$, realized with uniform weights $`p_j = 1/r_d`$ by an orthogonal symmetric unitary basis $`\mathrm{OSUB}(d)`$ of $`\mathcal{S}_d = \{U \in M_d(\mathbb{C}) : U^T = U\}`$.

This completely settles the conjecture of Girard, Leung, Levick, Li, Paulsen, Poon, and Watrous (*Commun. Math. Phys.* 394, 919–951, 2022) and resolves Physics Commons `PC-090296` in full, with zero exceptions, zero non-effective asymptotic thresholds, and zero unproven conjectures.

---

## Proof Overview

1. **Three Universal Operator Lemmas (`proof.md`, Section 2):**
   - **Lemma A:** Explicit $`d`$-element OSUB of $`\mathcal{D}_a \oplus k\,\mathcal{S}(C_4)`$ ($`a + 4k = d`$).
   - **Lemma B:** Explicit paired $`2d`$-element OSUB of $`\mathcal{D}_{a_0} \oplus (\mathcal{D}_6^- \oplus M_1) \oplus k\,\mathcal{S}(C_4)`$ and $`\mathcal{D}_{a_1} \oplus (\mathcal{D}_6^+ \oplus M_2) \oplus k\,\mathcal{S}(C_4)`$ ($`a_t + 6 + 4k = d`$, $`a_1 \ge 1`$).
   - **Lemma C (Universal Degree-4 Bridge):** Explicit $`2d`$-element OSUB of $`\mathcal{S}_3(T) \oplus 2 K_{4,4} \oplus (E_0 \sqcup E_1)`$ for every $d = 19 + 4r$ ($`r = 0`$ or $`r \ge 2`$) over $`\mathbb{Q}(\zeta_d, i, \sqrt{2}, \sqrt{7})`$, established by an exact 19-frequency cancellation table.

2. **Elementary $`C_4`$-Frames, 7 Base Blocks, and Analytic Strong Induction (`proof.md`, Sections 3–4):**
   - Constructive elementary $`C_4`$-frame theorems (**F1** for $`(4a)^u (4b)^1`$, odd $u \ge 3$; **F2** for $`(4a)^4`$ and $`(4a)^4 (4b)^1`$, $a \le b \le 2a$; **F3–F4** for $8^3 4^1, 8^4 4^1$; **F5** for 100% paired-$`K_{4,4}`$ $20^8 24^1$ resolving $`d = 187`$) using only König's theorem, an explicit 4-line 1-factorization of $`C_m[2]`$, Bose–Shrikhande–Parker $`\mathrm{TD}(4, n)`$ ($`n \ge 3, n \ne 6`$), finite-field affine planes $`\mathrm{TD}(5, q)`$ (prime power $`q \ge 4`$), and Wilson's Fundamental Construction.
   - Seven explicitly verified combinatorial base blocks (`K_17`, `K_25`, `K_41`, `K_21`, `HF3(12)`, `HF3(20)`, `HF3(24)`) close analytic strong inductions covering all four odd residue classes mod 8 forever to $\infty$, leaving exactly **61** explicit odd dimensions (all $`\le 391`$).

3. **Exact Algebraic & Certified Resolution of All 61 Remaining Dimensions (`proof.md`, Sections 5–6):**
   - **2 exact algebraic cases:** $d = 3$ (Girard et al., 2022, Theorem 23) and $d = 117 = 9 \cdot 13$ (Di, `#4157`, Lemmas 1–2 over $`\mathbb{F}_{13}`$).
   - **24 exact integer Hadamard pairs ($`d \equiv 7 \pmod 8 \le 391`$):** Zhang & Cui (`#3010`, Theorem A), constructively built from Paley I/II, doubling, Kronecker products, and an explicit Williamson matrix $`W_{92}`$ ($`H_{184} = H_2 \otimes W_{92}`$ for $`d = 367`$).
   - **35 exact integer-interval Banach contraction certificates (24 odd prime powers $\le 211$ and 11 composites $`\le 259`$):** Ma's $`\mathbb{F}_q`$ reduction extended to all odd prime powers $q = p^r$ and a new Burnside square-system identity for odd-order subgroups $`K \le \mathbb{Z}_d^\times`$, certified in pure Python 3 stdlib $`10^{36}`$-scaled exact integer interval arithmetic with global analytic Hessian bound $H = 16$ and safety margins $\ge 4.4 \times 10^{10}\times$.

---

## Repository Contents

- `proof.md` — Complete, self-contained mathematical proof of Theorem 1 for every odd $d \ge 3$.
- `verify_all.py` — Pure Python 3 standard-library verification suite (zero external dependencies) covering all 8 verification sections plus 4 adversarial negative controls.
- `verification_output.txt` — Full recorded output of `verify_all.py` (run without `-O`).
- `data/base_blocks/` — Exact cycle lists for `K_17`, `K_21`, `K_25` ($`\mathbb{Z}_3`$-cyclic), `K_41` ($`\mathbb{Z}_5`$-cyclic), `HF3(20)`, and `HF3(24)` ($`\mathbb{Z}_3`$-cyclic); `HF3(12)` is embedded inline in `proof.md` and `verify_all.py`.
- `data/roots/` — All 35 rational Cayley root certificates (`24` prime powers `fq_*.txt` and `11` composites `comp_*.txt`, `comp1_45.txt`).
- `trace/log.md` — Structured derivation and verification log.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

---

## Reproduction

Requires only Python 3 (standard library; no third-party packages). Run **without** `-O` so all `assert` statements execute:

```bash
python3 verify_all.py
# Or using multiple worker processes for Section 6 exact integer Banach checks:
python3 verify_all.py --workers 8
```

Verify file integrity:

```bash
sha256sum -c SHA256SUMS
```
