# PC-90950: Cross-Factor Weyl-Contracted Norm Obstructions, Unconditional Two-Prime-Power Odd-Order Cyclicity, and the Second-Moment Barrier

## Summary of Partial Result

This submission addresses Physics Commons problem **PC-90950** (*Are all odd-order projective Clifford stabilizers of Weyl–Heisenberg SIC fiducials cyclic?*). It establishes a **complete, unconditional proof** of odd-order cyclicity for **every two-prime-power dimension** $d = p_1^{e_1} p_2^{e_2} \ge 4$ — completely eliminating the entire dominant $3$-primary exception ($d = 3^e b$, $e \ge 2$, $3 \nmid b$, $b < 3^e$, including $d = 18$ and $d = 54$) left open in Wang (2026) — via a new **Cross-Factor Weyl-Contracted Norm Identity** (Theorem A), together with arbitrary-factor $3$-primary and general odd-prime-$p$ principal fiber-collision obstructions (Theorems B and D) and an exact structural characterization of the remaining $\ge 3$-factor prime-to-$q$ core including a closed-form Hoggar-SIC $C_3 \times C_3$ barrier witness on $\mathbb{C}^2 \otimes \mathbb{C}^2 \otimes \mathbb{C}^2$ (Theorem E).

**Explicit Scope Boundary:** Unrestricted odd-order cyclicity for arbitrary dimensions with $\omega(d) \ge 3$ prime-power factors (specifically balanced prime-to-$q$ dimensions such as $d = 140 = 4 \cdot 5 \cdot 7$ and $d = 385 = 5 \cdot 7 \cdot 11$, and intermediate $9 \mid d$ three-factor dimensions with $3^e < 3M$) remains open. Neither SIC existence (PC-90002) nor even-order/antiunitary stabilizer structure is claimed.

---

## Main Theorems

1. **Theorem A (Cross-Factor Weyl-Contracted Norm Identity):** For any coprime factorization $d = AM$ and any rank-one cyclic WH-SIC fiducial $\psi \in \mathbb{C}^A \otimes \mathbb{C}^M$, the contracted operators $\sigma_M(u) := \operatorname{Tr}_A\bigl((D_u \otimes I_M)|\psi\rangle\langle\psi|\bigr) \in \operatorname{End}(\mathbb{C}^M)$ satisfy
   $$\operatorname{Tr}(\rho_M^2) = \frac{A+M}{AM+1} \quad (u = 0), \qquad \operatorname{Tr}\bigl(\sigma_M(u)^\dagger \sigma_M(u)\bigr) = \frac{M}{AM+1} \quad \bigl(\forall\, u \in (\mathbb{Z}/A\mathbb{Z})^2 \setminus \{0\}\bigr).$$
2. **Theorem B (Arbitrary-Factor Mixed $3$-Primary Exclusion):** Let $d = AM$ with $A = 3^e$ ($e \ge 2$), $t = 3^{e-1}$, $3 \nmid M$, and arbitrary $M \ge 2$ ($\omega(M) \ge 1$). If a rank-one principal order-$3$ element $g = (P_A, U_M)$ with $P_A = I + t M_0$ ($\operatorname{rank}_{\mathbb{F}_3}(M_0) = 1$) and $U_M \neq I_M$ lies in $S_\psi$, then the $Z_A^t$-decomposed positive blocks $\rho_{M,0}, \rho_{M,1}, \rho_{M,2} \succeq 0$ satisfy the exact operator-norm identities
   $$\operatorname{Tr}(\rho_{M,1}\rho_{M,2}) = \frac{A}{3(AM+1)}, \qquad \operatorname{Tr}(\rho_{M,0}^2) + \operatorname{Tr}\bigl((\rho_{M,1} - \rho_{M,2})^2\bigr) = \frac{3M - A}{3(AM+1)},$$
   forcing **$3^e < 3M$ (equivalently $3^{e-1} < M$)** unconditionally with zero assumptions on $\omega(M)$ or the spectrum of $U_M$. Sharpening with eigenspace dimensions yields $3^e \le \frac{3}{2}(M+3)$ whenever $U_M$ has full active support $M_{\mathrm{act}} = M \ge 4$; for $M = 2$ ($d = 2\cdot 3^e$), direct signed-overlap subtraction yields the exact equation $\frac{2}{2A+1} = 2p_0(1-p_0) = \frac{A-1}{2A+1} \implies A = 3$.
3. **Theorem C (Complete Unconditional Two-Prime-Power Odd-Order Cyclicity):** For every integer $d = p_1^{e_1} p_2^{e_2} \ge 4$ with distinct primes $p_1, p_2$ and $e_1, e_2 \ge 1$, every odd-order subgroup $H \le S_\psi$ of any cyclic WH-SIC fiducial $\psi \in \mathbb{C}^d$ is cyclic — with zero exceptions.
4. **Theorem D (General Odd-Prime Principal Fiber-Collision Bound):** For any odd prime $p$, $L = p^e$ ($e \ge 2$), $p \nmid D$, and any purely principal subgroup $C_p^r \le \Gamma(p^{e-1})$ acting on $d = LD$ with quadratic phase map $\Psi : \widehat{T} \to \mathbb{F}_p^r$ ($T = p^{e-1}(\mathbb{Z}/L\mathbb{Z})^2$) of maximum fiber size $k_{\max}$,
   $$\sum_{\chi \in \widehat{T}} \operatorname{Tr}(\rho_{D,\chi}^2) = \frac{L + p^2 D}{p^2(LD+1)}, \qquad (p^2 - k_{\max}) L \le (k_{\max} - 1) p^2 D.$$
   In particular, injective $\Psi$ ($k_{\max}=1$) is unconditionally impossible, $k_{\max}=2$ forces $L \le \frac{p^2}{p^2-2} D$, and split/external rank-2 pencils ($k_{\max}=4$) force $L \le \frac{3p^2}{p^2-4} D$.
5. **Theorem E (Canonical $r$-Factor Reduction & Second-Moment Barrier Witness):** Any $E \cong C_q \times C_q \le S_\psi$ with cyclic prime-power projections collapses to $\mathbb{C}^{M_0} \otimes \mathbb{C}^{M_1} \otimes \cdots \otimes \mathbb{C}^{M_r}$ with $3 \le r \le q+1$ ($r = 2$ is unconditionally impossible). Furthermore, the exact $2$-design identity holds automatically for every Hermitian Weyl sum $\Pi = \frac{1}{d}\sum_v c_v D_v$ with $c_0 = 1$ and $|c_v|^2 = \frac{1}{d+1}$ ($v \neq 0$) without positivity or idempotency, and the exact closed-form Hoggar-SIC fiducial
   $$\psi_{\mathrm{Hoggar}} = \frac{1}{\sqrt{12}}\bigl(2,\, 1+i,\, 1+i,\, 0,\, 1+i,\, 0,\, 0,\, -1+i\bigr)^\top \in \mathbb{C}^2 \otimes \mathbb{C}^2 \otimes \mathbb{C}^2$$
   is stabilized by the exact local diagonal group $E = \langle U_2 \otimes U_2^\dagger \otimes I_2,\, I_2 \otimes U_2 \otimes U_2^\dagger \rangle \cong C_3 \times C_3 \le \mathrm{SL}(2, \mathbb{F}_2)^3$, demonstrating rigorously that no tensor-product argument ignoring $\gcd(a_i, a_j) = 1$ or rank-1 idempotency beyond second moments can exclude the balanced $r \ge 3$ prime-to-$q$ core.

---

## Contents

- [proof.md](proof.md): Complete, self-contained mathematical proof of Theorems A–E (including self-contained derivations of faithful symplectic embedding, CRT factorization, odd-order abelianity, prime-power cyclicity, fixed-Weyl twirling, and the centralizer rank-one dichotomy).
- [verify_all.py](verify_all.py): Self-contained CPU verification script (`< 10s`) covering every theorem, lemma, exact integer/modular classification, explicit WH-SIC verification of Theorem A ($d = 6, 12, 15, 18$), complete census of all 4,097 two-prime-power dimensions $4 \le d \le 10{,}000$, and exact $\mathbb{Q}(i)$ arithmetic verification of the Hoggar-SIC $C_3 \times C_3$ witness.
- [verification_output.txt](verification_output.txt): Full stdout of `verify_all.py`.
- [log.md](log.md): Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted session trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all files in this directory.

## How to Run Verification

```bash
python3 verify_all.py
```

Requires Python 3.10+ with `numpy` and `scipy`. Runs in under 10 seconds on a single CPU core.
