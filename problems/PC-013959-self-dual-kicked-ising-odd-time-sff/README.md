# PC-013959 — Complete Proof of Odd-Time Higher Spectral-Form-Factor Saturation in the Self-Dual Kicked Ising Chain

Complete, self-contained affirmative resolution (**Answer: YES**) of Physics Commons problem **PC-013959** (*Saturation of odd-time higher spectral-form-factor moments in the self-dual kicked Ising chain*), together with the exact dynamical symmetry group classification $`G_t = \prod_{\alpha \in \mathcal{I}_t} \mathrm{USp}(W_\alpha, J_\alpha)`$ for all odd $t \ge 1$ and the exact sharp necessary-and-sufficient threshold $`t_0(n)`$.

## Main Results
- **Exact Dynamical Symmetry Group (Theorem 6.2):** For every odd $t \ge 1$, the closed subgroup $`G_t = \overline{\langle \{u^{\otimes t} : u \in \mathrm{SU}(2)\}, U \rangle} \subset \mathrm{U}(\mathcal{H}_t)`$ equals the full connected direct product of compact symplectic groups $`\prod_{\alpha \in \mathcal{I}_t} \mathrm{USp}(W_\alpha, J_\alpha)`$. Connectedness rules out all $-1$ and non-real unimodular eigenvalues of $`\mathbb{T}_{2n}`$ unconditionally, so $`\lim_{L\to\infty} K_{n,L}(t)`$ exists even without parity averaging and equals $`\dim(\mathcal{H}_t^{\otimes 2n})^{G_t}`$.
- **Sharp Necessary-and-Sufficient Threshold (Theorem 1):** For every $n \ge 1$ and every odd $t \ge 1$,

  ```math
  \lim_{L\to\infty} K_{n,L}(t) = \lim_{L\to\infty} \frac{K_{n,2L}(t) + K_{n,2L+1}(t)}{2} = (2t)^n (2n - 1)!! \iff t \ge 7 \text{ and } d_{0,-}(t) \ge n,
  ```

  where $`d_{0,-}(t) = \frac{1}{4}\bigl(\frac{1}{t}\sum_{d \mid t} \varphi(d)\, 2^{t/d} - 2^{(t+1)/2}\bigr)`$. In particular, $`t_0(1) = 7`$, $`t_0(n) = 9`$ for $2 \le n \le 7$, $`t_0(n) = 11`$ for $8 \le n \le 31$, $`t_0(n) = 13`$ for $32 \le n \le 126$, and $`t_0(n) = \log_2(4n \log_2 n) + O(1)`$.
- **Exact Short-Time Deficits Explained:** Explains the exact Flack–Bertini–Prosen (2020) deficits at $n = 2$ ($`59`$ at $t=3$, $243$ at $t=5$, $587 = 588 - 1$ at $`t=7`$) via Pfaffian relations $\bigwedge^{2d+2} W = 0$, and predicts $`K_{2,\infty}(9) = 972`$ and $`K_{3,\infty}(3) = 994`$ (confirmed exactly by direct transfer-matrix diagonalization).

## Contents
- `proof.md` — Complete self-contained proof (Sections 1–8).
- `verify_all.py` — Standalone verification script (Python 3 + NumPy; run with `python3 -I verify_all.py`).
- `verification_output.txt` — Exact captured stdout of `python3 -I verify_all.py` (exit code 0).
- `log.md` — Research and verification log.
- `sources.md` — List of directly opened and verified sources.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory (timestamps preserved).
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproducing Verification
```bash
python3 -I verify_all.py
```
