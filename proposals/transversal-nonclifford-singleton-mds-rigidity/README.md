# MDS and Reed–Solomon Rigidity at Equality in the Degree-3 Transversal Singleton Bound for Non-Clifford CSS Codes

This proposal formalizes the structural fault-tolerant coding-theory open problem posed by Shiroman Prakash (`arXiv:2612.00424v1`, Section 6, Nov 30, 2026) immediately following his proof of the **transversal Singleton bound** $(t - 1) K_\tau + t(d_Z - 1) \le N + t - 2$ for $N$-qudit CSS codes over $\mathbb{F}_q$ supporting a transversal diagonal non-Clifford gate of degree $t$. For the fundamental non-Clifford case $t = 3$ ($2 K_\tau + 3(d_Z - 1) \le N + 1$), equality at $d_Z \ge 3$ forces the minimal Schur-square dimension $\dim(H * H) = 2\dim H - 1 \le N - 2$; if $H$ is MDS, Mirandola and Zémor's Vosper-type theorem (*IEEE TIT* 2015) forces $H$ to be generalized Reed–Solomon and caps $N \le q + 1$. Whether equality at $d_Z \ge 3$ forces $H$ to be MDS (and therefore strengthens the bound to $2 K_\tau + 3(d_Z - 1) \le N$ for all $N > q + 1$) remains open.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission.
- `verify.py` — Exact finite-field coding-theory verifier certifying full and punctured Reed–Solomon families meeting $2 K_\tau + 3(d_Z - 1) = N + 1$ over $\mathbb{F}_7, \mathbb{F}_{11}, \mathbb{F}_{13}$ (and degree $t = 4$ over $\mathbb{F}_{17}$), the binary $[[8, 3, 2]]_2$ negative control showing why $d_Z \ge 3$ is strictly necessary, the Bravyi–Haah $[[15, 1, 3]]_2$ non-MDS deficit control, and Prakash's asymptotic TVZ line $2R + 3\delta_Z = 1 - 4/(\ell - 1)$ (`~ 0.91 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
