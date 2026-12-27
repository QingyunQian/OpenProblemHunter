# PC-91139: Exact Asymptotic Component Count for Spectral Crowding in the Quantum Rabi Model

**Verdict:** **Proved (Affirmative)** — for each parity $s \in \{+1, -1\}$, as $m \to \infty$,
$$
K_{s,m} \sim \frac{4}{\sqrt{\pi}}\, G_{s,m} \log G_{s,m},
$$
where $A_s = \frac{\pi}{2} + \log 2 - 2\Im\log\Gamma(\frac{1}{2} + \frac{s}{4} + \frac{i}{4})$ and $G_{s,m} = \exp(\pi(m-1) - A_s)$.

## Summary of Proof

Combining the proposers' localization, $C^0$ barrier phase estimate, transition endpoints, and lower bound (`liminf >= 4/sqrt(pi)`) with three new analytical results completes the exact asymptotic:

1. **Exact Jacobi-matrix Kato bounds & $C^2$ upgrading (`proof.md`, §§3–4):** The Fock-space identity $H_s(g_0, \Delta_0) + g_0^2 = b_0^\dagger b_0 + \Delta_0 B$ yields explicit resolvent norms $\|A R_0(z)\| \le 51 g_0\log g_0$ and $\|B R_0(z)\| \le 10\log g_0$, extending each barrier eigenvalue $E_j^s(g, \Delta)$ holomorphically to a complex polydisc of radii $(400 g_0\log g_0)^{-1}$ and $(400\log g_0)^{-1}$. An elementary 1D holomorphic-real $C^2$ interpolation lemma (Cauchy's integral formula + 4th-order Taylor) upgrades the real $C^0$ error $|E_j^s - E_j^{\mathrm{asym}}| = O(g_0^{-2})$ to uniform $C^2$ error bounds on all first and second partial derivatives.
2. **Strict Concavity & Single-Interval Theorem (`proof.md`, §5):** On the extended transition interval $I_{\mathrm{ext}} = [G - 1, H_{s,m} + 2]$, every cell-branch set $A_{n, j_0} = S_{s,m}^{(n, j_0)} \cap I_{\mathrm{ext}}$ equals $\{g \in \widetilde{J}_{n, j_0} : H_{n, j_0}(g) > 0\}$ on a single closed interval $\widetilde{J}_{n, j_0}$, where $H_{n, j_0}(g) = \Delta_{j_0}(g, n) - \Delta_{j_0+m-1}(g, n+1)$ satisfies $H''_{n, j_0}(g) \le -4\alpha_s g^2 / (\log g)^3 < 0$ uniformly ($\alpha_s > 0$ from the digamma series DLMF 5.7.6). Thus every $A_{n, j_0}$ is empty or a single interval.
3. **Overlap Chain Lemma & Injective Base Counting (`proof.md`, §§6–7):** Every nonempty $A_{n, j_0}$ with $n \ge 2 k_0$ ($k_0 = \lceil 4 C_* \rceil + 2$) intersects $A_{n - 2k_0, j_0 - k_0}$, with phase centers drifting strictly rightward by at most $O(G^{-1})$ down to a base interval $A_{r, j}$ ($r \in \{0, 1\}$). Distinct components of $S_{s,m}$ intersecting $[g_*, H_{s,m}]$ therefore inject into the $(4/\sqrt{\pi} + o(1)) G \log G$ base pairs $(r, j)$, while $[L_{s,m}, g_*)$ contributes at most $O(\log G)$ components and $(H_{s,m}, \infty)$ contributes at most $1$.

## Files

- `proof.md` — Complete mathematical proof of Theorem 1.
- `verify_all.py` — Independent Python verification script testing all five analytical pillars (special functions, Kato bounds, interpolation constants, exact tridiagonal Jacobi concavity at both parities and at the $g=246, n=119, m=4$ transition witness, and overlap-chain scaling).
- `verification_output.txt` — Recorded output of `verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted timestamped development trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
