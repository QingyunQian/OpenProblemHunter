# PC-90989: Where does a long confined elastic wire store a fractional turn?

**Verdict:** **PROVED** — for every fixed phase $d \in [0, 2\pi]$ and every integer $n \ge 1$,
$$
e_n(d) \ge \min\{e_1(d),\, 2(2\pi - d)\}, \qquad \lim_{n \to \infty} e_n(d) = \min\{e_1(d),\, 2(2\pi - d)\}.
$$

## Summary of Proof

Let $\gamma \in W^{2,2}(\mathbb{R}/L\mathbb{Z}; \overline{D})$ minimize $B(L)$ at $L = 2\pi n + d$ ($n \ge 2$, $d \in (0, 2\pi)$) with excess $E(\gamma) < 2(2\pi - d) < 4\pi$.

1. **Reversal exclusion & turning number:** Translating $\gamma$ to touch $\partial D$ with $p = +1$, the reversal bound $2e_A > 15.315 > 4\pi$ forces $p \equiv +1$ on the entire contact set $K = \{|\gamma| = 1\}$; Cauchy–Schwarz forces $|W| \le n$, so $\sum_{i \in I} \alpha(\eta_i) = L - 2\pi W \ge d > 0$.
2. **Wall-Excisability Lemma:** For any measurable contact set $K$ with $p \equiv +1$ and $|K| \ge 2\pi(n-1)$, deleting a subset $K_0 \subset K$ of measure $2\pi(n-1)$ via $\tilde\gamma(g(s)) = e^{-i\psi(s)}\gamma(s)$ produces an admissible closed $W^{2,2}$ curve $\tilde\gamma$ of length $2\pi + d$ with $E(\tilde\gamma) = E(\gamma) \ge e_1(d)$.
3. **Global $BV$ regularity & torque conservation:** A length-compensating interior variation yields a global multiplier $\Lambda \in \mathbb{R}$ and Radon-measure reaction $dG = -\gamma\,d\nu$ ($\nu \ge 0$ on $K$) for $G = (2\kappa N)' + (3\kappa^2 + \Lambda)T \in BV$, giving $\kappa \in W^{1,1} \subset C^0$, global torque conservation $\gamma \times G - 2\kappa \equiv M$, and constant contact curvature $\kappa \equiv \kappa_c \ge 1$ on $K$.
4. **Case I ($\Lambda > 0$):** Elementary 5-interval calculus proves $\kappa_m > 2.92$ and $E(\eta_i)/L(\eta_i) > 2$ on every free excursion $\eta_i$, so $L_{\text{free}} < \frac{1}{2}E(\gamma) < 2\pi$, $|K| > 2\pi(n-1)$, and Wall Excision gives $E(\gamma) \ge e_1(d)$.
5. **Case II ($\Lambda \le 0$):** Every free elastica type (circles, closed figure-8s, separatrix, orbit-like curves, and all four wavelike modes) is excluded from simultaneously satisfying $\alpha(\eta) > 0$ and $E(\eta) < 4\pi$, via closed-form identities, integral pairings, and certified `mpmath.iv` Taylor-jet enclosures.

## Certified Verification Results (`verify_all.py`)

| Check | Target Bound | Certified Value (`mpmath.iv`) | Benchmark |
|---|---|---|---|
| Check 1 | Reversal cost $2 e_A$ | $2 e_A \ge 15.31515365$ ($e_A \in [7.6575768269001, 7.6575768269002]$) | $> 4\pi \approx 12.56637$ |
| Check 2 | Closed figure-8 excess $E_{\text{fig8}}$ | $E_{\text{fig8}} \ge 16.90796358$ ($c_8 \in [0.394757, 0.394758]$) | $> 4\pi$ |
| Check 3 | Case I ($\Lambda > 0$) ratio $E/L$ | $\kappa_m \ge 2.9246957 \implies E/L \ge 2.0242409$ | $> 2$ |
| Check 4 | Case II.5 (`A1p`/`A2p`, $c \ge 0.39475$) | $\min E \ge 12.92155474$ (100 subintervals on $[0, 1]$) | $> 4\pi$ |
| Check 5a | Case II.6a (`A1m`/`A2m`, $c \in [0.35, 1/2)$) | $\min E \ge 13.57674726$ (analytic reduction) | $> 4\pi$ |
| Check 5b | Case II.6b (`A1m`/`A2m`, $u \in [0.998, 1)$) | $\min E \ge 22.13360182$ ($\kappa_m \ge 5.2318448$) | $> 4\pi$ |
| Check 5c | Case II.6c (`A1m`/`A2m`, $[0,0.35]\times[0,0.998]$) | $\min E \ge 14.22771990$ (364 certified rectangles) | $> 4\pi$ |
| Check 6 | Identities, Wall Excision, exact blister $d_*$ | $d_* \approx 0.048028002360$, $\Delta\theta_* \approx 1.2821312 < 2\pi$ | All passed |

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

Requires Python 3.10+ and `mpmath`. Runtime is ~6–7 seconds.

## Files

- `proof.md` — complete self-contained mathematical proof of Theorem 1.
- `verify_all.py` — deterministic certified `mpmath.iv` verification suite.
- `verification_output.txt` — exact stdout from `python3 verify_all.py`.
- `log.md` — concise technical research record.
- `trace/session_trajectory_redacted.jsonl` — redacted step-by-step technical trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
