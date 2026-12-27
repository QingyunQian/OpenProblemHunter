# PC-91141: Disproof of the $d^{2n} \le C_n E$ Three-Photon Resolution Bound

This directory contains a complete, self-contained **disproof** of Physics Commons problem **PC-91141** (*How well can three-photon correlations resolve stellar images with identical two-photon signals?*, GitHub issue `#10113`).

## Result Summary

The answer to PC-91141 is **No**: for $n = 5$ (and also for $n = 6$), there exists **no** finite constant $C_n$ such that
$$
P_\mu = P_\nu \quad \Longrightarrow \quad d(\mu, \nu)^{2n} \le C_n \|T_\mu - T_\nu\|_\infty
$$
for all centered probability measures $\mu, \nu$ on the closed unit disk $\overline{D_1(0)} \subset \mathbb{R}^2$ supported on at most $n$ points.

- **Theorem 1 ($n = 5$):** Using a signed $3$-point factor $A(s)$ ($q = 5$) convolved with a positive $4$-point factor $B(\tau)$ ($p = 7$) over the irreducible cubic field $P_5(\tau) = 40\tau^3 - 92\tau^2 - 290\tau + 27 = 0$ ($\tau \in (9/100, 91/1000)$, $s = (13+2\tau)/(14-20\tau) > 1$), simultaneous dual cancellation $(A * B)_2 = 0$ and $(A * B^-)_1 = 0$ produces two centered $5$-point probability measures $\mu_1, \nu_1$ on $(-1, 1) \times \{0\} \subset \overline{D_1(0)}$ with $P_{\mu_h} \equiv P_{\nu_h}$, $d(\mu_h, \nu_h) = h\,d(\mu_1, \nu_1)$ ($d(\mu_1, \nu_1) = 0.07061663\ldots > 0.014548$), and $E_h \le K_5 h^{12}$ ($K_5 \approx 4.076 \times 10^{-11}$, $E_h \asymp h^{12}$, $p + q = 12 > 10 = 2n$). Thus $d(\mu_h, \nu_h)^{10} / E_h \gtrsim h^{-2} \to +\infty$ as $h \downarrow 0$.
- **Theorem 2 ($n = 6$):** The same mechanism over the irreducible cubic $P_6(\tau) = 54\tau^3 - 195\tau^2 - 653\tau + 254 = 0$ ($\tau \in (0.35503, 0.35504)$, $s = 5/(7-6\tau)$) gives centered $6$-point probability measures with $P_{\mu_h} \equiv P_{\nu_h}$, $p = 9$, $q = 5$, $p + q = 14 > 12 = 2n$, and $d(\mu_h, \nu_h)^{12} / E_h \gtrsim h^{-2} \to +\infty$.

## Reproduce Verification

`verify_all.py` uses **Python 3 standard library only** (`fractions`, `decimal`, `math`) and completes in under 1 second:

```sh
python3 -I verify_all.py
```

It independently verifies:
1. Exact root existence/uniqueness of $P_5(\tau)$ and $P_6(\tau)$ via rational endpoint evaluation and derivative bounds.
2. Exact arithmetic in $\mathbb{Q}[\tau]/(P(\tau))$ certifying zero weights $(A * B)_2 = 0$ and $(A * B^-)_1 = 0$, exact homometry $\mu_0 * \mu_0^- = \nu_0 * \nu_0^-$ at all lags, exact vanishing of moments through $p - 1$, $q - 1$, and even degree $p + q - 2$, and exact agreement with the leading triple moment $L_{p+q}(\mu_0) - L_{p+q}(\nu_0)$.
3. Exact rational interval positivity of all $2n$ nonzero weights and single-interval $1$-Lipschitz ramp lower bounds on $d(\mu_1, \nu_1)$.
4. The explicit elementary upper bound $E_h \le K_n h^{p+q}$ and direct $80$-digit `Decimal` evaluations of $|P_{\mu_h} - P_{\nu_h}|$ ($\le 10^{-79}$) and $|T_{\mu_h} - T_{\nu_h}|$ across $61$ admissible baselines for $h \in \{1, 1/2, 1/4, 1/8, 1/16, 1/32\}$.

## Files

- `README.md` — This overview and reproduction guide.
- `proof.md` — Full self-contained mathematical disproof (Theorems 1 and 2).
- `verify_all.py` — Pure standard-library exact algebraic and 80-digit numerical verifier.
- `verification_output.txt` — Captured output of `python3 -I verify_all.py`.
- `log.md` — Research log of exploration, dead ends, discovery, and verification.
- `trace/session_trajectory_redacted.jsonl` — Redacted timestamped research trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files in this directory.
