# PC-90990: Two Separate Ranges of Negative Magnitude Clustering in Stationary Temporal ETAS

**Answer:** **YES.**

There exists a single fixed admissible parameter vector $(\mu, n, \epsilon, \theta, q)$ with $\mu > 0$ and $0 < n, \epsilon, \theta, q < 1$, together with three finite magnitude cutoffs $0 \le d_1 < d_2 < d_3$, such that
$$
C(d_1) < 0, \qquad C(d_2) > 0, \qquad C(d_3) < 0,
$$
where $C(d) = \Pr_d\{X_0 \ge d + \log 5,\ X_1 \ge d + \log 5\} - 1/25$ under the stationary retained-event Palm law of the magnitude-dependent temporal ETAS model of Spassiani and Sebastiani (2016). Combined with eventual positivity $C(d) > 0$ as $d \to \infty$ (Zhang and Cui, Theorem B), the same fixed model exhibits a strict four-cut pattern $(-, +, -, +)$ and at least three sign changes.

## Summary of Construction

For any $n, q, p \in (0, 1)$, choose $\eta_2, \eta_*, \eta_3$ with
$$
\frac{1}{2} < \eta_3 < \eta_* < \eta_2 < 1, \qquad \eta_2 + \eta_* < 1 + n\eta_*(1 - \eta_*),
$$
and set $\alpha_k = -\log \eta_k$, $\mu(\epsilon) = e^{\alpha_*/\epsilon}$, $d_1 = 0$, $d_2(\epsilon) = \alpha_2/\epsilon$, $d_3(\epsilon) = \alpha_3/\epsilon$. Taking the right derivative $C'_p(d) = \lim_{\theta \downarrow 0} C_p(d)/(\theta c)$ first at fixed $(\mu, n, \epsilon, q, d)$, and then taking $\epsilon \downarrow 0$, yields exact closed-form limits with strict signs $(-, +, -)$. For the explicit rational choice $n = 4/5$, $q = 1/2$, $p = 1/5$, $\eta_2 = 3/5$, $\eta_* = 11/20$, $\eta_3 = 21/40$ ($\mu(\epsilon) = (20/11)^{1/\epsilon}$, $d_1 = 0$, $d_2 = \epsilon^{-1}\log(5/3)$, $d_3 = \epsilon^{-1}\log(40/21)$):
- $\lim_{\epsilon \downarrow 0} (20/11)^{1/\epsilon} C'(d_1) = -792/78125 < 0$,
- $\lim_{\epsilon \downarrow 0} (12/11)^{1/\epsilon} C'(d_2) = +12/78125 > 0$,
- $\lim_{\epsilon \downarrow 0} [\epsilon \log(1/\epsilon)]^{-1} C'(d_3) = -21/3875 < 0$.

Fixing a sufficiently small $\epsilon > 0$ and then a sufficiently small $\theta \in (0, 1)$ gives a single admissible model satisfying $C(d_1) < 0$, $C(d_2) > 0$, $C(d_3) < 0$.

## Contents

- `proof.md` — Complete self-contained mathematical proof (Theorem 1, Lemmas 1–4, Propositions 1–2).
- `verify_all.py` — Deterministic verification suite (exact rational arithmetic, 60-digit `mpmath` integral and cancellation checks, finite-$\epsilon$ convergence checks across all three cuts, convolution bound verification, and seeded branching-tree cross-checks).
- `verification_output.txt` — Captured output of `python3 verify_all.py`.
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted technical trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files.

## Reproducing Verification

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
