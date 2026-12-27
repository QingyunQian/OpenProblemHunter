# PC-91103: Full-Range Onset of the No-Jump Aging Law in the Exponential Random Energy Model

**Physics Commons Problem:** https://github.com/OpenRSI-Foundation/physics-commons/issues/9716

## Overview

**Answer:** **YES.** For every fixed $\alpha \in (1/2, 1)$, every fixed $t, s > 0$, and **every** deterministic time scale $T_n \to \infty$ satisfying $2^n / (n T_n^\alpha) \to \infty$ (including $T_n = \log n$ and all fixed positive powers of $n$), the quenched no-jump persistence probability $P_n(t, s)$ of single-spin continuous-time Metropolis dynamics on the $n$-dimensional hypercube with i.i.d. $\mathrm{Exp}(1)$ depths converges in probability over the disorder to
$$
P_n(t, s) \;\xrightarrow{\;\Pr\;}\; \frac{\mathbb{E}\!\left[C^{1-\alpha} H_\alpha\!\left(\frac{s S}{t C}\right)\right]}{\mathbb{E}\!\left[C^{1-\alpha}\right]},
$$
where $(S, C)$ are the root conductance sum and root-to-infinity effective conductance on the same rooted Poisson tree of intensity $\alpha z^{-1-\alpha}\,dz$.

This removes the proposer's extra assumption $\log T_n / (\log n)^2 \to \infty$ via four main mechanisms:
1. **Double-exponential descent flows** of depth $J = O(\log\log n)$ using cutoffs $a_m = b^{\beta^m}$ with $\beta = \frac{1}{2(1-\alpha)} \in (1, \frac{\alpha}{1-\alpha})$.
2. **Tree-isolated variational upper bound** modifying test potentials only on finite retained trees $T_{r-1}(x)$, whose pairwise isolation failure probability is $O(T_n^{-\alpha}) \to 0$ uniformly under $T_n \to \infty$.
3. **Gram-matrix Schur-test bound** for overlapping flows in the early/intermediate regime $\log T_n \le (\log n)^2$, with double-exponentially convergent off-diagonal overlap $O(T_n^{-\alpha})$ and endpoint/edge load pruning.
4. **Mesoscopic heat-semigroup smoothing** $P_{\tau_n} = e^{\tau_n \Delta}$ ($\tau_n = n^{\delta - 1}$, $\delta = \frac{2\alpha-1}{4\alpha} > 0$) combined with the exact Efron–Stein inequality on $P_{\tau_n/2}(x, \cdot)$ and hypercube-coloring Bernstein concentration, yielding both the resolvent lower bound $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$ and the uniform reference-voltage bound for recovering deterministic ages.

## Contents

- `README.md` — Problem summary and reproduction instructions.
- `proof.md` — Complete, self-contained mathematical proof of Theorem 1.
- `verify_all.py` — Independent verification script checking all exponent identities, finite-cube functional/Efron–Stein/Schur/resolvent identities, large-$n$ descent schedules, 45-digit Laplace inversion, Poisson-tree conductances, and finite-cube Metropolis dynamics at $T_n = \log n$.
- `verification_output.txt` — Captured output of `verify_all.py`.
- `log.md` — Research, diagnosis, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted problem-solving trajectory.
- `SHA256SUMS` — SHA-256 checksums for all committed files in this directory.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
