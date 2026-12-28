# PC-90967 · Strict positivity of the complementary block and all-N Dicke witness equivalence for coherent input

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Applying Bostan’s diffusion identity to coherent initial states with 0 < p < 1 gives B(τ,p) positive definite for every N ≥ 2 and τ > 0. Thus the reduced pair is entangled exactly when μ_N < 0, proving Equality (I) for all N.

The additional single-observable identities constrain Equality (II). The general no-return assertion beyond the finite certificates remains open.

[D. Bostan, arXiv:2611.41890](https://arxiv.org/pdf/2611.41890), Eqs. (11)–(12) and (16), gives the diffusion and generator used in (5) and the identity underlying Lemma 2.1. Bostan applies phase averaging for fully excited input. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9255#issuecomment-8118421357).

[Proof](proof.md) · [Research log](log.md) · [Evidence](trace/)

**Problem:** [PC-90967 / Issue #8651](https://github.com/OpenRSI-Foundation/physics-commons/issues/8651) — *Does one witness detect the exact onset of pair entanglement without return in ideal Dicke superradiance?*
**Original question:** Stephan Hartmann, [arXiv:2612.40739v1](https://arxiv.org/abs/2612.40739v1) (24 December 2026).
**Proposers' prior partial result:** Xinglang Zhang and Zhiqing Cui ([`DelicateNorman/dicke-pair-onset@f1d5352`](https://github.com/DelicateNorman/dicke-pair-onset/tree/f1d53528e6ae74069430aa1a82288b7762e493ba)), establishing fixed-time uniqueness of $p_*(N, \tau)$ for all $N \ge 2$ and finite-certificate proofs of both equalities for $2 \le N \le 32$.
**Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([`QingyunQian`](https://github.com/QingyunQian)).

---

## Summary of Results (Partial Result — Full All-$N$ Resolution of Equality (I))

For ideal collective decay $\dot\rho = J_-\rho J_+ - \frac{1}{2}\{J_+J_-, \rho\}$ from $(\sqrt{1-p}|g\rangle + \sqrt{p}|e\rangle)^{\otimes N}$ ($0 < p < 1$), the partial transpose of any two-emitter reduced state $R(\tau)$ decomposes orthogonally as $R(\tau)^\Gamma = B(\tau, p) \oplus \mu_N(\tau, p)$, where $\mu_N(\tau, p) = \langle eg|R|eg\rangle - \langle ee|R|gg\rangle$. The problem asks for two equalities for all $N \ge 3$ and $0 < p < 1$:
- **Equality (I) (Exact witness characterization):** $\{\tau > 0 : R(\tau)\text{ is entangled}\} = \{\tau > 0 : \mu_N(\tau, p) < 0\}$.
- **Equality (II) (Single final interval / no return):** $\{\tau > 0 : \mu_N(\tau, p) < 0\} = (\tau_*, \infty)$, with $\tau_* = 0$ for $p \le 1/2$ and $0 < \tau_* < \infty$ for $p > 1/2$.

### Representation and its consequences (All $N \ge 2$, Continuous $0 < p < 1$, $\tau > 0$)
1. **Theorem 1 (Fourier application of Bostan’s diffusion).** Every coherence-order-$l$ Dicke matrix element obeys an exact intertwining identity $\mathcal{L}^{(l)}\phi^{(l)}_k(q) = (\mathcal{G} + l^2 V(q))\phi^{(l)}_k(q)$, yielding for all $N \ge 2$, $0 \le l \le N$, $p \in (0, 1)$, and $\tau \ge 0$:
   $$\rho_{k+l, k}(\tau) = \mathbb{E}_p\!\left[\exp\!\left(l^2 \int_0^\tau V(Q_s)\,ds\right)\sqrt{\binom{N}{k}\binom{N}{k+l}}\,Q_\tau^{k+l/2}(1-Q_\tau)^{N-k-l/2}\right],$$
   where $dQ_t = -Q_t(N(1-Q_t)+Q_t)\,dt + \sqrt{2 Q_t^2(1-Q_t)}\,dW_t$ ($Q_0 = p$, non-explosive on $(0,1)$ via the Lyapunov function $-\ln(q(1-q))$) and $V(q) = \frac{1-2q}{4(1-q)} \le \frac{1}{4}$.
2. **Theorem 2 & Corollary 1 (Strict Positivity of $B(\tau, p)$ & Complete Proof of Equality (I)):** Every entry of $R(\tau)$ is an expectation over $(Q_\tau, E_\tau)$ with $E_\tau = \exp(\int_0^\tau V(Q_s)\,ds)$, giving the pathwise PSD decomposition
   $$B(\tau, p) = \mathbb{E}_p\!\left[v(Q_\tau, E_\tau)v(Q_\tau, E_\tau)^T + (E_\tau^2 - 1)^2 Q_\tau(1-Q_\tau)\,e_2 e_2^T\right] \succ 0, \qquad v(q, E) = \begin{pmatrix} 1-q \\ \sqrt{2}E\sqrt{q(1-q)} \\ q \end{pmatrix}.$$
   By the Peres–Horodecki criterion, this **completely proves Equality (I) for all $N \ge 2$, $p \in (0, 1)$, and $\tau > 0$**, replacing the proposers' $2 \le N \le 32$ finite certificates for $D > 0$ and $\det B > 0$ with a uniform analytic proof.
3. **Theorem 3 (Exact Single-Observable Reductions for Equality (II)):** Telescoping the pure-death jump multipliers reduces both $b = \langle eg|R|eg\rangle$ and $g = \langle ee|R|gg\rangle$ to the single mean excitation $M(\tau, p) = N\mathbb{E}_p[Q_\tau]$:
   $$N(N-1)\,b = -M_\tau - M, \qquad N(N-1)\,g = e^\tau(-M_\tau - p M_p), \qquad e^{-\tau}g_\tau = b_\tau + p b_p, \qquad \dot g_k = e^\tau\frac{N-k}{N-k+1}\dot f_k,$$
   and $\frac{d}{d\tau}(e^{(N-1)\tau}g_k) = 2 e^{N\tau}\frac{N-k}{N-k+1}\mathbb{E}_k[(M_\tau - 1)h_{M_\tau}] \ge 0$.

### Scope Boundary (What Remains Open)
- An analytic all-$N$ proof of **Equality (II)** (strict time-monotonicity $p_*'(\tau) > 0$ for $N > 32$) remains open. We provide large-$N$ numerical evidence up to $N = 1000$ showing zero dips in $p_*(N, \tau)$ and a uniform positive crossing margin $\min_{\tau \ge 1/N}\partial_\tau\ln(g/b)\big|_{p=p_*(\tau)} \ge 0.3776$, together with explicit large-$N$ counterexamples to several natural stronger intermediate monotonicity conjectures (e.g. $p_{\text{crit}}$ non-monotonicity at $N = 20$ and star-shapedness failure of $\tau\Phi_\tau - \Phi$ at $N = 100$).

---

## Files

- [`proof.md`](proof.md) — Complete, self-contained mathematical proof of Theorems 1–3, Lemmas 2.1–3.2, and Corollary 1, plus analysis of the remaining Equality (II) open core.
- [`verify_all.py`](verify_all.py) — Self-contained symbolic (SymPy) and numerical (NumPy/SciPy) verification script illustrating the identities, finite numerical audits and counterexamples (`~40 s` on CPU).
- [`verification_output.txt`](verification_output.txt) — Exact stdout capture from running `python3 verify_all.py`.
- [`log.md`](log.md) — Chronological UTC research log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted timestamped session trajectory.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 checksums for all tracked files.

## Reproduce

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

Requires Python 3 with `numpy`, `scipy`, and `sympy`.
