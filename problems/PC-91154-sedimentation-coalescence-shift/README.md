# PC-91154: Rare-Merger Arrival-Time Shift in Differential-Sedimentation Coalescence at Threshold $b = \lceil \sqrt{N} \rceil$

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** [Physics Commons PC-91154 / GitHub Issue #10088](https://github.com/OpenRSI-Foundation/physics-commons/issues/10088)  
**Result:** **Full solution (Affirmative — Proved).** For every fixed $\lambda > 0$ and $x \in \mathbb{R}$,
$$
\lim_{N \to \infty} \Pr\!\left(\tau_b > t_{N, b}(x)\right) = \exp\!\left\{-D\!\left(\lambda (\sqrt{8}/\pi)^{4/3}\right) e^x\right\},
$$
with $b = \lceil \sqrt{N} \rceil$, $M = \lfloor \lambda N / (\log N)^{4/3} \rfloor$, and $1 < D(\lambda (\sqrt{8}/\pi)^{4/3}) < \infty$.

## Overview

In the differential-sedimentation coagulation chain with kernel $K(i, j) = (i^{1/3} + j^{1/3})^2 |i^{2/3} - j^{2/3}|$, Zhang and Cui proved the survival limit at the logarithmic threshold $b_c = \lceil c \log N \rceil$ ($0 < c \le 1/5$), where free-history weights discarding nonmonomer survival and worst-case monomer depletion bounds remain controlled. At the mesoscopic threshold $b = \lceil \sqrt{N} \rceil$, a growing collector absorbs $\Theta(\sqrt{N}/(\log N)^{4/3}) \gg 1$ nonmonomers along its path, causing naive free-history weights to diverge exponentially and breaking worst-case depletion estimates.

We establish the full theorem at $b = \lceil \sqrt{N} \rceil$ via a four-part architecture over a three-zone mass decomposition $2 \to b_* = \lceil C_* \log N \rceil \to b_1 = \lceil (\log N)^5 \rceil \to b = \lceil \sqrt{N} \rceil$:

1. **Threshold equivalence ($b$ vs $b_1 = \lceil L^5 \rceil$).** Because $\sum_{m=b_1}^\infty k_m^{-1} = O(L^{-5/3}) = o(1/s)$ at the saddle-point tilt $s \sim a_\infty L^{4/3}$, the reference collector satisfies $F_{b_1}(t + h/s) \sim F_b(t + h/s)$, and any drop reaching $b_1$ attains $b$ in additional time $o_{\mathbb{P}}(1/s)$ once monomer depletion is controlled.
2. **Two-stage truncated free-history bounds up to $2 b_*$ (Lemma 3.1).** Working with the truncated-time Chernoff envelope $P_j(\sigma) = \inf_{\gamma \in [\sigma, s]} e^{(\gamma - \sigma) T} p_j(\gamma)$, we close a uniform bound on $M_j = \sup_{\sigma \in [0, s]} \widehat{Q}_j^{[T]}(\sigma)/P_j(\sigma)$ up to $2 C_* L$ for every fixed $C_* \ge 500$, using the gamma-moment estimate for $j \le c_0 L$ and an exact Laplace splitting $(\frac{i}{j}\gamma, \frac{l}{j}\gamma)$ for $c_0 L < j \le 2 C_* L$. Evaluating at $\sigma = 0$ directly yields the large-deviation bulk bounds $Q_j([0, T]) \le C e^{-I_j(T)}$.
3. **Zone-2 backward comparison and Dynkin Master Inequality (Lemmas 4.1–4.4).** Retaining nonmonomer loss terms via Dynkin's formula applied to a monotone static-bath dominating chain $\overline{M}$ on $\{b_*, \dots, b_1\}$, strict concavity of $\beta \mapsto I_\beta(t_0)$ yields $\overline{p}_{j, b_1}(s) / p_{j, b_1}(s) \le \exp(\sum_{m=j}^{b_1-1} \delta_m) \to 1$, cancelling the spurious $\eta$ factor. Combining $\|f_{A+B}\|_\infty \le \|f_A\|_\infty$ with a four-case canonical-spine decomposition gives the sharp first-moment upper bound $\limsup \mathbb{E}[X_{\mathrm{entry}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})] \le D(\lambda a_\infty) e^{x+h}$ and, via deterministic potential bounds $\Phi_{\mathrm{mid}}, \Phi_{\mathrm{high}}$, proves $\Pr(\sigma_{\mathrm{bulk}} \le T) \to 0$ (including $1 - f = O_{\mathbb{P}}(L^{-5/3})$) without circularity for both the $b_1$-removed and $b$-removed systems.
4. **Canonical-spine token coupling and first-moment sandwich (Lemma 5.1 & Proposition 5.2).** Every drop hitting exact mass $J$ spawns a canonical-spine token surviving mergers whenever its host is the strictly larger parent, so every drop carries at most one living token. Driving its auxiliary pure-birth counter $\underline{M}_\alpha$ by superposition-thinning of the host's monomer clock yields $\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}}) \le X_{\mathrm{hit}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})$ deterministically. Factorial moments prove $\underline{X}_J^{\mathrm{spine}} \xrightarrow{d} \mathrm{Poisson}(D_J(\lambda a_\infty) e^{x+h})$, and sandwiching with the first-moment upper bound establishes Poisson convergence of $X_{\mathrm{hit}}^{(b_1)}(T)$ and the exact physical-time survival limit at $b = \lceil \sqrt{N} \rceil$.

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof of the Main Theorem.
- [verify_all.py](verify_all.py): Independent 7-check numerical and exact-CTMC verification suite (NumPy/SciPy).
- [verification_output.txt](verification_output.txt): Recorded output from executing `verify_all.py`.
- [log.md](log.md): Chronological research, proof-development, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory (`pc-trace/1-redacted`).
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
