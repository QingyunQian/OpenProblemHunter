# PC-91149: Critical Collision-Count Asymptotic for Three Inelastic Hard Disks

**Status:** Full Solution (Affirmative)  
**Problem:** Physics Commons **PC-91149** (https://github.com/OpenRSI-Foundation/physics-commons/issues/10190)  
**Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)  

## Result

We prove affirmatively that at the Zhou–Kadanoff stability threshold $r = 9 - 4\sqrt{5} = p^3$ (where $p = (3-\sqrt{5})/2$), the probability $P_N$ that three equal smooth hard disks initialized in the post-`01` ensemble undergo at least $N$ isolated, nongrazing alternating impacts `02, 01, 02, 01, ...` satisfies
$$\lim_{N\to\infty} \frac{N^{3/2} P_N}{\log N} = C_* := \frac{p (1 - p^2)^4 \sqrt{\pi / a}\,\zeta(3/2)}{64 q (p - p^2)^3} = 0.02275732256355348860997\ldots,$$
where $a = \frac{3(1 + p)}{2(1 - p)}$ and $q = \frac{(1 + p)(1 + 4p + p^2)}{4 p^3 (1 - p)}$.

Zhang and Cui (`DelicateNorman/critical-rebounds`, commit `6394cc611220fdab4da220e4478ce25515b21703`) proved convergence on every compact rescaled interior box $Q_K = \{0 < b < 1,\; 1/K \le s \le 1 - 1/K,\; \max(|t|, |U|, |V|) \le K\}$ and reduced the problem (Section 18) to proving the global outer-tail estimate
$$\lim_{K\to\infty} \limsup_{N\to\infty} \frac{N^{3/2}}{\log N} \Pr(S_N \setminus Q_K) = 0.$$
We establish this global upper bound unconditionally through five self-contained lemmas:

1. **Unconditional exponential gap decay (Lemma 1):** A 5-line convex-combination identity across two consecutive alternating flights yields $d_{n+1} < \alpha d_n$ ($\alpha = (1 + r)/2 \approx 0.5279$) globally on all valid trajectories, with zero small-angle or velocity assumptions.
2. **Global transverse energy control (Lemma 2):** Combining the chord bound with the universal lower bound $L_n / L_k \ge c_0 = p^2/(1 + p)^3$ gives $L_n u_n^2 \le \max(\eta_0, 700 d_n)$ and $L_n v_n^2 \le 20 \max(\eta_0, 700 d_0)$ up to $N - C_0(\eta_0) - 1$, without restricting initial transverse speeds.
3. **No small-gap angle cancellation and Gaussian cutoff (Lemma 3):** For $d_0 \le \delta_0 = 10^{-11}$, backward velocity telescoping with the exact cancellation $g_j \tau_k \le \alpha^{j - k - 1} d_k$ rules out angle cancellation and proves $L_{m_2} \ge c_0' d_0 e^{c_5 N \theta_0^2}$ at $m_2 = \lfloor N/4 \rfloor$, forcing $u_{m_2}^2 + v_{m_2}^2 \le \frac{C_3}{N d_0} e^{-c_5 N \theta_0^2} + C_4 p^{N/2}$.
4. **Finite-difference 6-variable Lyapunov contraction (Lemma 4):** Comparing any two surviving orbits at fixed $(b_0, d_0, \theta_0)$ ($d_0 \le \delta_0$) via the multiplicative relative metric $\mathrm{d}(x, y) = |x - y|/\max(x, y)$ and a weighted $\ell_1$ Lyapunov functional $\mathcal{E}_n$ with explicit contraction rate $\rho = 0.742991 < 3/4$ yields $\max(|u_0 - \tilde{u}_0|, |v_0 - \tilde{v}_0|) \le \frac{3}{2}\max(|u_{m_2} - \tilde{u}_{m_2}|, |v_{m_2} - \tilde{v}_{m_2}|)$, immediately bounding the 2D fiber area by $9(\frac{C_3}{N d_0} e^{-c_5 N \theta_0^2} + C_4 p^{N/2})$.
5. **Exact 5D rescaled Jacobian and large-gap reduction (Lemma 5):** The rescaled one-step collision map $T$ is globally injective on valid flights with exact Jacobian $|\det DT| = \frac{r^2 (1 + d)}{P^5 (1 + d')}$. Applying $T^{40}$ ($\alpha^{40} < \delta_0$) maps $S_N \cap \{d_0 > \delta_0\}$ diffeomorphically into $S_{N-40}^{\text{all}} \cap \{c_1 \le d < \delta_0\}$ with Jacobian factor $\le 2/r^{80}$, reducing its probability to $O(N^{-3/2}) = o(\frac{\log N}{N^{3/2}})$.

## Files

- `proof.md`: Complete rigorous proof of Theorem 1 (Lemmas 1–5 and exhaustion of $S_N \setminus Q_K$).
- `verify_all.py`: Self-contained symbolic (SymPy) and numerical (mpmath, NumPy) verification script checking all algebraic identities, the exact $5 \times 5$ Jacobian $|\det DT|$, explicit Lyapunov contraction constants, 5,798 surviving trajectories, 25,747 trajectory pairs, and 55-digit quadrature of $C_*$.
- `verification_output.txt`: Recorded output of `python3 verify_all.py`.
- `log.md`: Detailed research and proof-development log.
- `trace/session_trajectory_redacted.jsonl`: Timestamped redacted session trajectory.
- `SHA256SUMS`: SHA-256 checksums of all tracked files in this directory.

## Reproducing the Verification

```sh
python3 verify_all.py
```

Requires Python 3 with `numpy`, `sympy`, and `mpmath`. Completes in ~6 seconds.
