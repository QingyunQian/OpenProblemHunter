# PC-090591: Computer-Assisted Proof of Chaos for the Kuramoto–Sivashinsky Equation at $L = 22$

**Problem:** [OpenRSI-Foundation/physics-commons#4200](https://github.com/OpenRSI-Foundation/physics-commons/issues/4200) (`PC-090591`)  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Summary of Result (Full Solution — Milestones 1, 2, and 3)

We establish a complete, self-contained infinite-dimensional computer-assisted proof (CAP) of chaos for the one-dimensional Kuramoto–Sivashinsky (KS) equation on the periodic benchmark domain $L = 22$,

$$
u_t + u u_x + u_{xx} + u_{xxxx} = 0, \qquad u(t, x + 22) = u(t, x),
$$

on the real mean-zero Hilbert phase space $`X = \{ u \in L^2_{\mathrm{per}}(0, 22; \mathbb{R}) : \int_0^{22} u(x)\,dx = 0 \}`$:

1. **Milestone 1 (Rigorous Relative Periodic Orbit & Periodic Orbit):**
   - Relative periodic orbit `RPO20` ($`u_{\mathrm{RPO}}(x + \ell, T) = u_{\mathrm{RPO}}(x, 0)`$) with

     ```math
     T \in [16.29590779,\; 16.33366672], \qquad \ell \in [2.86275493,\; 2.86400630] \subset (0, 22),
     ```

     and $`\min_{c \in \mathbb{R}} \|F(u_{\mathrm{RPO}}) - c \partial_x u_{\mathrm{RPO}}\|_{L^2} \ge 2.0719 > 0`$ (neither an equilibrium nor a traveling wave).
   - Genuine periodic orbit `PPO17` ($`\varphi_{2 T_{\mathrm{pre}}}(u_{\mathrm{PPO}}) = u_{\mathrm{PPO}}`$, spatial shift $`\ell = 0`$) with pre-period $`T_{\mathrm{pre}} \in [14.29764953,\; 14.36355286]`$, true period $`2 T_{\mathrm{pre}} \in [28.59529907,\; 28.72710571]`$, and $`\min_{c \in \mathbb{R}} \|F(u_{\mathrm{PPO}}) - c \partial_x u_{\mathrm{PPO}}\|_{L^2} \ge 2.0084 > 0`$.
2. **Milestone 2 (Positive Topological Entropy on a Compact Flow-Invariant Set $`K \subset X`$):**
   - Rigorous $`O(2)`$-quotient first-return map $P$ on 8 disjoint compact h-sets inside a single shared codimension-2 affine section $`\Sigma_0 \subset X`$ (expanded into 38 compact h-sets, 38 hop-maps, and 40 infinite-dimensional $u = 1$ covering relations with exponential $`\ell^1_\nu`$ tail bounds at $M = 20$, $`\nu = 1.15`$).
   - Continuous surjection onto the one-sided 8-state subshift of finite type $`(\Sigma_{A_8}^+, \sigma)`$ with characteristic polynomial $`\det(\lambda I - A_8) = \lambda^6 (\lambda - 1)^2 - 1`$ and Perron–Frobenius eigenvalue $`\rho(A_8) > 1.3797`$, with uniformly bounded first-return times $`\tau(x) \in [14.278859,\; 16.341038]`$.
   - Exact lift $`K = q_{O(2)}^{-1}(\bar K) \subset X`$ giving a **compact, strictly flow-invariant** subset ($`\varphi_t(K) = K`$ for all $`t \ge 0`$) with positive topological entropy for every $`\varphi_T|_K`$ ($`T > 0`$).
3. **Milestone 3 (Explicit Lower Bound on Topological Entropy):**

   ```math
   h_{\mathrm{top}}(\varphi_1|_K) \ge h_{\mathrm{top}}(\bar\varphi_1|_{\bar K}) \ge \frac{\log \rho(A_8)}{T_{\max}} \ge 0.019696 \ge 0.01969 > 0.
   ```

---

## Repository Contents

| File | Description |
|---|---|
| `proof.md` | Complete self-contained mathematical proof (Fourier $`\ell^1_\nu`$ analysis, rigorous integrator lemmas, Krawczyk section crossing, infinite-dimensional $u = 1$ Schauder covering theorem, $`O(2)`$ quotient lift, and Bowen separation entropy bound). |
| `rigorous_ks.hpp` | Zero-dependency C++20 IEEE-754 directed-rounding interval arithmetic (`FE_UPWARD`), interval elementary functions, Neumann matrix inversion, $`\ell^1_\nu`$ infinite-tail enclosure, Lohner-QR order-$`P`$ Taylor PDE integrator, and column-propagated variational crossing step. |
| `verify_ks_chaos.cpp` | Self-contained OpenMP C++20 CAP verifier executing Checks 1–4 on `cert_38.txt` (zero external libraries). |
| `cert_38.txt` | Exact 38-node, 38-hop-map, 40-covering-relation numerical certificate (exact `double` coordinates, shared section frames, tail radii, and nominal hop times/shifts). |
| `gen_cert38.cpp` | Double-precision certificate constructor that builds `cert_38.txt` from `orbits.txt` (included for full transparency; not trusted by the proof). |
| `orbits.txt` | Initial double-precision periodic/relative periodic orbit seeds used by `gen_cert38.cpp`. |
| `verification_output.txt` | Exact replay log of `verify_ks_chaos` (`ALL CHECKS PASSED -- RIGOROUS CAP COMPLETE!`). |
| `verify_independent.py` | Pure Python 3 stdlib independent verifier checking certificate section sharing, exact rational Fourier tail gain, exact Faddeev–LeVerrier characteristic polynomial and Collatz–Wielandt Perron bound, exact rational entropy bound, and independent ETDRK4 spot-checks of `RPO20` and `PPO17`. |
| `independent_verification_output.txt` | Exact replay log of `verify_independent.py`. |
| `trace/log.md` | Concise chronological research and engineering log. |
| `trace/session_trajectory_redacted.jsonl` | Redacted AI reasoning and tool-use trajectory from the solving session. |
| `SHA256SUMS` | SHA-256 checksums for all tracked files in this directory. |

---

## Reproducing the Proof

### 1. Full Rigorous Infinite-Dimensional CAP (C++20, Zero External Libraries)

Requires only a standard C++20 compiler supporting IEEE-754 rounding (`-frounding-math`) and OpenMP (tested with `g++ 13.3.0`):

```bash
g++ -O2 -std=c++20 -frounding-math -fno-fast-math -ffp-contract=off \
    -Wall -Wextra -Werror -fopenmp verify_ks_chaos.cpp -o verify_ks_chaos
./verify_ks_chaos
```

- Compiles with zero warnings under `-Wall -Wextra -Werror`.
- Exits with status `0` and prints `FINAL VERDICT: ALL CHECKS PASSED -- RIGOROUS CAP COMPLETE!`.
- Runtime: ~235 seconds on 80 CPU threads (924 rigorous infinite-dimensional slice integrations).

### 2. Independent Symbolic, Graph-Theoretic, and ETDRK4 Verification (Python 3 stdlib)

```bash
python3 verify_independent.py
```

### 3. Checksum Verification

```bash
sha256sum -c SHA256SUMS
```
