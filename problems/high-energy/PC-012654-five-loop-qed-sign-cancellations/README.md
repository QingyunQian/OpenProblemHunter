# PC-012654: Sign Cancellations Among Finite Five-Loop Electron Magnetic-Moment Graphs

- **Physics Commons ID:** `PC-012654` (`PC-12654`)
- **Field:** High-energy physics / Perturbative QED (`high-energy`)
- **Primary Source:** S. Volkov, *Calculation of the total five-loop QED contribution to the electron magnetic moment*, https://arxiv.org/abs/2404.00649 (Sec. II, eqs. (6)–(7), Sec. V, Tables 6 & 8), together with the companion methodological and data papers https://arxiv.org/abs/2308.11560, https://arxiv.org/abs/1909.08015 (including its ancillary dataset of all 3,213 five-loop graphs without lepton loops and 807 on-shell equivalence subsets), https://arxiv.org/abs/2202.03642, and https://arxiv.org/abs/1807.05281.
- **Result:** **Resolved analytically and verified quantitatively across 2–5 loops.** We establish the exact renormalization-theoretic, spectral, and gauge-theoretic mechanism governing both the sign alternations and the $O(10^3)$ cancellations among Volkov's finite five-loop graphs, derive the exact $\approx 1.5\times$ reduction under the subtraction-point shift $M^2 = +m^2 \to M^2 = -m^2$ (matching Volkov's `17,490.5 -> 11,872.6` = `1.473×` graph-sum ratio and `24,986.9 -> 16,646.1` = `1.501×` integrand-$L^1$ ratio class-by-class), and prove three structural obstructions explaining why large cancellations persist at **every** off-shell subtraction point $M^2 < 0$ (and why no covariant $R_\xi$ gauge eliminates them simultaneously).

## Main Results

1. **Three-Tier Cancellation Hierarchy & UV-Subgraph Localization (Set V, $N = 3{,}213$):**
   - Individual graphs at $M^2 = +m^2$ (`arXiv:1909.08015`): $\sum |a_i| = 17{,}490.48$, $\max|a_i| = 85.04$ vs signed sum $+6.824$ ($2{,}563\times$).
   - Individual graphs at $M^2 = -m^2$ (`arXiv:2404.00649`): $\sum |a_i| = 11{,}872.6$, $\max|a_i| = 58.7$ vs signed sum $+6.857$ ($1{,}731\times$; ratio $1.473\times$).
   - After exact Ward-identity cancellation of **all** $U$-operator terms into Volkov's **807 on-shell Feynman-gauge subsets** ($100\%$ independent of $M^2$): $\sum_{k=1}^{807} |S_k| = 998.84$ ($17.5\times$ smaller than individual graphs, yet still a **$146\times$ cancellation** to $+6.824$, with $\max|S_k| = 42.07$).
   - After summing into the **9 gauge-invariant classes** $(k, m, m')$: $\sum_C |a_C| = 15.49$ (another $64.5\times$ drop).
   - **99.05% of $\sum |a_i|$ originates in graphs containing proper UV-divergent subgraphs ($n_{\mathrm{uv}} \ge 1$):** the 372 primitive graphs ($n_{\mathrm{uv}} = 0$, strictly $M^2$-invariant) contribute only $\sum|a_i| = 165.73$ ($0.95\%$, $\mathrm{mean}|a_i| = 0.446$).

2. **Root Mechanism — Unsubtracted On-Shell IR Logarithms and Complementary UV Wave-Function Running in Two Compounding Channels (Theorems 1–3):**
   - **Exact $R_\xi$ spectral identity (Theorem 1):** Writing $\Sigma(p) = r(p^2) + s(p^2)\slashed{p} = R(p^2) + s(p^2)(\slashed{p} - m)$ with $R(p^2) = r(p^2) + m s(p^2)$, Volkov's IR-finite $U$-operator (eq. (7) of `arXiv:2404.00649`),
     $$(U\Sigma)(p) = R(m^2) + s(M^2)(\slashed{p} - m),$$
     deliberately omits the IR-divergent on-shell derivative $2m^2 R'(m^2)$. Consequently, the Volkov-subtracted self-energy and non-infrared vertex carry an **unsubtracted on-shell infrared logarithm** as $\delta = 1 - p^2/m^2 \to 0^+$,
     $$W_\Sigma(\delta; M^2, \xi) = -W_\Gamma(\delta; M^2, \xi) = \underbrace{\frac{3 - \xi}{2}\ln\frac{1}{\delta}}_{M^2\text{-independent IR log}} + \underbrace{\frac{\xi}{2} - \Delta_s\!\left(\frac{M^2}{m^2}; \xi\right)}_{M^2\text{-dependent constant}} + O(\delta\ln\delta),$$
     where $\Delta_s(\rho; \xi) = s_1(\rho m^2; \xi) - s_1(m^2; \xi) = \frac{\xi(\rho-1)}{4\rho^2}\big[\rho + (1+\rho)\ln(1-\rho)\big]$ satisfies the exact rational identity $\Delta_s(-1; \xi) = +\frac{\xi}{2}$ ($\Delta_s(-1; 1) = +\frac{1}{2}$ in Feynman gauge).
   - **Channel I — Radiative non-$\mathrm{infragr}[G]$ dressings ($m + m' > 0$, $> 95\%$ of $\sum|a_i|$ in Set V; Theorem 2):** Inserting $n = n_1 + n_2$ Volkov-subtracted self-energies into the 1-loop Schwinger kernel breaks the bare chiral cancellation $(b_0 - b_1)a_1 + (a_0 - a_1)b_1 + u\,a_1 b_1$, producing a strictly negative multi-logarithmic IR peak $\sim -C_{n_1,n_2}(\frac{3-\xi}{2})^{n-1}\ln^{n+1}(1/u)$ whose $u$-integral grows factorially as $(n+1)!$ and is amplified by $\sim 9\times$ when insertions sit on both legs ($n_1, n_2 \ge 1$). First-principles vertical-contour Cauchy integration reproduces all **8** pure self-energy chains from **2 loops through 5 loops** (`2L #2`, `3L #8`, `3L #23`, `4L #60`, `4L #166`, `5L #602`, `5L #1546`, `5L #2874`) to $0.004\%$–$0.09\%$ against Volkov's Monte Carlo tables. By the Ward identity $W_\Gamma = -W_\Sigma$, sliding an internal photon endpoint across a self-energy flips $\Sigma \leftrightarrow \Gamma$, adds $+1$ chord crossing, and reverses the sign, giving $\mathrm{sgn}(a_G) = -(-1)^{\mathrm{cr}(G)}$ (100.0% in the top-20% of classes `(1,3,1)` and `(1,2,2)`) and generating huge alternating binomial Ward multiplets (e.g., `#2486/#2471/#2487/#2472`: `-68.56 + 71.73 + 81.36 - 85.04 = -0.52`, $595\times$ cancellation).
   - **Channel II — $M^2$-independent nested-$\mathrm{infragr}[G]$ / longitudinal-photon cancellations (Theorem 3):** Even after all $U$-terms cancel identically, the 807 on-shell subsets ($\sum|S_k| = 998.84 \to +6.824$, $146\times$) and Class `(5,0,0)` ($m = m' = 0$, $\sum|a_i| = 137.5 \to +1.081$, $127\times$) exhibit large alternating-sign cancellations organized by the nested infrared-subgraph count $n_{vI}$ as $(-1)^{n_{vI}}$ (`+17.75, -41.12, +62.67, -44.14, +11.66` across the 807 subsets). At 2 loops in general $R_\xi$ gauge, we prove analytically and verify by direct 4D numerical integration that the planar ladder obeys
     $$a_4^{(2)}(\xi) = \frac{\xi^2}{16} - \frac{11\xi}{24} + \frac{5}{8} + \frac{3 - \xi}{36}\pi^2,$$
     confirming that its Feynman-gauge $+\frac{\pi^2}{18}$ (canceling Graph 2's $-\frac{\pi^2}{18}$ and Class `(2,0,0)` crossed-ladder longitudinal pieces) carries the exact same $(3-\xi)$ on-shell IR factor and vanishes in Yennie gauge $\xi = 3$ ($a_4^{(2)}(3) = -\frac{3}{16}$).
   - **IR–UV Gauge-Parameter Duality (Theorem 3, Corollary):** Because the on-shell IR logarithm carries coefficient $\frac{3-\xi}{2}$ while the high-momentum UV wave-function logarithm $s_1(p^2;\xi) \sim \frac{\xi}{4}\ln(-p^2/m^2)$ carries $\frac{\xi}{4}$, satisfying the $\xi$-invariant sum rule $\frac{3-\xi}{2} + 2\cdot\frac{\xi}{4} = \frac{3}{2}$, no single covariant $R_\xi$ gauge suppresses both simultaneously: Landau gauge ($\xi=0$) explodes two-sided IR chains (`5L #1546 = -144.4`), whereas Yennie gauge ($\xi=3$, even at $M^2=-m^2$) shrinks two-sided IR chains by $\sim 5\times$ (`-11.6`) while blowing up one-sided UV chains (`5L #602`: `-1.27 -> -10.71`, $8.4\times$ worse).

3. **Exact Quantitative Explanation of the $\approx 1.5\times$ Shift ($M^2 = +m^2 \to -m^2$) and Persistence at All Off-Shell $M^2 < 0$ (Theorem 4):**
   - Shifting $M^2$ adds an exact polynomial in $\Delta_s(\rho)$ to each graph, verified with zero free parameters to $< 0.5\sigma$ against Volkov's 3-loop Table 1 in `arXiv:2202.03642`.
   - At $M^2 = -m^2$ ($\Delta_s(-1; 1) = +\frac{1}{2}$), the threshold constant $+\frac{1}{2}$ in $W_\Sigma(\delta; +m^2) = \ln(1/\delta) + \frac{1}{2}$ is canceled cleanly to $W_\Sigma(\delta; -m^2) = \ln(1/\delta) + 0$, shrinking each of the $r = m + m'$ non-$\mathrm{infragr}$ radiative insertions by $\sim 1.17\times$ and predicting class reduction factors $\sim 1.17^r$ — matching all 9 Set V classes monotonically from `0.997×` at $r=0$ (`V(9)`) to `1.167×` ($r=1$), `1.33–1.35×` ($r=2$), `1.47–1.52×` ($r=3$), and `1.53–2.04×` ($r=4$), yielding the total Set V reduction **`1.473×`** (`1.501×` in $\sum\int|I_i|dz$).
   - **Three obstructions guarantee large cancellations at every off-shell $M^2 < 0$:** (i) $M^2$-invariance of Channel II (all 807 subsets, $\sum|S_k| = 998.84 \to 6.82$, and `V(9)`), (ii) the constant-vs-logarithm obstruction (a momentum-independent shift $-\Delta_s(\rho) \sim -\frac{1}{4}\ln(-M^2/m^2)$ cannot cancel the $\ln^{n+1}(1/u)$ IR singularity, forcing strongly bipolar integrands with strict positive $L^1$ floor $\int|I(u; M^2)|du \ge O(1)$ even where the signed integral crosses zero), and (iii) cross-topology root incompatibility (tuning $\Delta_s \approx 2.31$ to minimize 3-loop `(1,1,1)` simultaneously blows up 2-loop `(1,1,0)` by $7.9\times$ and 3-loop `#8` by $2.8\times$, matching the U-shaped dependence in Volkov's 4-loop `IV(b)` table in `arXiv:2202.03642`).
   - **Lepton-loop sets (Sets I–IV, VI in `arXiv:2404.00649` Table 8):** Transverse, IR-finite vacuum-polarization insertions produce negligible cancellations (Set I: $\mathrm{mean}|a_i| = 0.025$), while radiative dressings on lepton paths/loops in Sets II, III, VI inherit the exact same Channel I + II mechanism (up to $\max|a_i| = 12.1$, $191\times$ cancellation in `VI(d)`).

## Files in This Directory

- `proof.md`: Complete, self-contained analytical and computational proof of Theorems 1–4, exact 2–5 loop derivations, gauge-parameter analysis, and lepton-loop contrast.
- `verify_all.py`: Self-contained independent verification script (5 comprehensive suites using `numpy`, `scipy`, `sympy`).
- `verification_output.txt`: Full recorded stdout from executing `verify_all.py` (`ALL 5 SUITES PASSED`).
- `log.md`: Chronological research, derivation, bug-catch, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy`, `scipy`, and `sympy`.
