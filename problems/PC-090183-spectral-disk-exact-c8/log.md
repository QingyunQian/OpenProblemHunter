# Research Log — Physics Commons `PC-90183` (Issue `#1950`)

## Chronological Summary of Investigation

1. **Primary source study (`arXiv:2611.23556v1` and `#1950` proposer repository `disk/`):**
   - Opened and inspected Chruściński, Denisov, Tarnowski & Życzkowski (`arXiv:2611.23556v1`, §§2–4, §6) and all proposer files (`statement.md`, `README.md`, `pair.md`, `sharp.md`, `refined.md`, `verify.py`, `controls.py`, `mixing.py`).
   - Identified the exact mechanism of `pair.md` ($c_n = 4/H$ for $n \ge 9$) and `refined.md` ($\kappa = 19/60$ from a $9/10 + 1/10$ mixture of $E_1(t)$ and $E_2(t)$ with the loose cross-term bound $\delta \le 2\ell + 2\sqrt{BC}$).

2. **Adversarial numerical search: Genuine GKLS generators (`Question A`) vs. single-entry contractions (`Question B`):**
   - Ran analytic-gradient smooth-minimax searches over non-normal multi-jump traceless GKLS generators ($m \in \{1, 2, 3, 4, 6, 9\}$, random dense, nilpotent, rank-1, and perturbations around $A_{n,b}$) for $n = 3, \dots, 8$: **zero** genuine GKLS generators exceeded $L_n$ in any dimension.
   - Ran the analogous optimization over arbitrary contractions $Y$ with $Yv = u, Y^\dagger u = v, \|Y\|_{\mathrm{op}} \le 1$ (without imposing the full eigenmatrix equation $\mathcal{L}^\dagger(Y) = \lambda(Y + \alpha I)$): discovered verified strict counterexamples exceeding $L_n$ for $n = 3, 4, 5$, and later constructed an explicit closed-form rational family proving $c_n^{\mathrm{pair}} > L_n$ for **every** $n \in \{3, 4, 5, 6, 7\}$ (Theorem 3).
   - Tested the positive-map scale $\nu_{\mathrm{POS}}$: it eliminates the Pauli barrier in `sharp.md` ($\nu_{\mathrm{POS}}/\nu = 1$), but fails to reach $L_3$ on our $n = 3$ contraction witness ($\nu_{\mathrm{POS}}/\nu \approx 1.34 > 9/8$); abandoned.

3. **Key algebraic discoveries:**
   - Added the third elementary escape ensemble $E_3(t)$ (basis $\{u, v\}$ on $P$, Haar on $Q$), which replaces $-\frac{t^2}{3}(D_0 + S)$ by $-t^2 D_0$ and eliminates $D_0$ cleanly against $E_2(t)$ to yield $K_\delta \delta > K_S S + X$.
   - Derived the **4× sharper Minkowski Contraction Lemma** $\sqrt{(1+r^2)S - 2r(S-\delta)} \le a_{\max}\sqrt{C} + \sqrt{2\eta}$ (Lemma 3.2), the **disk-additivity real-part coupling** $s_{da}^2 \le D_0\ell$ (Lemma 3.1(3)), the **exact traceless off-pair eigenmatrix identity** $\langle v, \mathcal{L}^\dagger(Y) q_1\rangle = a_1 \lambda$ (Lemma 3.3), and the **exact $(D, F)$ Cauchy–Schwarz merging inequality** (Lemma 3.4(1)).
   - Also explored polar-ONB trace-norm ensembles (`E6_ONB`), zero-sum duality, and the $Q$-block eigenmatrix equation $\mathcal{L}^\dagger(Y)_{QQ} = \lambda Z_Q$: these gave numerical evidence toward $n = 7$ (`~2.045`) and $n = 6$ (`~1.858`), while careful checking caught a subtle $D_0 \to 0$ ridge in $n = 7$ where `E1..E3 + eq1` alone cannot drop below $2916/1421 \approx 2.052$, preventing any false claim of exact $c_7 = 100/49$.

4. **Self-caught errors during verification (all resolved cleanly):**
   - Caught an initial numerical optimizer artifact on $n = 7$ where Powell missed the tiny-$D_0$ ridge (`2.0408` vs true `2.052`); verified analytically and never claimed $c_7 = 100/49$.
   - Caught an interval-interpolation wrapping bug in $(1 - f) a + f b$ during initial branch-and-bound prototyping; switching to direct clamped box coordinates $(S, c_r, w_r, l_r, D_0/S, r, g_v, \Gamma)$ and scale-cancelling $\sqrt{S}$ in Minkowski dropped $c_8 = 9/4$ certification from $>500{,}000$ boxes down to $18{,}365$ splits ($2.9\text{ s}$).
   - Caught a sign flip (`+2i eps` vs `-2i eps`) in the unitary witness $Y^{(\varepsilon)}$ of Theorem 3 during `verify_all.py` execution; fixed and verified $r_{\mathrm{pair}}(\varepsilon = 10^{-4}) = 1.000000$.
   - Caught a vacuous check of `eq1` when random generators picked real (Hermitian) top eigenmatrices ($a_1 = 0$); updated `verify_all.py` to select complex non-Hermitian eigenmatrices and assert `n_eq1_checked == 6`.

5. **Final verification (`python3 -I verify_all.py`):**
   - Exact outward-rounded arbitrary-precision integer-interval proofs (resolution $B = 2^{30}$, zero floating point):
     - **Theorem 1:** $c_8 = 9/4$ exact ($S_0 = 1/80$, $18{,}365$ splits, $0$ remaining boxes).
     - **Theorem 2:** $c_7 \le 405/196 \approx 2.066327$, $c_6 \le 1000000/529011 \approx 1.890320$ (and $256/135 \approx 1.896296$), $c_5 \le 40000/23199 \approx 1.724212$, $c_4 \le 62500/39699 \approx 1.574347$, $c_3 \le 62500/43281 \approx 1.444052$ — strictly improving on Issue `#2243` across $n \in \{4, 5, 6, 7, 8\}$ (closing $n = 8$ completely) and on `#1950` (`refined.md`) across all $n \in \{3, 4, 5, 6, 7, 8\}$.
     - **Theorem 3:** Exact rational / integer-interval certification of $c_n^{\mathrm{pair}} > L_n$ for all $n \in \{3, 4, 5, 6, 7\}$.
   - Adversarial stress tests on random dense, nilpotent, rank-1, and near-degenerate multi-jump non-normal generators across $n = 3, \dots, 8$: zero violations.
