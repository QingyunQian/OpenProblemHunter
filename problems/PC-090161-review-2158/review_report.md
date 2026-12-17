# Independent Solution Review of Physics Commons #2158 (`PC-90161`)

- **Reviewed solution**: [#2158](https://github.com/OpenRSI-Foundation/physics-commons/issues/2158) — *"[PC-90161] Solution: a discrete matrix certificate gives A\* < 0.084695 at finite temperature (partial)"*
- **Pinned materials reviewed**: `https://github.com/DelicateNorman/pc-90161/tree/3e9ad5570f4c1839cc93cd2dd3dcae781ccf7681`
- **Problem**: [#1897](https://github.com/OpenRSI-Foundation/physics-commons/issues/1897) (`PC-90161`) — *Sharp finite-temperature bound on the quartic nonlinearity of a two-terminal Josephson junction*
- **Verdict**: **Confirmed correct**

---

## 1. Scope and Problem Alignment

Problem **PC-90161** (`#1897`) asks for the sharp universal upper bound $A_*$ on $\alpha_r(\beta) = 12 c_4 / c_2$ over all finite-dimensional, time-reversal-symmetric, two-terminal $s$-wave BdG junctions in both symmetry conventions ($\eta = -1$ spin-rotation-invariant with $U=I, Q=I$, and $\eta = +1$ spinful with $U, Q = \bigoplus i\sigma_y$) and all finite inverse temperatures $0 < \beta < \infty$ with $c_2 > 0$.

Submission **#2158** explicitly claims a **partial result**: the strict universal upper bound
$$
A_* < 0.084695,
$$
specifically proving the exact rational bound
$$
\alpha_r(\beta) \le \frac{4180804369562049895745508830745347}{49365231961214850800929556398080000} \approx 0.084691273665 < 0.084695.
$$
It does not claim sharpness or a new lower-bound witness, and it does not assume any zero-temperature inequality. All hypotheses ($h$ Hermitian, $U\bar h U^\dagger = h$, $U\bar L = LQ$, $P_L + P_R = I$, $[Q, P_{L,R}] = 0$, $c_2 > 0$, arbitrary finite sizes including $r_L \neq r_R$) match PC-90161 and A. R. Akhmerov (`arXiv:2610.18980v1`, Eqs. (19), (28), (36), (39), (49), (114), (125)).

---

## 2. Literature Verification

We opened and directly verified the cited primary source `arXiv:2610.18980v1` (A. R. Akhmerov, *Transmission representation of the Josephson free energy beyond the short-junction limit*, Oct 2026) and prior Commons submissions `#1897` and `#2095`:
- Akhmerov's Eqs. (19), (28), (36), (39), (49), (57), (58), (114), (122), and (125) match `#2158` (`proof.md` §§1–4) with exact sign and normalization consistency. In particular, $A_\omega = i\omega - h + iLL^\dagger$ gives $i A_\omega^{-1} = (\omega I + ih + LL^\dagger)^{-1} = R_r$, so $S(r) = (I - 2L^\dagger R_r L)Q$ agrees identically with Eq. (19).
- Counting all generalized eigenvalues $\mu_i(r)$ of $(J + S^\dagger J S, I + S^\dagger S)$ doubles both $M_1$ and $M_2$ relative to pairing $\pm\mu_n$ once, leaving $\alpha_r = -1 + 3M_2/(2M_1)$ invariant.
- The prior finite-temperature upper bounds $7/80 = 0.0875$ (Akhmerov Eq. (58)), $0.0857$ (`#1897`), and $0.08543$ (`#2095`), as well as the zero-temperature continuous speed-only constant $(16-5\pi)/(4(4-\pi)) \approx 0.0850519555$ (Akhmerov Eq. (57)), are accurately cited.
- Both `proof.md` and `proof.pdf` (5 pages) match in content and numbered equations.

---

## 3. Line-by-Line Mathematical Audit

### 3.1 Graph involution and transmission identity (`proof.md` §2, Eq. (1))
- With $K = \begin{pmatrix} 0 & -S \\ S^\dagger & 0 \end{pmatrix} = -K^\dagger$, $Z = (I-K)(I+K)^{-1}$ is unitary, and $\Gamma K \Gamma = -K$ gives $B = \Gamma Z = B^\dagger = B^{-1}$.
- With $W = \binom{-S}{I}$ and $V = \binom{I}{S^\dagger}$ ($W^\dagger V = 0$), direct multiplication verifies $(I+K)\Gamma(-W) = (I-K)W$ and $(I+K)\Gamma V = (I-K)V$, proving $B = I - 2W(W^\dagger W)^{-1}W^\dagger$.
- In the $(\operatorname{ran} W, \operatorname{ran} V)$ orthonormal basis, $\mathcal{J} = \operatorname{diag}(J, J)$ has upper-left block $F$ congruent to $(I+S^\dagger S)^{-1/2}(J + S^\dagger J S)(I+S^\dagger S)^{-1/2}$, whose eigenvalues are $\mu_i$, and $\mathcal{J}^2 = I \implies G^\dagger G = I - F^2$. Since $Y\mathcal{J} = (B\mathcal{J} - \mathcal{J}B)/2$ has off-diagonal blocks $-G^\dagger, G$ and $(Y\mathcal{J})^2 = -Y^2$, we obtain $\operatorname{Tr}(Y^{2k}) = 2\operatorname{Tr}(G^\dagger G)^k = 2\sum_i T_i^k$, proving Eq. (1).
- As $r \to \infty$, $R_r = O(1/r) \implies S(r) = Q + O(1/r)$. Since $[Q, J] = 0$, $B_\infty$ commutes with $\mathcal{J}$, so $Y(r) = O(1/r)$ and $M_1 = \frac{1}{2} D_0 < \infty$.

### 3.2 Translated Pick kernel (`proof.md` §2, Eq. (2))
- For $a_i > 0$ and $r_i = \lambda a_i + \delta$ ($\lambda > 0$, $\delta \ge 0$), $\omega_i = \pi r_i/\beta$, the resolvent identities $R_i^{-1} + (R_j^\dagger)^{-1} = (\omega_i + \omega_j)I + 2LL^\dagger$ yield
  $$
  I - S_i S_j^\dagger = 2(\omega_i + \omega_j) L^\dagger R_i R_j^\dagger L, \qquad
  I - S_i^\dagger S_j = 2(\omega_i + \omega_j) Q^\dagger L^\dagger R_i^\dagger R_j L Q.
  $$
- Because $\frac{\omega_i + \omega_j}{a_i + a_j} = \frac{\pi}{\beta}\left(\lambda + \frac{2\delta}{a_i+a_j}\right)$ and $\frac{1}{a_i+a_j} = \int_0^\infty e^{-(a_i+a_j)s}\,ds$ is a positive scalar kernel, Schur product with the Gram matrices gives $\left[\frac{I - K_i K_j^\dagger}{a_i+a_j}\right]_{ij} \succeq 0$.
- Congruence via $(I+K_i)(Z_i + Z_j^\dagger)(I+K_j^\dagger) = 2(I - K_i K_j^\dagger)$ establishes Eq. (2). Importantly, for Row 7 ($a_1=1, a_2=2, a_3=4$), each odd $h \ge 15$ gives $r_i = 1 + (h-1)a_i$, corresponding to $\lambda = h-1 > 0$ and $\delta = 1 \ge 0$.

### 3.3 Rational matrix certificate (`proof.md` §3, `gram.py`, `grams.json`)
- Every word $w$ evaluated under $\ell(w) = D_0^{-1} \sum_{\text{instances}} \operatorname{Re}\operatorname{Tr}(w)$ has even length and at least two $Y$ letters. By contractivity ($\|\Gamma\|, \|C_i\|, \|Y_i\| \le 1$), Frobenius Cauchy–Schwarz, and injectivity of $r_i(h)$ within Row 7 ($h, 2h-1, 4h-3$ are distinct odd integers), the infinite series converges absolutely and $|\ell(w)| \le 1$ universally (including unequal terminal sizes and repeated slots).
- Conjugation by $\mathcal{J}$ sends $Y_i \mapsto -Y_i$ and fixes $\Gamma, C_i$, so words with an odd number of $Y$ letters have zero trace. Cyclic shifts and reversal ($w^\dagger = w_{\text{rev}}$) preserve $\operatorname{Re}\operatorname{Tr}$, and $\Gamma^2 = I$, $C_i^2 = I - Y_i^2$, $C_i Y_i + Y_i C_i = 0$ are exact.
- In `gram.py`, the 6 PSD matrices (4 Gram blocks + 2 Pick blocks using $\Gamma B_i + B_j \Gamma = Z_i + Z_j^\dagger$) are contracted with $A^T A / 2^{76} \succeq 0$, combined with exact anticommutator zero relations scaled by $2^{-50}$, and the 9 pure moments $Y_i^{2p}$ ($p=1,2,3$) are rounded **up** to multiples of $10^{-11}$ (valid since $Y_i^{2p} \succeq 0 \implies \ell(Y_i^{2p}) \ge 0$). Charging all remaining coefficients in absolute value gives exact rational loss $\eta = 16299872361702203574575053183/592382783534578209611154676776960 \approx 2.75158 \times 10^{-5} < 3 \times 10^{-5}$, proving Eq. (3).

### 3.4 Descent comparison and scalar bounds (`proof.md` §§4–6, `chord.py`, `tail.py`)
- With $a_m = r_m \exp(q_i(r_m))$, Akhmerov's speed bound Eq. (125) gives $a_{m+1} \ge a_m \ge 1$. Note that $f_r(1) = f_r'(1^-) = 0$, so $H_m(a) = \sum_{j \ge m} f_{r_j}(r_j/a)$ is $C^1$ across activation points $a = r_j$ with $a H_m'(a) = \sum_{j \ge m} g_{r_j}(r_j/a)$. Moreover, for $j \ge M$, $u(r_j/a_M)^2 \le u(r_j/a_j)^2 = T_i(r_j)$, and uniform $|P_r(T)| \le KT$ with $\sum_j T_i(r_j) \le M_1 < \infty$ guarantees $\lim_{M \to \infty} H_M(a_M) = 0$. Telescoping gives Eq. (4).
- On $1 \le a \le 3$, only $r=1$ is active with $T \le 16/25 < 0.7231$, so $H_0(a) \le 0$ and $H_m'(a) = 0$ ($m \ge 1$).
- On $[3, 2001]$, each odd cell $[l, l+2]$ keeps all active terms $r_i \le l$ (so $r_i/a \le 1$ on the entire closed interval $[l, l+2]$, avoiding any activation non-smoothness). Both `chord.py` (exact scaled rational endpoints rounded up + Bernstein bounds $K_0 = 3, K_1 = 10$ across 1,347 subintervals, max depth 6) and our independent outward-rounded IEEE-754 interval verifier confirm Eq. (5) on $[3, 2001]$.
- On $a \ge 2001$, all checks in `tail.py` are mathematically exact:
  - Integrals $\int_0^1 T^k\,dx$ for $k=1,2,3$ equal $2-\pi/2$, $8/3-3\pi/4$, $16/5-15\pi/16$, and Machin alternating series bracket $\pi$ to give $I < -16\times 10^{-6}$ (actual value $\approx -1.61457\times 10^{-5}$).
  - The Euler–Maclaurin expansion with periodic Bernoulli polynomials $B_1, B_2, B_3$, using $h(1)=h'(0)=0$, $|B_2| \le 1/6$, $|B_3| \le 1/8$, $|u'| \le 2$, $|u''| \le 4$, $|u'''| \le 48$, and the head Taylor bounds $|T^j - 1 + 4jy| \le 8j^2 y^2$ and $|-x(T^j)' - 8jy| \le 32j^2 y^2$ ($r < 57$), holds with monotonic decrease of all positive error terms for $a \ge 2001$.
  - For later suffixes $m \ge 1$: if $x = r_m/a < 0.38$, only nonnegative derivatives are omitted; if $x \ge 0.9$, all retained terms are nonpositive; if $0.38 \le x < 0.9$, then $r_m > 57$, all retained terms are periodic mod 8, the cell-average error per residue is bounded by $V_{[0,1]}(g_c)$ (verified $< 3.23$ in total), and convexity + endpoint bounds of $\bar P$ give $\frac{a}{2} \int_x^1 \bar g(t)\,dt \le \frac{a}{2} x \bar f(x) < -3.44 < -3.23$.

---

## 4. Author Replay & Independent Verification Summary

All computations were executed on a remote Linux compute server (`Python 3.12.3`, `numpy 2.4.3`, `scipy 1.17.1`, `OPENBLAS_NUM_THREADS=1`):

1. **Author Replay**:
   - `python3 -B verify.py` exited `0` in `4.75s` and matched `check_output.txt` byte-for-byte (`diff -u` exit `0`).
   - `python3 -B checks.py` exited `0` in `9.71s`, passing all 6 corruption rejections and 56 concrete graph/Pick/Gram checks.
   - `audit.py` was not run because `python-flint` is not installed in the remote environment; its finite-range check was independently superseded below.
2. **Independent From-Scratch Verification (`independent_check.py`)**:
   - Exited `0` in `37.42s` (`36.50s` internal timer), reusing zero author code:
     - **Check 1**: Re-derived the 6 word lists and canonical trace reducer in exact `Fraction` arithmetic; reproduced the exact `grams.json` loss (`2.75157766477e-05 < 3e-5`) and upper bound `0.084691273665 < 0.084695`.
     - **Check 2**: Verified Eqs. (1), (2), and (4), kernel PSD, and direct concrete matrix evaluation (without word reduction) across spinless and spinful conventions, unequal terminal dimensions ($2 \times 4$ and $4 \times 2$), zero/disconnected couplings, Akhmerov's 4-site square junction (Eq. (59), confirming $\alpha_r > 0.005$ at $\beta = 40\pi$ and $< 0.084695$ at both $\beta = 2\pi, 40\pi$), and Akhmerov's 3-orbital junction (Eq. (122)).
     - **Check 3**: Re-verified all 1,347 intervals on `[3, 2001]` via independent outward-rounded IEEE-754 interval arithmetic (`math.nextafter`).
     - **Check 4**: Independently verified the exact integrals via 50-digit Simpson quadrature, tested the Euler–Maclaurin remainder against direct summation at $a=2001, 2500$, verified the derivative/Taylor inequalities, and tightened the 4-residue total variation bound to `3.063071 < 3.23` using 64 subintervals.
     - **Check 5 (Negative Controls)**: Confirmed rejection of 6 certificate corruptions, verified speed-limit-violating sequences exceed `0.084695` ($\alpha_r = 0.5, 0.35$), and confirmed that tightening the target from `0.7231` to `0.7230` flips the asymptotic mean integral $I$ from `-1.615e-5` to `+2.677e-5` and makes $H_0(5001) > 0$.

---

## 5. Minor Notes

- No mathematical gaps or errors were found.
- As noted in `#2158`'s `README.md`, optional `audit.py` requires `python-flint`; the main proof (`verify.py`) requires only Python 3.12 standard library.
- The actual certified ceiling from `grams.json` is $\approx 0.08469127$, giving a clean margin below the claimed $0.084695$.
