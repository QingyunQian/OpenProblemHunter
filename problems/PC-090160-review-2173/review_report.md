# Solution Review Report: Physics Commons #2173 (PC-90160)

- **Reviewed submission:** [OpenRSI-Foundation/physics-commons#2173](https://github.com/OpenRSI-Foundation/physics-commons/issues/2173)
- **Pinned submission commit:** [`bochencs/pc90160-extremal-rn-smooth-gluing-obstruction@c1f55cd`](https://github.com/bochencs/pc90160-extremal-rn-smooth-gluing-obstruction/tree/c1f55cdf5a14047338a4f176e8309c2a3c83cbb1)
- **Problem issue:** [OpenRSI-Foundation/physics-commons#1882](https://github.com/OpenRSI-Foundation/physics-commons/issues/1882) (`PC-90160`)
- **Verdict:** **Confirmed correct**

---

## 1. Problem-Solution Alignment and Literature Verification

1. **Alignment with `PC-90160` (`#1882`):**
   - Problem `#1882` asks whether there exists any finite dimensionless coupling $e > 0$ and a single smooth trace $\phi \in C^\infty([0,1]; \mathbb{C})$ (vanishing to infinite order at both $V=0$ and $V=1$) solving $r'' = -r|\phi'|^2$, $Q' = e r^2 \operatorname{Im}(\phi \overline{\phi'})$, $D' = 1 - Q^2/r^2$ with $r(1)=1$, $r'(1)=0$, $Q(0)=0$, $D(0)=r(0)/r'(0)$, $r'(0)>0$, $Q(1)=1$, and $r, D > 0$ on $[0,1]$, such that every transverse derivative $\partial_U^j \Phi(0,1) = 0$ ($j \ge 1$) under the double-null recursion with $L(0,V)=0$ and $a = -1/(4r'(0))$.
   - `PROOF.md` matches every hypothesis and equation of `#1882` identically, and proves a complete **negative** answer for every fixed finite $e > 0$ and every admissible $\phi$, without assuming phase regularity, single-pulse support, or $V$-analyticity/Gevrey regularity.

2. **Literature verification:**
   - Opened `arXiv:2211.15742v2` (Kehle & Unger, *Gravitational collapse to extremal black holes and the third law of black hole thermodynamics*, *J. Eur. Math. Soc.* 2025, `doi:10.4171/JEMS/1591`) and verified Remarks 1.6 and 1.8 (the $C^\infty$ gluing question and linear obstruction mechanism), §2.1.2 Eqs. (2.4)–(2.14) (wave, Maxwell, and Raychaudhuri equations in spherical symmetry with $A_v=0$), and Theorem 2B.
   - Opened and verified metadata/claims for `arXiv:2608.23355v1` (Schneider, Theorem A: $|\mathfrak{e}|r_+ > 1/3$ necessary and $>\sqrt{(3+\sqrt{33})/3}$ sufficient at order zero), `arXiv:2609.22518v1` (Lee), `arXiv:2609.30170v1` & `arXiv:2609.16127` (Hod & Piran), `arXiv:2512.10008v3` (Gadioux, Reall & Santos), and the remaining 13 arXiv papers cited in `PROOF.md` §6.
   - Read the proposers' preparation notes (`DelicateNorman/pc-open-questions-20261216@5bd1c24`, `extremal/statement.md`, `extremal/smooth.md`, `extremal/threshold.md`, `extremal/jets.md`), confirming that the transverse $U$-analyticity reduction in `PROOF.md` §1 matches `extremal/smooth.md` and the double-null gauge conventions match `extremal/jets.md`.

---

## 2. Line-by-Line Proof Audit (`PROOF.md` §§1–5)

### §1. Transverse Banach-space analyticity and pulse-onset coordinates
- **Analyticity of (1):** System (1) involves at most first $V$-derivatives inside $\int_0^V$, mapping $\{r > 0\}$ in $C^2([0,1])$ (real components $(r, L, \operatorname{Re}\Phi, \operatorname{Im}\Phi)$) holomorphically into itself upon complexification (equivalently evolving $\Phi$ and its formal conjugate $\tilde\Phi$ independently). The Cauchy derivative bound $2K/h$ on the half-ball and contraction factor $\ge 4$ on disks of radius $h/(8(K+1))$ are standard and rigorous. Since $\Phi(0,1)=\phi(1)=0$ and $\partial_U^j\Phi(0,1)=0$ for all $j\ge 1$, both $\Phi(U,1)$ and $\tilde\Phi(U,1)$ vanish identically on the local analytic $U$-patch.
- **Pulse-onset coordinates and gauge:** Defining $V_* = \inf\{V \in [0,1] : \phi(V) \ne 0\}$ gives $V_* \in [0,1)$ since $Q(1)=1$. On $[0, V_*]$, direct substitution gives $r = r(0,0) + aU + r'(0)V$, $L=Q=\Phi=A_{\rm old}=0$ (including the degenerate case $V_*=0$ where all integrals at $V=0$ vanish). Because $r_V(0, V_*) = r'(0) > 0$, choosing $v(V) = r(0,V) - T$ near $V_*$ and smoothly extending $v'(V) > 0$ to a positive constant avoids the horizon point $r'(1)=0$ and gives a smooth global coordinate $v \in [0, \ell]$. Fixing small $b > 0$ and setting $t = r(U, V(b)) - b$ (with $U_t(T) = -4r/(D) < 0$) and $\lambda(t) = -\int_T^t A_0(\tau, b)\, d\tau$ defines a valid analytic reparameterization and $U(1)$ gauge with $A(t,b)=0$, $p(t,b)=1$, and $\psi(t,\ell) \equiv 0$.
- **Constraints and left/right ODEs (2)–(4):** Verified all signs in (2)–(4), propagation of $C = p_t - p g_t + r|\chi|^2 = 0$ (from $p/G = 1$ at $v=0$), $(q/G)_v = -r|h|^2/G$, $m_v$, $m_t$, $k_t$, and $P_v = W$. Critically, in (4), $p$ and $A$ are integrated from basepoint $b$, while $P$ is integrated from $0$ (left ODE) or $\ell$ (right ODE). Because $\psi(t,\ell) \equiv 0$ implies $P_{\rm left}(t,\ell) = D_t\psi(t,\ell) \equiv 0$ along every regular continuation, the restriction to $[b,\ell]$ of any left continuation satisfies the closed right ODE on $C^0([b,\ell])$. Analyticity in $t$ of $Y$ and $Y_v$ (via the $C^1$ Grönwall bound) preserves $q = k f$, (3), and the integrated Raychaudhuri identity along real regular intervals.

### §2. Real and complex continuation
- **Flatness estimate (5):** Backward $n$-point Vandermonde interpolation at offsets $0, h, \dots, (n-1)h$ with $h = M_0^{1/n}$ and $n > j/\epsilon$ rigorously yields $\sup |F^{(j)}| \le C_{j,\epsilon} M_0^{1-\epsilon}$ on any initial interval $[0, x_0]$ with maximum $M_0 > 0$, yielding $|F|+|F'| \le C_0 d^{10}$ on $[b,c]$ ($d = v-b+\eta$) and (6)–(7) at $t=T$.
- **Inner continuation on $[0,c]$:** With $\sigma = 10^{-5}$, $\delta = M^{1/200}$, $\eta = M^{1/20000}$, $N = 1000$, all bootstrap exponents in (8)–(10) close strictly: on $[0,b]$, $|w| = |t+v| \ge \delta$ along $[b,T]$, $[b, b \pm iN\delta]$, and $[-b+\eta \pm iy, b \pm iy]$ ($\delta \le y \le N\delta$), improving $|m|+|Q|+|k-1| \le M^{1.9}$ via $O(M^2\delta^{-3}) = O(M^{1.985})$ and yielding $r-w = O(M^{1.88})$, $\psi-F = O(M^{2.88})$, $Q-J = O(M^{3.88})$. On $[b,c]$, $\operatorname{Re} w \ge d$, improving $|m|+|Q|+|k-1| \le d^{16}$ via $O(d^{17})$ and guaranteeing $|r(t,c)| \ge c/4$ with $p, 1/p, A, P$ uniformly bounded.
- **Outer real continuation to $t=b$ and complex continuation:** At $v=\ell$, $\psi \equiv 0$, $Q=1$, $m_t + \partial_t(1/(2r))=0$ give $m+1/(2r)=1$ and the extremal invariant $q(t,\ell) = k(t,\ell)(1-1/r(t,\ell))^2 \ge 0$. Integrated Raychaudhuri gives $q \ge 0$ everywhere, so $c/4 \le r \le 1$ on $[c,\ell]$ (since $r_t = p > 0$ and $t$ decreases from $T$ to $b$), $0 \le m \le r/2 \le 1/2$, and $\int_c^\ell r^2|\Phi_v|^2/(2k) \le 1/2$. Together with $k(t,v) \le k(T,v)$ and bounded $k_t/k$, this bounds all fields and prevents any breakdown before $t=b$. Subsequent complex paths from $t=b$ have length $O(b)$, keeping $|r| \ge c/8$ on $[c,\ell]$ and $|r| \ge \eta/2$ on $[b,\ell]$.

### §3. Gluing across the real axis and cubic kernel
- **Crossing the real axis:** Around each $x + i\delta$ ($x \in [-b+\eta, b]$), in the $\eta^4$-ball of the right ODE on $[b,\ell]$, $|r| \ge d/3$ on $[b,c]$ and $|r| \ge c/16$ on $[c,\ell]$, $|m|+|Q|+|\psi| \le C d^4$ on $[b,c]$, so $p, 1/p, A, P_{\rm right}$ are $O(1)$ and only $k_t$ loses $\eta^{-1}$, giving vector-field bound $C/\eta$ and disk radius $\eta^6 \gg (N+1)\delta$ (containing $|t-x| < \eta^7$). Any two intersecting disks share a midpoint on the upper segment $[-b+\eta, b] + i\delta$, so they glue to a single holomorphic solution $Z(t) = P_{\rm right}(t,b)$ across $[-b+\eta, b]$. ODE uniqueness along the vertical return to $b$ and along the lower paths identifies $P_{\rm left}(t,b)$ on both horizontal families with $Z(t)$, without continuing the left ODE through $r=0$.
- **Cubic approximation (11)–(12):** Using $Q = J + O(M^{3.88}) = O(M^{2-2\sigma})$ and $X = -F/w + O(M^{2.85})$ (with formal conjugate $-\overline{F}/w$ at the same complex $t$) gives $m_t = |F|^2/(2w^2) + O(M^{3.8})$, $m = \frac{1}{2}(I - |F|^2/w) + O(M^{3.8})$, and $Z(t) = K(t) + O(M^{4.7})$ along both horizontal path families.

### §4. Order-1000 forward-difference jump extraction
- Holomorphicity of $Z$ on $|t+s| < \eta^7$ ($0 \le s \le b-\eta$) and the Richardson weights $c_j = (-1)^{j-1}\binom{N}{j}$ yield $|\mathcal{D}_s K| \le C[M^{4.7} + (\delta/\eta^7)^N]$ with $(\delta/\eta^7)^N = M^{93/20} = M^{4.65}$.
- Smooth cutoff $\xi$ on $[0, b-\eta/4]$ separates the tail $O(\delta^N \eta^{-(N+4)}) = O(M^{4.9498})$ from the integration-by-parts Cauchy integral $\int_{\mathbb R} g(v)/(t+v)\, dv$ with $g(s) = H''(s)/2$ and $\|g^{(N-1)}\|_\infty \le C\eta^{-(N+2)}$. The Poisson kernel $L_N(y)$ has integral $1$, decay $O_N((1+|y|)^{-N-2})$, and vanishing moments $1 \le k \le N-2$, yielding $\|H''\|_{[0,b-\eta]} \le C M^{7/2}$ and (15): $|H(s)| \le C M^{7/2}$ on $[0, b-\eta]$.

### §5. Record-ratio contradiction
- Continuity of $R = |F|$ and (5) ensure $\max_{[0,b-\eta]} R \ge M - C\eta M^{1-\sigma} > M/2$, giving first hitting times $0 < a_0 < a_1 \le b-\eta$ of $M^{1+\gamma}$ and $M/2$ ($\gamma = 1/16$).
- At any record $s \in [a_0, a_1]$, $I(s) \ge R(s)^2/s$, $|J(v)| \le e v I(v)$, and $C M^{7/2}/(I(s)R(s)) \le C b M^{5/16} \to 0$, giving $|I F - \frac{1}{3}(R^2 F)'| \le I R / 16$.
- Rotating by $\overline{F}/R$ gives $15I/16 \le R R' \le 17I/16$ and $|R w_0| \le 3I/16$ at every record, so $R' > 0$ at every record, forcing every $s \in [a_0, a_1]$ to be a record. Then $2R^2 I' \le \frac{596}{256}I^2 < \frac{720}{256}I^2 \le 3 I R R'$, so $I^2/R^3$ is nonincreasing. Combining $I(a_1) \ge R(a_1)^2$ and $I(a_0) \le 2 R(a_0) R'(a_0)$ with (5) on $[0, a_0]$ (where $\max_{[0,a_0]}|F| = R(a_0) = M^{1+\gamma}$) yields $\frac{1}{2}M^{2+\gamma} \le 4|F'(a_0)|^2 \le C M^{2(1+\gamma)(1-\sigma)}$, contradicting $2(1+\gamma)(1-\sigma) - (2+\gamma) = 49983/800000 > 0$ as $b \downarrow 0$.

### Audit of `Coercivity.lean`
- `Coercivity.lean` (172 lines, Lean `v4.35.0` / Mathlib `v4.35.0`) formalizes the pointwise rotated polar identities (`polar_components`, `rotation`), electromagnetic error absorption (`remove_correction`), record slope bounds (`record_bounds`, `record_slope`), $I^2/R^3$ monotonicity (`ratio_antitone`), endpoint comparison (`endpoint_comparison`), first-hit record propagation (`first_hit_records`), and combined comparison (`comparison_from_records`).
- Note: Mathlib `v4.35.0` `.olean` artifacts were not pre-populated in our remote verification environment, so we executed `verify_pc90160.py --python-only`, audited all 172 lines and 9 theorem proofs of `Coercivity.lean` by inspection, and independently verified all underlying algebraic and calculus steps in `independent_check.py`.

---

## 3. Code Replay and Independent Verification Summary

All computations were executed on the remote compute server (`SHA256SUMS.txt` verified `12/12 OK` first):

1. **Author script replay (`replay_output.txt`):**
   - `python3 -B verify_pc90160.py --python-only` (exit `0`, `8.53s` wall): passed `check_fields`, `check_jump` (all 1,000 exact moment identities), and `check_scales` (`smallest jump exponent 93/20, final gap 49983/800000`), matching `outputs/verification_output.txt`.
   - `python3 -B useries_crosscheck.py` (exit `0`, `17.56s` wall): passed all Chebyshev–Lobatto fifth-order $U$-series checks (`V*=0.000, 0.125`, `n=160, 224`, observed mass/cubic orders `4.000, 5.000`, worst relative error $\le 1.55 \times 10^{-10}$) and complex-contour `DOP853` tests (`observed orders on the two paths [[5.0004, 5.0056], [5.0001, 5.0014]]`).

2. **From-scratch independent verification (`independent_check.py`, exit `0`, `55.39s`):**
   - **Symbolic double-null audit:** Re-derived the $(t,v)$ equations, $Q_t$ compatibility, $C_t$ and $C_v$ Raychaudhuri constraint propagation, $m_v/m_t/k_t/P_v$ equations, extremal endpoint invariant $m+1/(2r)=1$ and $q=k(1-1/r)^2$, Minkowski prefix $r = r_0 + aU + p_0 V$, and cubic coefficient $I F/w^3 - |F|^2 F/w^4 + i e J F/w^2$ from scratch in SymPy.
   - **Exact rationals & sharp boundary controls:** Independently verified all $N=1000$ weights/moments, rational exponent inequalities, and sharp boundary controls showing $N=750$ breaks $N(\alpha - 7\beta) > 7/2$, $\gamma=1/6$ breaks $1/2 - 3\gamma > 0$, and tolerance $1/8$ breaks $2(9^2+3^2) < 3\cdot 7\cdot 8$.
   - **Polar coercivity & non-flat negative control:** Verified worst-case ratio $2(17^2+3^2)/(3\cdot 15\cdot 16) = 149/204 < 1$ and confirmed that a non-flat linear pulse $F(v) = c v$ satisfies $I F - \frac{1}{3}(|F|^2 F)' \equiv 0$ identically, demonstrating why flatness at onset is essential.
   - **25-digit `mpmath` jump extraction:** Evaluated $\mathcal{D}_s K$ at $N=4$ on a smooth flat pulse with non-monotonic phase twist ($F(v) = e^{-0.08/v} e^{i(2v + 0.2/(v+0.05))}$), confirming convergence to $-\pi i H''(s)$ with relative error $1.432 \times 10^{-4}$ at $\delta=0.005$ and observed order $3.76$.
   - **Independent Chebyshev spectral + `DOP853` ODE check:** Confirmed $|P_{\rm left} - K| = 3.890\times 10^{-10}, 2.779\times 10^{-10}$ on upper/lower complex contours (`amp=0.002`), verified sensitivity to each of the three terms in $K$, and confirmed preservation of the extremal endpoint invariants $|m + 1/(2r) - 1| = 1.51 \times 10^{-12}$ and $|q - k(1-1/r)^2| = 1.29 \times 10^{-8}$.
