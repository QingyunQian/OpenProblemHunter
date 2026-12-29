# Work Log — PC-005379 (PC-5379)

## Objective
Completely classify smooth, horizonless, causally regular, finite-energy separable toric supersymmetric solitons in 5D $U(1)^3$ gauged STU supergravity with $\mathrm{ALAdS}_5$ spatial boundary $S^3$ or $L(p, q)$, and determine whether the known orthotoric and Calabi-toric constructions exhaust this class.

## Chronological Summary of Investigation and Verification

1. **Literature Audit & Primary Source Extraction**:
   - Opened and studied the primary source `2311.06124` (Lucietti–Ntokos–Ovchinnikov, JHEP 2024) and related classification/soliton papers `2412.21114`, `2111.06831`, `2307.02466`, `2105.08542`, `2208.00896`, `1510.01380`, `1402.2278`, `1108.4159`, and `hep-th/0504080`.
   - Verified the unified local BPS reduction across PT ($\Sigma=1$), CT ($\Sigma=\xi$), and OT ($\Sigma=\xi-\eta$) under the magnetic separability condition $\varepsilon^{ij}(\partial_a x_i)(\partial_a\mu_j^I) = 0 \iff \Theta_2^I = \Theta_3^I = 0$.

2. **Product-Toric (PT) Exhaustive Exclusion**:
   - Proved half-strip domains yield $S^1\times S^2$ spatial boundary ($\pi_1 = \mathbb{Z}$).
   - Solved the asymptotic quadrant master equation for power laws $F \sim C\xi^k$, finding exact roots $k \in \{0, 1, 4/3, 5/3, 2, 3\}$, and eliminated every root via exact CTC signatures ($k = 4/3, 5/3$), exact $\det(g_{\psi,\phi}) = -\frac{4}{27}(c_1-9)^2(c_1-3)^2\xi^2\eta^2 \leq 0$ ($k=2$), and exact cubic obstructions ($k=3$).

3. **Orthotoric (OT) Complete Classification**:
   - Derived the explicit closed-form 5-parameter unequal-charge OT STU local family ($F = -G + 4s\prod(\xi+q_I)$, $H_I = -g_3/4 + s(\xi+q_I)/(\xi-\eta)$, $L = 24s FG/(\xi-\eta)^3$), verifying all 3 Maxwell equations, $d(d\omega) = 0$, and smoothness across the evanescent ergosurface $\xi = \eta$.
   - Proved exact UV rigidity: $(G(\mu_\eta^I - \mu_\eta^J)'')' = 0$, $(G^2 G^{(4)})'' = 0 \implies G$ strictly cubic, minimal log/Laurent obstruction ($f_L = f_{12} = f_{11} = f_{-1} = 0$, including the special ratio $3 c_3 + 2 f_3 = 0$), and 3-charge STU log factorization $B_1 B_2 B_3 = 0$.
   - Proved an exact algebraic no-go ruling out all cohomogeneity-2 ($B \neq 0$) OT bolts on both Delzant branches (`Sign-` and `Sign+`) via $F'(\xi_0)(4+B) = -|1-\xi_0^2|(4+B)^2 < 0$, leaving only $B = 0$ (the known 1/2-BPS Durgut–Kunduri `2111.06831` family).

4. **Calabi-Toric (CT) Global Rigidity & Discovery of Four New Soliton Families**:
   - Proved $G(\eta) = c(1-\eta^2)$ globally for all smooth CT bolts and NUTs, excluding all $L(p, q)$ with $q \not\equiv \pm 1 \pmod p$.
   - Discovered **New Family I**: continuous 2-parameter non-ambipolar ($a_0 < 0, x > 0, f > 0$) 1/4-BPS CT STU bolts for $p = 1$ (round $S^3$, globally $\mathrm{AdS}_5$, $\Phi_R = -1/2$) and $p = 2$ ($L(2, 1)$, $\Phi_R = 0$).
   - Discovered **New Family II**: continuous 2-parameter ambipolar ($p = -p_{\rm eff} \leq -1, x < 0, a_0 > 0$) 1/4-BPS CT STU bolts with a smooth evanescent ergosurface at $u = r^2 = 0$ for all $p_{\rm eff} \geq 1$ (including $p_{\rm eff} = 1$ round $S^3$, $\Phi_R = -3/2$), plus a new closed-form minimal ($X^I = 1$) ambipolar family for all $p_{\rm eff} \geq 25$ (exact integer benchmark at $p_{\rm eff} = 25$: $x = -135, q = 162, a_0 = 32670, a_1 = 352, y = -13365$).
   - Corrected the sign typo in `2307.02466` eq. (2.62) and the charge formula typo in `2307.02466` eq. (2.57), proving symbolically $M_{\rm AD} = 2 J + Q_1 + Q_2 + Q_3$.
   - Discovered **New Families III & IV**: exact UV/IR Frobenius matching (5 IR bolt parameters vs 3 UV boundary sources; 3 IR NUT parameters vs 3 UV boundary sources) and high-precision ODE shooting constructing non-polynomial squashed-boundary bolts in minimal ($p \geq 1$, including 2 distinct bolts at identical squashed $S^3_v$ data for $v^2 \in (0, 0.0228]$) and 3-charge STU ($p = 1, 2, 3$), plus 3-parameter unequal-charge STU squashed NUTs.

5. **Independent End-to-End Verification**:
   - Consolidated every symbolic proof, 45-digit raw 5D STU Einstein–Maxwell–CS–scalar EOM check ($< 10^{-16}$ residuals), bolt regularity check, causality check, and non-polynomial ODE shooting check into `verify_all.py`, executed cleanly with all assertions passing (`verification_output.txt`).
