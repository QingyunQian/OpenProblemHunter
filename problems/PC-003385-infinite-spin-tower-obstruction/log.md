# Research & Verification Log — `PC-003385`

## Literature Inspection & Formulation

1. Inspected all five primary literature sources referenced for infinite spin towers (`2412.17902`, `2506.22538`, `2606.26450`, `2607.27300`, `2610.02124`) to map the exact state of the art:
   - `2412.17902` (Berman & Geiser) and `2506.22538` (Berman, Elvang, Figueiredo) analyze infinite spin towers at 4-point level and show they sit at sharp extremal corners of positivity + 5-point hidden-zero/splitting regions.
   - `2607.27300` (Shao & Vichi) and `2610.02124` (Huang, Wan, Wang, Zhou) analyze analytic/forward reconstruction and hidden-zero boundaries for IST ansätze.
   - `2606.26450` (Calisto & Cheung) proposes an explicit non-local 4-point and 1-loop scalar completion of $A_{stu}$ with finite 1-loop self-energy $\Gamma_2$ and 1-loop quartic $\Gamma_4$, noting vacuum instability $\lambda < 0$.
2. Checked whether an overlapping pole obstruction persists across all spacetime dimensions $d \ge 3$ and arbitrary spin-$J$ degeneracy $n_J$:
   - Derived exact closed forms for the effective squared 3-point couplings $|\tilde g_J^{(d)}|_{\mathrm{eff}}^2$ in $d = 3, 4, 5, 6$ and universal large-$J$ decay $(1 + \sqrt{2})^{-1}$ across all $d \ge 3$.
   - Constructed exact rational $2 \to 3$ ($d \ge 3$, $s_{P3} = 3m^2$, $s_{45} = s_{56} = s_{46} = m^2$) and $3 \to 3$ equilateral-triangle kinematics proving the overlapping double pole sits squarely inside the physical scattering sphere $\hat n_4 \cdot \hat n_6 = z_*(s) \in (-1, 1)$ for all $s > 2m^2$ (and triggers Bernstein exponential growth $> 1$ already for $s > (2\sqrt{2}-1)m^2$).
   - Proved coupled-channel 1-loop divergence $\operatorname{Im} A_{\mathrm{1\text{-}loop}} = +\infty$, finite-coupling breakdown $J_*(c) \sim \ln(1/c)/\ln(1+\sqrt{2})$, elastic-width accumulation at $s = m^2$, and $\lambda_{\mathrm{eff}} = -c < 0$.
3. Audited the Calisto–Cheung (`2606.26450`) 1-loop completion:
   - Verified Feynman integral Eq. (14)–(15) and discontinuity Eq. (20) numerically to $< 10^{-6}$ (with smoothed pinch quadrature for $x > 1$).
   - Proved the $(x-1)^{-1/2}$ blowup originates from an unphysical $2p$ two-massive-particle cut ($\ell^2 = -(p^2-m^2) < 0$) and conflicts by $3.315 \times 10^4\times$ at $x=1.001$ with any unitary $\phi+X_J$ spin sum.
   - Scanned all 15 propagator pairs in $\Gamma_4^{\mathrm{CC}}$ at $(s,t,u)=(10,-6,-4)m^2$, uncovering zero $[0,m]$ cuts, explicit physical-sheet negative-$t$ cuts at $-t > 4m^2$, and spurious $\frac{1}{(m^2-t)^2}, \frac{1}{(m^2-u)^2}$ prefactors on $s > 4m^2$ cuts.

## Numerical Precision & Remote Verification Iterations

- **Iteration 1**: Float64 forward Legendre recurrence for $Q_J(3)$ is unstable past $J \sim 10$; replaced with exact `fractions.Fraction` recurrence in $\mathbb{Q}(\ln 2)$ evaluated at 160-digit `decimal.Decimal` precision, cross-checked against backward Miller recurrence to relative error $1.38 \times 10^{-100}$ at $J = 40$.
- **Iteration 2**: Fixed minor quadratic-identity typo in Stage 1 (`(1+sqrt(2)-2)^2 = 3-2*sqrt(2)`) and refined $d=6$ exact closed form $\frac{16\pi^2}{J+2}(Q_J(3)-3Q_{J+1}(3))$. Increased 4D quadrature grid in Stage 4 from $N=1000$ to $N=4000$ to reduce midpoint error on $J=4$ to $1.2 \times 10^{-7}$.
- **Final Remote Run** (Linux x86\_64 compute node, Python 3.12.3): `6/6 STAGES PASSED (0 FAILURES) in 2.22s`.
