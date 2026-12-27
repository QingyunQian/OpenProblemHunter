# PC-15044 · Exact energy shells with fixed higher-enstrophy histograms and arbitrarily long weak shadowing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The one-orbit recurrence question remains open. We show that neither the *entire* collection of transport invariants nor the duration of any bounded observation window, however long, rules out weak approach at a fixed positive enstrophy gap. There is an exact characterization of the admissible histograms at equality in the necessary gap bound.

Let $a_i$ be the increasing essential vorticity values of the prescribed equilibrium, $A_i=\{\omega_*=a_i\}$ and $m_i=|A_i|>0$. Choose $\delta<\varepsilon$ less than one quarter the minimum gap and small enough for the isolation neighborhood. Prescribe **any** probability laws $\nu_i$ on $[-\delta,\delta]$ with mean zero and
$D=\sum_i m_i\int r^2\,d\nu_i(r)>0$.

For every $T<\infty$ and every weak-* neighborhood $U$ of $\omega_*$ there is an unsteady Yudovich solution with

1. the same energy and both boundary circulations as the equilibrium,
2. initial vorticity $\omega_*+\eta$ with law $\nu_i$ for $\eta$ on each $A_i$ under normalized area,
3. enstrophy gap exactly $D=\|\eta\|_2^2$,
4. $\omega(t)\in U$ throughout $[-T,T]$.

Hence one can prescribe a *single* perturbed histogram, let $T$ diverge and shrink the weak neighborhoods to a point. Even the two-point perturbations $\pm\delta$ in equal fractions suffice, with gap $|\Omega|\delta^2$. Conversely, if a single datum with $|\eta|\le\delta$ satisfies equality in the gap bound and has the proposed weak return, then its phase laws must be centered. At those return times, the indicators of the transported original phases must return **strongly** in $L^1$.

## Necessity at equality

Write $m_i b_i=\int_{A_i}\eta$. Stokes' theorem and fixed circulations give $\sum_i m_i b_i=0$. Weak-* return and transport imply for each real $c$
$$
 \int(\omega_*-c)_+\le\int(\omega_*+\eta-c)_+ ,
$$
by weak lower semicontinuity (take the supremum over multipliers between zero and one). Put $c$ at successive gap midpoints. This yields $B_j=\sum_{i>j}m_i b_i\ge0$. Equality of the gap to $\|\eta\|_2^2$ implies
$$
 0=\int\omega_*\eta=\sum_j(a_{j+1}-a_j)B_j .
$$
Thus all $B_j=0$ and all $b_i=0$. Moreover along the returning sequence the weak-* limits of $(\omega(t)-c)_+$ must dominate $(\omega_*-c)_+$ pointwise by the two affine lower bounds and have equal integrals. They coincide. On the lower original phases the integral of this positive part therefore tends to zero. Any transported upper-phase point there contributes at least half the gap minus $\delta$. The area of the intrusion tends to zero. Equality of the original and transported upper-phase areas gives convergence of the upper-set indicators in $L^1$, and subtraction gives each individual phase. This separates the required within-phase cancellation from the forbidden permanent mixing between phases at equality.

## Exact energy adjustment while retaining the histogram

For mean-zero $g$ let $Vg=\nabla^\perp h$ be the perturbation of zero circulation on both components with $\Delta h=g$ and constant boundary traces. Explicitly solve the zero Dirichlet problem and add a multiple of the harmonic function with traces $1,0$ to kill the first flux. Its first flux is nonzero by Green's identity with itself. The other flux then vanishes by zero mean. The solution is unique up to an additive constant by the same identity. Dirichlet elliptic estimates and the harmonic correction make $V$ compact from $L^2$ to $L^2$ by the $H^1$ bound on velocities (the flux of the zero Dirichlet solution also equals the integral of $g$ against the harmonic function). The energy difference is
$$
 \mathcal E(g)=-\int\psi_*g+\tfrac12\|Vg\|_2^2 , \tag{1}
$$
since $\psi_*$ is constant on each boundary and the fluxes vanish. This functional is weakly continuous on bounded sets.

Take one phase $A_i$ with variance $\sigma^2>0$. There is a bounded function $b$ supported on it, of integral zero, with $I=\int \psi_* b>0$. Take the centered restriction of $\psi_*$, which cannot be constant on positive area because it has no critical points. For small $\alpha>0$ consider two local perturbation laws on this phase,
$$
 d\nu_{x,\pm}(r)=(1\pm\alpha b(x)r)\,d\nu_i(r).
$$
They are probabilities because of centering, are nonnegative for sufficiently small $\alpha$, and each integrates to the prescribed phase law. On other phases take $\nu_j$ unchanged. Their barycenters are $g_\pm=\pm\alpha\sigma^2 b$. By (1), $\mathcal E(g_+)<0<\mathcal E(g_-)$ for sufficiently small $\alpha$.

It remains essential to attain **zero energy difference exactly**, using functions with exactly the prescribed histogram. Partition each $A_j$ into intersections with a fine square grid, ignoring null cells. On a cell $C$ average the two local laws over $x$ to obtain probabilities $\nu_{C,\pm}$. For $0\le r_0\le1$ mix the cell probabilities with weights $1-r_0,r_0$. Realize that mixture by its quantile evaluated on a fixed uniform random variable on $C$ (for instance the cumulative distribution of its first coordinate, which has no atoms under area). This gives deterministic fields $\eta_{r_0}$ with **exact** prescribed laws on whole phases. The path is continuous in $L^2$ since bounded quantiles converge a.e. under weak convergence of probabilities. Indeed at a continuity point of the limiting quantile, upper and lower quantile bounds follow by testing the distribution functions just above and below its value.

As the grid is refined the endpoints tend weakly to $g_\pm$, and uniformly in $r_0$ the test integrals differ from those against $(1-r_0)g_++r_0 g_-$ by $o(1)$. For continuous tests the error is bounded by twice $\delta|\Omega|$ times the modulus of continuity at the cell diameter, by equality of cell means. Approximation in $L^1$ treats all weak-* tests. First let $\alpha$ tend to zero through a sequence and for each $\alpha$ take a grid fine enough to retain both strict signs and with mesh at most $\alpha$. Continuity in $r_0$ now gives $\eta_n$ of exactly zero energy difference, weak-* converging to zero with fixed phase laws. The resulting velocities are $u_*+V\eta_n$. Since the vorticities are close, isolation would force a steady one to be a multiple. Equal energy forces multiplier $\pm1$ and the strictly larger enstrophy excludes both.

## Passage to arbitrarily long finite windows

For clarity the compactness argument uses only finite-time uniqueness, as given in the question. On every fixed time window the solutions have a common vorticity bound and fixed circulations. By the elliptic representation above they have uniformly bounded velocities in $H^1$. The scalar test integrals against smooth compactly supported functions are equi-Lipschitz in time since their derivatives are $\int \omega u\cdot\nabla\phi$. Density in $L^1$ and a diagonal subsequence yield uniform-in-time weak-* convergence on the window. The velocity convergence is strong in $L^2$ uniformly by compactness of $V$ (otherwise take a subsequence of offending times converging within the window). This passes the products in the vorticity formulation to the limit, with boundary tangency and prescribed circulations supplied by the reconstruction. Equivalently one can use the weak velocity formulation against smooth divergence-free tangent fields, since velocity products converge in $L^1$. The limit is the unique Yudovich solution from $u_*$, hence the equilibrium. Every subsequence gives that limit, proving the claim for the full sequence and therefore for each chosen window.

The data depend on the window. Compactness of this construction sends the data themselves to the equilibrium in weak topology, where the positive enstrophy gap is lost. It cannot by itself supply one recurrent orbit.
