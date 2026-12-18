# A dark equilibrium instability at the zone corner

**Claim (`model-level partial result for the ideal $C_g = 0$ circuit`):** All thermodynamic-limit ordering claims below apply strictly to the **ideal zero-stray-capacitance ($C_g = 0$) lumped series circuit**; as shown in `## Stray node-to-ground capacitance ($C_g > 0$) and finite-$N$ crossover criterion`, any fixed $C_g > 0$ makes the large-$N$ limit a 1D short-range Ising chain with no finite-temperature order. In addition, three modeling boundaries relative to PC-14389 should be noted explicitly: (1) the static threshold $J = g^2/(k + 1/C)$ is fixed purely by series capacitances ($C, k, q$) and does **not** involve the inductance $\ell$ or resonator frequency $\sqrt{K/\ell}$; (2) the large wavevector $Q = (\pi/a, \pi/a)$ enters from the alternating differential gate polarity $\epsilon_j = (-1)^{j_x+j_y}$; and (3) the zero-crossing soft mode is an **overdamped (real) relaxation pole** governed by heat-bath relaxation $\Gamma$ rather than a softening charge-ordering vibrational mode.

**Platform.** Use a square artificial solid of insulating double dots with one excess electron per cell. The two charge positions differ by a fixed vector $b$ inside a cell of pitch $a$. Work in the incoherent two-position regime with tunnel relaxation and negligible coherent splitting. Let $s_j=\pm1$ be the position. Differential gates have alternating polarity $\epsilon_j=(-1)^{j_x+j_y}$. Thus a single electric circuit coordinate couples to $S=\sum\epsilon_j s_j$ at $Q=(\pi/a,\pi/a)$. In particular the actual density Fourier amplitude per cell is proportional to $i\sin(Q\cdot b/2)S/N$, taking an even array and equal orbital form factors. Choose $b=(a/2,0)$. The order is a charge modulation, not just a uniform polarization.

## An explicit passive circuit limit

Take identical differential capacitor cells of capacitance $C$ with induced offset charge $q\epsilon_j s_j$ and shielded intercell fringe fields. Connect them in series with neutral floating intermediate nodes, so the free plate charge $x$ is common. Close the resonator through an inductance $N\ell$ and an additional series capacitance $1/(N k)$ with $k>0$. The inverse total extra capacitance can equivalently be divided among $N$ equal passive elements. In the lumped, single-loop approximation the energy is
$$
H=\frac{p_x^2}{2N\ell}+\frac{Nkx^2}{2}
+\sum_j\frac{(x-q\epsilon_j s_j)^2}{2C}.
$$
The square follows by integrating the voltage with respect to free charge, including its offset self-energy. There is no prescribed optical drive. This is a model of a structured near-field resonator with longitudinal screening. Its ideal series constraint and suppression of parasitic branches are assumptions. The large-array limit below is that of this circuit model. At finite size require the interconnect transit time short compared with the mode period. For example a submillimeter array of submicron cells with a microwave lumped resonator allows both this hierarchy and $|Q|\gg\omega/c$. This is not a uniform transverse vector potential model.

Set $K=k+1/C$, $g=q/C$. The bare mode frequency is $\sqrt{K/\ell}$. Changing the series loading changes the coupling normalized to the restoring stiffness. Integrating over $x,p_x$ gives exactly
$$
H_{\rm eff}=\text{constant}-\frac{J}{2N}S^2,\qquad J=g^2/K .
$$
The self-energy is constant here because each cell has two opposite dipoles of fixed magnitude. Replacing all the individual capacitor squares by a square of the average dipole would change this circuit.

## Equilibrium and softening

Write $T$ in energy units. The binomial multiplicity at $m=S/N$ gives the limiting free energy per cell up to an additive constant
$$
f(m)=-J m^2/2+T\sum_{\pm}\frac{1\pm m}{2}\log\frac{1\pm m}{2}.
$$
The minimizer is zero for $J\le T$ and two symmetry-related values $\pm m_*$ for $J>T$, where $m_*=\tanh(Jm_*/T)$. This follows by strict increase of $\operatorname{artanh}(m)/m$ for positive $m$. In particular $\langle S^2\rangle/N^2\to m_*^2$ on the ordered side, with nonzero one-point order in a vanishing staggered seed taken after the thermodynamic limit.

Use heat-bath flips at attempt rate $\Gamma$ conditional on $x$, and oscillator damping $N\zeta$ with Langevin force of covariance $2N\zeta T\delta(t-t')$. Both preserve the same Gibbs density. The deterministic macroscopic equations are
$$
\dot m=\Gamma[\tanh(gx/T)-m],\qquad
\ell\ddot x+\zeta\dot x+Kx=gm .
$$
The spin jumps have size $2/N$ with total rate at most $N\Gamma$ and the divided oscillator force is of order $N^{-1/2}$, giving these equations by the martingale variance bound and Gronwall on finite times. At the symmetric state the coupled charge mode satisfies
$$
(s+\Gamma)(\ell s^2+\zeta s+K)-\Gamma g^2/T=0 .
$$
For positive damping the cubic is stable for $J<T$ by Routh–Hurwitz. At equality one pole crosses zero with
$s=-\Gamma(K-g^2/T)/(K+\Gamma\zeta)+O((K-g^2/T)^2)$.
Above threshold a positive root exists. Its eigenvector has nonzero charge component. At the ordered saddles replace $g^2/T$ by $g^2(1-m_*^2)/T$, restoring stability. This is softening of a relaxation pole with a static divergence, including the oscillator dynamics.

## Heating margin and finite check

Use units $q=C=1$ and $T=1/2$. Changing $k$ from 2 to $1/2$ changes $J$ from $1/3$ to $2/3$. Even a common bath drift of $0.05$ in either direction leaves the first disordered and the second ordered. Radiative ports must be thermally terminated at the same temperature, with their damping and fluctuation terms included in $\zeta$. Detailed balance then implies no net heating power from the ports. Use quasi-static changes followed by equilibration with no driven readout, or extrapolate a weak probe to zero. The margin bounds changes in common temperature, not arbitrary nonequilibrium noise. The check brackets finite-size structure factors by a direct sum and verifies the cubic signs. Finite arrays exhibit symmetric fluctuations and do not by themselves establish spontaneous symmetry breaking.

## Stray node-to-ground capacitance ($C_g > 0$) and finite-$N$ crossover criterion

On a realistic series chain of $N$ differential cells, each floating intermediate node $j \in \{1, \dots, N-1\}$ carries a stray shunt capacitance $C_g > 0$ to ground (and inter-cell stray capacitance shunting adjacent nodes produces the same screening). Writing $V_j$ for node potentials on an open loop with series capacitance $k/N$ omitted for clarity (or closed via $C_{\mathrm{end}} = 1/(Nk)$), Kirchhoff current balance gives the discrete screened Poisson ladder
$$
C(2V_j - V_{j-1} - V_{j+1}) + C_g V_j = q(\epsilon_j s_j - \epsilon_{j+1} s_{j+1}).
$$
Its homogeneous fundamental solution decays exponentially with screening length
$$
\xi_g = \bigl[\operatorname{arccosh}\!\bigl(1 + C_g/(2C)\bigr)\bigr]^{-1} \approx \sqrt{\frac{C}{C_g}} \qquad (C_g \ll C).
$$
Consequently, in the $N \to \infty$ thermodynamic limit at **any fixed $C_g > 0$**, the shared electrostatic interaction decays exponentially as $\exp(-|j - l|/\xi_g)$ over roughly $\xi_g \approx \sqrt{C/C_g}$ cells, reducing the model to a **1D short-range Ising chain with no finite-temperature phase transition**.

A sharp mean-field-like ordering **crossover** can therefore survive only as a **finite-$N$** regime satisfying
$$
N \ll \xi_g \approx \sqrt{\frac{C}{C_g}} \quad\Longleftrightarrow\quad \frac{N^2 C_g}{C} \ll 1, \qquad J_{\mathrm{eff}}(N) > T,
$$
where $J_{\mathrm{eff}}(N) = R_N(C_g/C)\,J$ is the effective uniform-mode ($S = \pm N$) capacitive coupling retained after ground shunting. Exact tridiagonal ladder inversion in `check.py` (with $q=C=1$, $k=1/2$, $C_g/C = 10^{-4}$, giving $\xi_g = 100.00$ cells) yields uniform-mode coupling retention `R_20 = 0.995912` ($99.59\%$, where $N^2 C_g/C = 0.04$) vs. `R_200 = 0.738070` ($73.81\%$, where $N^2 C_g/C = 4.0$), quantitatively illustrating the onset of stray-capacitance screening once $N \gtrsim \xi_g$. Realistically, with $C \sim 100\text{ fF}$–$1\text{ pF}$ and stray node capacitance $C_g \sim 10$–$100\text{ aF}$ ($C_g/C \sim 10^{-5}$–$10^{-3}$), the mean-field crossover is restricted to finite arrays ($N \lesssim 30$–$300$) and disappears once $N \gtrsim \sqrt{C/C_g}$.
