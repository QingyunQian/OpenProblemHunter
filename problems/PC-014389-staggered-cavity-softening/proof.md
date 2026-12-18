# A dark equilibrium instability at the zone corner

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
