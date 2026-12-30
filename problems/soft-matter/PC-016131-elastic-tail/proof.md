# When three-dimensional elastic kicks suppress the slow loss tail

**Partial result.** The inverse-cube kernel alone does not decide sufficiency. At A = 15 and B = 21 in the first-shell model, reducing the source gap from 16 to 0.1 changes the no-reset spectral weight below 0.1 from zero to 0.5430. Suppression of the tail is conditional on fast sources. No source statistics or amplitude are inferred for a particular liquid.

## Observable and model

Measure time in units of the independently determined $\tau_\alpha$, energy in $k_BT$, and angular frequency in $1/\tau_\alpha$. Look at the normalized stress autocorrelation of the high-barrier population and the associated linear-response loss. A concrete slow-tail test is the spectral weight at rates $\le a=0.1$ and the log-frequency area of loss below $a$. The estimates below also apply with a general cutoff.

Use a cubic lattice of independent reversible local elastic sources. At each nonzero lattice vector $r$ out to any cubic shell $R\ge1$, a symmetric two-state inclusion $\sigma_r$ changes sign at rate $\lambda/2$. A rearrangement changes the local barrier at the probe through the signed field
$$
 S=A\sum_{r} c_r\sigma_r,\qquad
 c_r=\frac{3r_z^2-|r|^2}{2|r|^5}.
$$
This is a quadrupolar component with the prescribed $r^{-3}$ magnitude and a unit nearest axial coefficient. The amplitude includes the probe's activation volume. A probe of intrinsic barrier $B$ redraws its zero-mean unit-variance local stress independently at rate
$$
 k(S)=\nu\exp[-(B-S)_+].
$$
Equivalently a two-valued probe flips at half this rate. The instantaneous rate saturates at the attempt frequency. All transitions satisfy detailed balance for the independent symmetric equilibrium law. Neighboring events influence probe relaxation exclusively through $S$. No collective reset or change in the intrinsic barrier is imposed at the structural time.

Use $\lambda=16,\ \nu=e^{12}$, and e.g. a uniform distribution of probe barriers on $[18,24]$. Without modulation their rates are $e^{-6}$ to $e^{-12}$. The probes can have a nonvanishing share of the stress variance without being a spanning network. For clarity the independently set percolation clock can be implemented explicitly. On a cubic backbone take independent local renewal clocks of rate $-\log p_c$, with $p_c$ the site-percolation threshold. The fraction not yet renewed is $p_c^t$, crossing threshold at time 1. Attach a finite number of probe or fast source degrees of freedom per cell as leaves in the *connectivity* graph, so they cannot change existence of an infinite cluster. The elastic coupling itself runs across cells as above. Thus the same loss of connectivity is compatible with both examples. This is an idealized separation of fast elastic sources, backbone and high-barrier sites. No numerical value for $p_c$ or independent-percolation model of a real liquid is required.

## Two bounds on the complete spectrum

Write $L$ for the source generator and $H=-L+k$ on equilibrium functions, with $k$ a multiplication operator. Conditional on the source path the stress correlation is the probability of no probe renewal. Its backward equation gives
$$
 C_B(t)=\langle1,e^{-Ht}1\rangle=\int e^{-st}\,d\mu_B(s)
$$
for a probability spectral measure. The response with relaxation kernel $-C_B'$ has loss and low-frequency area
$$
 \chi_B''(\omega)=\int\frac{\omega s}{s^2+\omega^2}d\mu_B(s),\qquad
 I_B(a)=\int_0^a\chi_B''(\omega)d\log\omega
 =\int\arctan(a/s)d\mu_B(s).
$$
The full area is $\pi/2$. Independent mean-zero probe labels have zero cross-correlation even when sharing sources, so averaging these formulas with stress-variance weights gives the population result.

**Weak coupling.** The spectral mean is $\langle1,H1\rangle=\mathbb E k$. By independence, $\cosh t\le e^{t^2/2}$ and the bound on $k$,
$$
 \mathbb E k\le \nu\exp[-B+(A^2/2)\sum c_r^2].
$$
Shell $m$ has $24m^2+2$ sites of radius at least $m$. Thus $\sum c_r^2\le24(1+1/3)+2(1+1/5)$ by the integral test. For $A=0.25$ and every $B$ above, $\mathbb E k\le0.007263$ (rounded up). Markov's inequality gives
$$
 \mu_B([0,a])\ge1-\mathbb E k/a,\qquad
 I_B(a)\ge(\pi/4)(1-\mathbb E k/a).
$$
More than 92.7% of the weight is slow and the area is at least 0.728. Adding more distant sources cannot rescue this example. The squared field contributions are summable despite the marginal power in the absolute sum. This conclusion uses uncorrelated signs. Coherent sources require their actual exponential moment.

**Strong coupling.** More generally suppose $-L$ has equilibrium gap $\lambda$, and $k\ge h$ on an event $D$ of probability $p$. Then
$$
 H\ \ge\ \lambda(I- |1\rangle\langle1|)+h\mathbf1_D
 \ \ge\ \eta I,\qquad
 \eta=\frac{\lambda+h-\sqrt{(\lambda+h)^2-4\lambda hp}}2 .
$$
Indeed the first bound is the Poincaré inequality. In the two-dimensional space constant on each of $D,D^c$ the comparison operator has trace $\lambda+h$ and determinant $\lambda hp$. On its orthogonal complement it is at least $\lambda$. The trivial full-event case also obeys the bound. Independent sign flips have gap $\lambda$ by expanding in products of spins.

For $A=15$, require the positive sign at one nearest axial source and nonnegative contribution from the rest. Independence and symmetry give $p\ge1/4$. On this event $S\ge15$, hence $h=e^3$ works uniformly over the whole high-barrier range. The bound gives $\eta>2.38$. Consequently there is **zero** high-barrier spectral weight below $0.1$ and $I_B(0.1)<0.042$, the remaining area arising from ordinary low-frequency wings. Frequent access to sufficiently favorable stress configurations suffices without breakup-induced decorrelation. The unchanged intrinsic barriers can still be arbitrarily slow compared with the observed cutoff in similar examples if the amplitude is increased along with the barrier excess.

## Comparison and application

For an independent collective stress reset at rate $r_0$, correlations acquire a factor $\exp(-r_0t)$, shifting every spectral rate upward by $r_0$. With $r_0=4$ the slow weight vanishes even in the weak case. This is one possible missing process there. The evidence cannot identify it uniquely.

As an independent check, diagonalize the symmetrized generator for the first cubic shell. The 18 nonzero couplings have four groups of identical coefficients of sizes $2,4,8,4$. Recording the number of positive spins per group gives 675 states and preserves the spectral measure of the constant vector exactly. For $B=21$ the low-frequency areas are

| Elastic amplitude | No collective reset | Reset rate 4 |
|---:|---:|---:|
| 0 | 1.56956 | 0.02499 |
| 0.25 | 1.56943 | 0.02499 |
| 15 | 0.00809 | 0.00538 |

The all-range inequalities address finite-size dependence. They also pass to the infinite product model by square summability of the field, convergence of the bounded Lipschitz renewal rates and the same product gap. A material test needs the barrier-conditioned stress history and probe coupling. Estimate the exponential rate moment to rule out sufficient facilitation, or a favorable-event occupancy and decorrelation gap to certify it. In between, use the measured survival functional $\mathbb E\exp[-\int_0^t k(S_u)\,du]$ and the corresponding response. Neither the decay power nor the percolation time supplies these statistics.

## Source-rate dependence

The first-shell verifier scales the independent-flip generator by $\lambda/16$ without changing the stationary sign law, amplitude or intrinsic barrier. For $A=15,B=21$, the low fraction is 0.5430 at $\lambda=0.1$ and 0.5949 at 0.01. In the frozen limit the operator is just multiplication by $k(S)$. Symmetry gives probability at least one half to $S\le0$, where $k(S)\le e^{-9}<0.1$. This also bounds the limiting slow weight from below for every amplitude. Indeed a continuous spectral cutoff equal to one on $[0,e^{-9}]$ and zero at and above 0.1 has convergent expectation by finite-dimensional continuity. The fixed fast-flip assumption therefore matters even without changing the spatial law.
