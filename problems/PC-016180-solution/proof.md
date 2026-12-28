# Exact finite-size advantage windows and eventual failure of a Laughlin restart protocol

The pooled version requires a peak single-orbital pump coefficient (2N−1)Γ. See the exact comparison below for the full positive loss interval at each tested size and the large-system obstruction.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9184#issuecomment-8106491765) identified the large-system obstruction and requested the size-dependent comparison.

I use number monitoring to keep the usual fast single-loss repair, but change what happens when there is **another loss before that repair**. At that point I empty the system and reload it along a sequence of unique angular momentum states. A failed reload is detected and retried. This gives an exactly solvable feedback model with all failures and reload time charged against the steady-state performance. It is appropriate to a finite photonic simulator where preparing the unique target again is acceptable. It would destroy a quantum message encoded in a degenerate ground space.

## Operating assumptions

Take target photon number $`N\ge3`$, flux $`2N-2`$ and $`M=2N-1`$ lowest-level orbitals. Use the reference contact interaction, uniform loss $`\kappa`$ and the same energy filtering of a one-photon pump onto zero interaction energy. Write $`P`$ for the zero-mode projector, including all allowed particle numbers, and $`a_k`$ for orbital annihilators indexed by $`k=0,\ldots,M-1`$ in increasing magnetic quantum number. Loss preserves the zero-mode condition. The usual pump has jumps $`\sqrt{\Gamma}\,P a_k^\dagger P`$ in an orthonormal orbital basis. Equally weighted local injection gives this dissipator by completeness. Assume no dispersion, dephasing or additional Hamiltonian within the zero modes.

The added hardware consists of number readout, a tunable output coupler for emptying, and an addressable pump. Number can be monitored by a dispersive ancilla coupled to total number, or by counting all loss and heralded pump jumps starting from vacuum. A measurement of total number alone causes no decoherence within a fixed-number sector. The basic version uses at most the original rate coefficient per pump orbital. A second version uses an orbital sorter in the loss ports and can switch the original **total** rate coefficient $`M\Gamma`$ to a selected pump mode. I distinguish these two resources below. The ideal calculation assumes reliable readout and negligible switching latency.

## Why one loss can be different from two

Let $`|F\rangle`$ be the unique Laughlin state. Its one-particle density matrix is $`\nu I_M`$ with $`\nu=N/M`$ by rotational invariance. The $`M`$ normalized states $`|b_k\rangle=a_k|F\rangle/\sqrt{\nu}`$ are orthogonal. In the sector with one photon missing the reference pump has total rate operator

```math
\Gamma\sum_k a_k|F\rangle\langle F|a_k^\dagger
 =\Gamma\nu\sum_k|b_k\rangle\langle b_k| .
```

This is the bright subspace identified in the original analysis. A first loss lies entirely there, regardless of its unraveling. Until the next jump the effective decay operator is scalar on this subspace. The refill time competes with a further loss at $`(N-1)\kappa`$. If the next jump is a pump, the state is exactly $`F`$. If it is a loss, the system can now enter a path returning to the one-deficit sector in a dark state. My controller intercepts every such path. After detecting the second deficit, turn off injection and open the dump ports at additional rate $`\Gamma`$ per photon until the count reaches zero. These extra losses and the associated deficit are included in the calculation.

With orbital-resolved first-click detection the actual bright state $`b_k`$ is known. The second version pumps only orbital $`k`$ with coefficient $`M\Gamma`$ in this situation. Its desired rate becomes $`N\Gamma`$. In both protocols turn the pump off at full occupancy.

## Reloading without a many-body state selector

Use stereographic polynomial coordinates with the common one-body metric factors understood. The orbital of index $`k`$ has polynomial $`\sqrt{\binom{M-1}{k}}z^k`$. At particle number $`j`$ the unique maximal-total-$`L_z`$ zero mode is

```math
H_j=\prod_{i=1}^j z_i^{2(N-j)}\prod_{i<l}(z_i-z_l)^2,\qquad |h_j\rangle=H_j/\sqrt{Z_j}.
```

Indeed every bosonic contact zero mode is divisible by the squared Vandermonde. Its remaining symmetric polynomial can have degree at most $`2(N-j)`$ in each coordinate. Maximum total degree forces the displayed monomial. The sequence begins at vacuum and ends at the target.

In $`h_{j-1}`$ turn on only the injection mode $`k_j=2(N-j)`$. The total degree after adding that orbital equals the maximum degree for $`j`$, so the filtered jump can only reach $`h_j`$. The extremal coefficient in the new coordinate is exactly $`H_{j-1}`$, which proves a nonzero matrix element. The no-jump operator preserves $`L_z`$ and is scalar on the unique starting state. The transition weight is

```math
w_j=\left|\langle h_j|a_{k_j}^\dagger|h_{j-1}\rangle\right|^2
 =\frac{jZ_{j-1}}{\binom{2N-2}{k_j}Z_j}.
```

Here the product measure gives squared monomial norm $`1/\binom{2N-2}{k}`$ in each coordinate, and $`Z_0=1`$. The last weight is $`\nu`$. If any loss occurs during this sequence, turn off the pump, dump the remainder and restart. This protocol needs no resolution of different eigenvectors within a degenerate quasihole manifold.

[The checker](check.py) computes $`Z_j`$ by expanding the two Vandermonde determinants. Fix the first permutation in increasing order and group the second permutations $`\sigma`$ by sorted exponents $`i+\sigma(i)`$ for $`0\le i<j`$. If their signed sum is $`s`$ and the exponent multiplicities are $`m_k`$, permutation symmetry gives a contribution $`j!s^2\prod m_k!`$ before the shifted monomial norm factors. This includes all orderings of the first permutation. Integer and rational arithmetic precede the rate calculation. For $`N=8`$ the weights are

```math
1,\ .51852,\ .40057,\ .35488,\ .33884,\ .34545,\ .38452,\ .53333 .
```


## Stationary calculation

Use time units $`1/\Gamma`$, $`r=\kappa/\Gamma`$ and $`b=1`$ or $`M`$ for the two pump budgets. The following rates give the entire Markov chain. $`D_j`$ denotes a dumping state with $`j`$ photons, $`P_j`$ the reloading state $`h_j`$, $`D_0=P_0`$, and $`P_N=F`$.

| from | destination and rate | alternative destination and rate |
|---|---|---|
|$`F`$|first-loss bright state $`B`$, $`Nr`$| |
|$`B`$|$`F`$, $`b\nu`$|$`D_{N-2}`$, $`(N-1)r`$|
|$`D_j`$|$`D_{j-1}`$, $`j(1+r)`$| |
|$`P_j`$|$`P_{j+1}`$, $`b w_{j+1}`$|$`D_{j-1}`$, $`jr`$ if $`j>0`$|

The reduction uses the exact jump and survival rates above, including the state independence of total uniform loss at fixed number. All states communicate for positive rates. Solve $`\pi Q=0`$ with unit normalization and compute $`\delta=\sum_i\pi_i(N-n_i)/N`$. In particular all sectors that can contain stranded holes after a second loss are intercepted. The entire time spent dumping or loading is $`O_N(r^2)`$ because entry from $`B`$ requires two losses in succession and recovery time in pump units stays bounded at fixed $`N`$. This yields

```math
\delta_{\rm controlled}=\frac{r}{b\nu}+O_N(r^2).
```

The reference stationary zero-mode density matrix has weight proportional to $`r^{N-j}`$ per state, by detailed balance of adjoint jumps. The dimension at $`j`$ is $`\binom{2N-j}{j}`$ by the symmetric-polynomial count above. Consequently

```math
\delta_{\rm ref}
 =\frac{\sum_{i=0}^N i\binom{N+i}{N-i}r^i}
 {N\sum_{i=0}^N\binom{N+i}{N-i}r^i}
 =\frac{N+1}{2}r+O_N(r^2).
```

The leading ratio is $`2(2N-1)/(bN(N+1))`$. Thus even with the original per-mode cap the leading deficit decreases for each $`N\ge3`$. This comparison is at fixed size and does not insert the large-system square-root law outside its regime.

## Finite examples and costs

At $`r=.001`$ the stationary **fractional photon deficits** and the mean numbers of injected photons per unit time relative to the reference are

|$`N`$|reference|per-mode cap|relative injection|pooled cap|relative injection|
|---:|---:|---:|---:|---:|---:|
|4|.002483|.001830|1.011|.0002542|1.004|
|6|.003451|.002237|1.038|.0001764|1.007|
|8|.004394|.003051|1.082|.0001412|1.010|

The stricter eight-photon example therefore lowers the deficit by about 31% at about 8% extra actual injection, without increasing any pump coefficient. The pooled version lowers it by about a factor of 31 at about 1% extra injection, at the cost of higher peak coupling to a selected orbital and orbital-resolved loss monitoring. The injected rate equals $`\kappa\langle n\rangle`$ plus the controlled dump rate, a balance checked independently. For $`N=8`$ the fractions of time spent dumping or loading are .002235 and .00002584 respectively. At $`r=.01`$ the per-mode version becomes worse than the reference (.1356 versus .0365), while the pooled version gives .00289. This is a finite-device recovery scheme. Its favorable asymptotics need not be uniform in size.

## Exact comparison and loss of the advantage at fixed r

In a stationary flow scaled to **one** second-loss event, let $q_j$ denote the flux entering loading level $P_j$ and set $q_N=1$ for the flux completing a reload. Write $p_j$ for time at $P_j$, $f,h$ for times at $F,B$, and $d_j$ for time at $D_j$. Conservation across each loading step and each dumping level gives
$$
 h=\frac1{(N-1)r},\qquad f=\frac{1+b\nu h}{Nr},\qquad
 p_j=\frac{q_{j+1}}{bw_{j+1}},\qquad q_j=q_{j+1}+jr p_j,\quad 0\le j<N,
$$
$$
 d_j=\frac{q_{j+1}}{j(1+r)},\qquad 1\le j\le N-2.
$$
Indeed a dump reaches level j after the second loss or a failed loading attempt at any level at least $j+1$. The resulting flux is $1+\sum_{k\ge j+1}krp_k=q_{j+1}$, with k through $N-1$.

Multiply all times by $N(N-1)r^2(1+r)$. Let $T$ be their sum and $L$ their sum weighted by the missing photon count. For $Z=\sum_{i=0}^N\binom{N+i}{N-i}r^i$ the exact range of strict improvement for any finite N is the polynomial inequality
$$
 (rZ')T-Z L>0 .
$$
The first positive root for each tested budget is given below. The advantage holds **exactly** between zero and that root, with one additional interval for pooled N = 3 above the second root near 11.15207446. [Rational arithmetic](ranges.py) gives the nonzero coefficient signs in ascending order and isolates the roots in [rational intervals](ranges.txt) of width below $10^{-12}$. There is a single change from positive to negative except for pooled N = 3, which has two changes and two disjoint bracketed roots. Descartes' rule and the certified signs at the endpoints exclude additional positive roots. The large-loss tail is a mathematical comparison in the projected chain only. Run the added check with Python and NumPy using python3 -B ranges.py in this folder.

|N|per mode|pooled|
|---:|---:|---:|
|3|0.01270453|1.292490|
|4|0.00810279|0.3884848|
|5|0.00533422|0.2327422|
|6|0.00370120|0.1658268|
|7|0.00268477|0.1284960|
|8|0.00201831|0.1046855|

Both budgets **eventually lose** at every fixed $r>0$. To see this, $w_j\le 1$ since two particles cannot both occupy the lowest exponent of $H_j$ (their Vandermonde factor supplies additional degree), and removal in that orbital gives the preceding state. Thus
$$
 q_j/q_0=\prod_{k<j}\frac{bw_{k+1}}{bw_{k+1}+kr}
 \le\prod_{k<j}(1+kr/(2N))^{-1}.
$$
For any fixed $0<\eta<1$ this is exponentially small in N for $j\ge\eta N$, using just the last half of the factors. Since $p_0=q_0/b$, $p_j\le q_j/(jr)$ for positive j and $d_j\le q_j/[j(1+r)]$, the fraction of time above $\eta N$ is exponentially small up to powers of N, including $f,h$ since $q_N=1$. Hence the mean filling fraction tends to zero. For the reference, the ratio of weights at photon numbers $j+1$ and $j$ is
$$
 \frac{(2N-2j)(2N-2j-1)}{r(2N-j)(j+1)} .
$$
Taking a sufficiently small constant $c>0$ depending on r makes this ratio at least two through $j\le cN$ for large N. The probability below $cN/2$ is then exponentially small, bounding the reference filling away from zero. This rules out a thermodynamic advantage at fixed loss ratio even for the pooled peak of $(2N-1)\Gamma$ in a single orbital.

## Energy selectivity and feasibility

For an implementation with a Lorentzian incoherent pump of half-width $`W`$ and smallest unwanted addition detuning $`\Delta`$, the ratio of spectral weights is at most $`(W/\Delta)^2`$. For any zero-mode state with $`j`$ photons, $`\|a_k^\dagger\psi\|^2\le j+1`$. A conservative upper bound on the instantaneous off-band rate while pumping is $`M\Gamma(N+1)(W/\Delta)^2`$ for either resource setting. This regards $`\Delta`$ as the gap to all accessible unwanted states, including other levels in a device. It assumes weak coupling and the secular rate limit, with calibrated coherent shifts. Choose $`M(N+1)\Gamma\ll W\ll\Delta`$. For example $`N=8`$, $`r=.001`$ and $`W/\Delta=10^{-4}`$ bound the off-band rate by $`1.35\times10^{-6}\Gamma`$, below .00018 of the nominal full-state loss rate. This is a bound on injection rates. Without an additional recovery mechanism for photons promoted out of band, it does not bound the infinite-time population of unwanted states. These are design requirements. The control bandwidth and gap must be adequate in the same device.

Finite latency should be small compared with the fastest relevant jumps. False counts, unresolved jumps or dephasing that strands the first pair can invalidate the chain. A practical safeguard is to reset when a single deficit survives many bright lifetimes. With perfect monitoring the probability of waiting more than $`s`$ pump-time units in $`B`$ is $`\exp[-(b\nu+(N-1)r)s]`$. Such a timeout can therefore be made rare in the ideal model. The table assumes perfect filtering and readout. It includes no claim of a demonstrated device at those specifications.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
