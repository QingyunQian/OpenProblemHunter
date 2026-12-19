# One arrow through a closed Friedmann turning point

Use a homogeneous radiation clock $T$ and one conformal perturbation mode. I give a minisuperspace existence example with an explicit dispersive coupling. The example makes a one-sided boundary choice. It does not impose a low-entropy condition independently on both small-volume components.

## Constraint and boundary

In conformal lapse the closed radiation Friedmann constraint can be scaled to $P_T-h=0$ with $h=(p_a^2+a^2)/2$ on $a>0$: Hamilton's equations give $a''=-a$ and $a'^2+a^2=2P_T$. Here $P_T$ is the conserved radiation constant. Use a conformally rescaled spectator oscillator of frequency $\omega$ with its vacuum constant subtracted and number $N$. Introduce a number-dependent fractional shift of the geometric oscillator frequency, a dispersive interaction. In units $\hbar=1$ take
$$\widehat C=-i\partial_T-(1-\chi N)h+\omega N,\quad 0<\chi<1/4.$$
Work in the invariant $N=0,1$ sector, with Dirichlet condition at $a=0$. This is a specified effective coupling, not a claim that minimal conformal coupling generates it. At zero coupling the perturbation separates. All generators are diagonal in oscillator numbers. The geometric half-line basis is the normalized restriction of odd states $|2j+1\rangle$ of energy $2j+3/2$. Physical solutions have norm given by the geometry-mode inner product at any one $T$. Restrict to positive $P_T$ by choosing the lower index $j_0$ so $(1-\chi)(2j_0+3/2)>\omega$. The equation is first order in the radiation coordinate, second order in scale factor. The reflected half-line wave has zero boundary current. No source or independent data at maximum size are allowed.

At $T=0$ put the perturbation in $(|0\rangle+|1\rangle)/\sqrt2$ and use geometry
$$|\psi\rangle=2^{-M/2}\sum_{j=0}^M(-1)^j\sqrt{\binom Mj}|2(j+j_0)+1\rangle.$$
The conditional geometry in sector $b$ evolves by $e^{i(1-\chi b)hT}$ up to a scalar phase. These are two nearby recollapsing histories. In each,
$$\langle a^2\rangle_b=\langle h\rangle-D\cos(2(1-\chi b)T),\qquad D>0,$$
since $a^2=h+(c^2+c^{\dagger 2})/2$ for the full oscillator lowering operator $c$, and adjacent coefficients alternate. For fixed $j_0$ and large $M$, $D/\langle h\rangle\to1$: adjacent binomial amplitude ratios tend uniformly to one on $|j-M/2|<M^{2/3}$, the matrix elements divided by $M$ tend to one there, and the remaining binomial weight vanishes exponentially in $M^{1/3}$. Applying the same argument to the shifts by up to two indices in $a^4$ gives $\mathrm{Var}(a^2)/M^2\to0$. These even moments are unchanged by half-line restriction. Thus $T=0$ is a small-size boundary relative to the maximum. Use the sign of $d\langle a^2\rangle_b/dT$ to distinguish the legs away from the turns.

The mean size squared of the joint state has a maximum between $\pi/2$ and $\pi/[2(1-\chi)]$. Its derivative changes from positive to negative and is strictly decreasing between those times because both cosine factors there are negative. Use the entire interval $0<T<\pi$, with a common expanding portion before the first turn and a contracting portion after the second. There is no inversion of a scale-factor clock at the turn.

## Exact entropy

Trace out the perturbation. The two conditional geometric vectors have overlap of modulus
$$\left|2^{-M}\sum_j\binom Mj e^{2ij\chi T}\right|=|\cos(\chi T)|^M.$$
The nonzero reduced eigenvalues are $(1\pm|\cos(\chi T)|^M)/2$ by the two-vector Gram matrix. The von Neumann entropy strictly increases through both turns for $M\ge1$. The perturbation stores a partial record of the geometry, equivalently its two number components lose mutual coherence on tracing out geometry. This is dispersive decoherence of an energy packet, not a complete set of records of all classical paths. With $\chi=c_0/\sqrt M$ at fixed $c_0>0$ the turns coalesce, relative geometric separation vanishes and the limiting overlap is $\exp(-c_0^2 T^2/2)$. Entropy growth across the common turn therefore survives the semiclassical limit.

A product condition imposed instead at $T_b$ gives overlap $|\cos(\chi(T-T_b))|^M$ after choosing the geometric state there equal to its sector-zero evolution from zero. The other sector then rotates from that same packet. Entropy increases away from the imposed boundary in either direction within a half-period. Choosing $T_b$ near the far small-size end reverses the observed orientation. A symmetric two-end condition of equal reduced entropies cannot yield strict increase throughout. If the perturbation starts in a number eigenstate, or is included in the system, this entropy is constant. Tracing geometry instead gives the identical entropy by purity. These observations distinguish boundary asymmetry from a claim that recollapse itself mandates reversal. Finite clocks and spectra here allow later recoherence.

The numerical check evaluates the overlap directly from basis coefficients and locates the joint turn independently.

## Equal sizes on opposite legs

In the scaling limit above the two sectors have the same normalized size curve. For $0<T<\pi/2$, the times $T$ and $\pi-T$ give equal limiting size but overlap ratio
$$
 \frac{d(\pi-T)}{d(T)}=\exp[-c_0^2\pi(\pi-2T)/2]<1.
$$
The corresponding reduced state is more entropic on the contracting leg. At the two small-size ends the limiting entropies are zero and $H_2((1+e^{-c_0^2\pi^2/2})/2)$, where $H_2$ is binary entropy in the chosen units. The latter approaches its maximum for large $c_0$, but is not maximal for arbitrary coupling. Even if one drops the clock reading, the two distinct states cannot be represented by a single-valued entropy of size alone.

Relative to [Kiefer and Zeh](https://arxiv.org/abs/gr-qc/9402036) this realizes the asymmetric alternative. Only the $T=0$ end has product data. The branch label is supplied by monotone radiation time, including at the turning point of the size. This does not show how to match branches with size as the only clock or impose a common low-entropy condition over the entire small-size region. The direction is a property of the stated subsystem, boundary choice and nonminimal dispersive coupling.
