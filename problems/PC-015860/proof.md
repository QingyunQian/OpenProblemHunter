# Separating light emission from shelving in the boron vacancy

## An absolute slope experiment without graphene

Change the **radiative** local density of states (LDOS) with a calibrated, low-loss, tunable optical environment. Let $F$ denote the enhancement integrated against the actual emission band and dipole distribution, with the reference environment at one. Measure transient fluorescence after a short preparation pulse, with the same prepared state $p$ at each setting. In a rate model let $P$ project onto excited triplet populations, let $\gamma$ be their common radiative rate and let $R$ return those populations to ground sublevels. Allow arbitrary dark dynamics, including internal conversion, mixing, shelving and return, in $L$. Then
$$
 I_F(t)=c_F b^t\exp[(L+F\gamma(R-P))t]p
$$
where the superscript $t$ on $b$ means transpose, $b^tP=b^t$, $b^tR=0$, $b^tp>0$, and the scalar $c_F$ includes unknown efficiency. With $s_F=-\partial_t\log I_F(0^+)$,
$$
 \gamma=(s_{F_2}-s_{F_1})/(F_2-F_1).
$$
This follows by one differentiation. It holds without a single exponential or population equilibration and also holds for an ensemble with a common rate and common enhancement. A distribution of rates gives a brightness-weighted initial mean if the relative optical weights remain fixed. A field-dependent rotation of those weights invalidates the cancellation. Using the same collection channel and modifying another set of modes separates these effects.

For a finite early-time difference over $[0,h]$ the bias is bounded by $h(M_1+M_2)/(2|F_2-F_1|)$ when the second derivatives of log intensities are bounded by $M_i$. Instrument response and background must be removed before applying this formula. A third LDOS gives a linearity check. A parasitic rate that itself grows linearly with $F$ is **exactly confounded**, so the environmental loss must be separately bounded. For a 1 ns total lifetime and $\Delta F=100$, a reference $10^5$ per second gives a one-percent relative change in decay slope. A 10.1 kHz rate gives only about 0.10 percent. These are precision targets, not a claim that such broadband enhancement has been achieved. The control discriminates the [transfer inference](https://doi.org/10.1103/8nrk-cs5x) from the smaller [calculated radiative rate, p. 14](https://arxiv.org/abs/2605.04283).

## A constraint on the microscopic return mechanism

The same calculation identifies a spin-orbit-allowed return from the $A_1$ component of a Jahn–Teller split singlet, with interconversion involving $B_1$. Use the lower-branch 2.9 MHz rate in its Fig. 3, consistent with its quoted approximately 340 ns. A GHz figure in the surrounding prose cannot be used as the inverse of that lifetime. The [24 ns](https://doi.org/10.1126/sciadv.aea0109) and [15 ns](https://doi.org/10.1002/adom.71351) scales correspond to 41.7 and 66.7 million returns per second for a simple exponential.

Suppose a whole singlet manifold has arbitrary probability-conserving vibronic exchange $K$ and nonnegative triplet-return rates $r_i$. For a prepared singlet vector $z(0)$, $z'=(K-\mathrm{diag}\,r)z$. Its surviving population obeys
$$
 -(\log\mathbf1^tz)'=\sum_i r_i z_i/\sum_i z_i\le\max_i r_i .
$$
The inequality holds also for time-dependent exchange and implies the same inverse bound on the mean residence time. Thus **faster mixing alone cannot work** if 2.9 MHz bounds each bright component and all others are dark. This statement concerns actual survival. A contrast transient in one channel may decay faster through redistribution.

More sharply, if $A$ alone returns at rate $r$ and $A\to B$ and $B\to A$ rates are $u,v$, the positive decay constants solve
$$
 \lambda^2-(u+v+r)\lambda+vr=0 .
$$
The slower is at most $rv/(u+v)$ by testing the polynomial there. Equal exchange requires a bright rate of at least 83.3 or 133.3 MHz to reproduce the respective **late-time** scales. With golden-rule form $r\propto |V_{\rm SO}|^2 J_{\rm vib}$ this requires a product enhancement of at least about 29 or 46 relative to 2.9 MHz if that is the bare bright reference. Even the most favorable always-bright case requires factors 14.4 or 23.0. These factors should not be applied twice if a theoretical rate already includes a thermal population average.

To distinguish increased vibronic spectral weight from a new channel, prepare two independent mixtures and resolve both rates. If the equilibrium bright fraction $p_A=v/(u+v)$ is known independently, their sum $S$ and product $P_0$ determine the unordered pair $\{r,u+v\}$ as the roots of $x^2-Sx+P_0/p_A=0$. An initial survival slope from known bright population selects the branch. A negative discriminant rejects the one-bright-state model. This gives an independent radiative estimator and quantitative exclusions for return pathways. It leaves the absolute measurement and the multimode electronic matrix elements open.
