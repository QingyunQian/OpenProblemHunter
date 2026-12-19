# A locality bound connecting basin entropy to structural memory

There is a distinction between losing memory of a local structure encoded by the basin and losing memory through excitations within the basin. Here is a quantitative test, independent of an Adam–Gibbs law.

## Entropy per causal volume

Take a three-dimensional periodic lattice of $N$ coarse cells with bounded particle density and fixed cell convention. Suppress crystallization. At a given temperature let $X_t$ be stationary reversible stochastic dynamics with a local update construction using independent fresh noises. First suppose one time step has dependence radius $r$ in maximum norm. Let $B(X)$ be the amorphous basin label and $s_N=H(B)/N$ in nats. Thus we use the equilibrium mixing entropy of basins, equivalent to subtracting their conditional entropies by the chain rule. Assume a bounded real structural readout $Y_i\in[-1,1]$ is determined by the basin and readable locally from $X$ within radius $l$. It may be a binary overlap label. Let
$$D_Y(t)=N^{-1}\sum_i {\mathbb E}[(Y_i(X_t)-Y_i(X_0))^2].$$
For every fixed integer $t$,
$$ D_Y(2t)\ \le\ 4[1+4(l+rt)]^3 s_N.$$

Indeed color the cells so that dependence cones within each color are disjoint. Greedy coloring costs at most the displayed cube $K$, by counting neighbors within twice the cone radius. Conditional on $X_0$ the readings within a color are independent, so their summed conditional entropies do not exceed $H(B_t|X_0)\le Ns_N$. A bounded discrete readout of probabilities $p_j$ has variance at most $2(1-\sum p_j^2)\le2H(p)$ by taking two independent copies. This argument also applies conditionally. With reversible transition operator $P$, stationarity gives
$$\mathbb E\,\mathrm{Var}(Y_i(X_t)|X_0)=\langle Y_i,Y_i\rangle-\|P^tY_i\|^2
=\tfrac12\mathbb E[(Y_i(X_{2t})-Y_i(X_0))^2].$$
Sum over colors. Initial spatial correlations cost nothing. If a fixed $d>0$ is reached at time $2t$, then $4rt\ge(d/4s_N)^{1/3}-1-4l$. In particular zero entropy density forces persistence at every fixed even time in the thermodynamic limit. Use a lazy chain or continuous time to exclude period-two artifacts.

For a finite-range continuous-time bounded-rate construction use a truncation at radius $R$ with conditional error probability at most $\epsilon_R(t)$ averaged per site. A union bound on ordered paths of $m$ clock rings bounds the tail by $\sum_{m\ge(R-l)/r}(z\lambda t)^m/m!$ for at most $z$ choices per step and rate bound $\lambda$. For finite alphabet size $q$ the entropy comparison incurs at most $2[h_2(\epsilon)+\epsilon\log q]$ per site in the summed one-site bound, with $\epsilon$ small and $h_2$ binary entropy. Indeed compare each one-site entropy and then the joint entropy in each color by encoding the mismatch mask and replacement symbols. Truncated readings are conditionally independent. The bound becomes $4[K_Rs_N+2(h_2(\epsilon)+\epsilon\log q)]$ with $K_R=(1+4R)^3$. Take the thermodynamic limit first and then increase $R$ at fixed time. This covers activated local jumps with nonzero rates.

## The excitation loophole is measurable

For an actual normalized structural observable $A_i$ let $e^2=N^{-1}\sum_i\mathbb E|A_i-Y_i|^2$. Triangle inequality gives
$$\sqrt{D_A(2t)}\le 2e+2\sqrt{K s_N}$$
in the hard-cone case. Hence if alpha decay requires $D_A=d>4e^2$ uniformly near a positive $T_K$, and $l,r$ stay bounded, finite relaxation there contradicts vanishing basin entropy. This conclusion needs neither an activated barrier ansatz nor a particular divergence exponent. If the assignment to an inherent structure is highly nonlocal, one must test locality separately.

Conversely entropy alone cannot exclude fast decorrelation. For an explicit excitation sector decorate a fixed disordered amorphous reference with independent local two-state rearrangements, counted **inside** its basin, with energy cost $E$ and rates $\nu e^{-(U+E)/T}$ up and $\nu e^{-U/T}$ down. Detailed balance holds. The centered occupation correlation divided by its variance decays as $\exp[-\nu e^{-U/T}(1+e^{-E/T})t]$ at any positive temperature. For a structural signal with independent frozen and mobile variance fractions $p,1-p$ the correlation is $p+(1-p)e^{-kt}$, where $k$ is this rate. It crosses $1/e_{\rm Euler}$ in finite time iff $p<\exp(-1)$. An extensive number of mobile excitations is compatible with a single basin only under that conditional-entropy convention. If those local alternatives are distinct basins their mixing entropy is positive and the example no longer applies. This illustrates the logical possibility for an excitation-sensitive signal, without asserting structural flow in an actual molecular liquid.

Measure on the same equilibrium sequence the finite-size basin mixing entropy, reproducibility and spatial range of local basin decoding, residual structural variance and both basin and unquenched overlap decay. A persistent basin plateau with fast raw decay and sufficient residual variance supports the excitation route. Finite decay of a locally decodable basin pattern with fixed amplitude would instead rule out zero entropy density under these locality hypotheses. Dielectric fits alone distinguish neither. Deterministic Hamiltonian dynamics with no fresh local noise is outside this proof.

The test checks the conditional variance identity and entropy inequality on a correlated reversible refresh chain, plus the excitation threshold.

## Approximate decoding and relation to static lengths

[Montanari and Semerjian, Theorem 1](https://arxiv.org/abs/cond-mat/0603018) connect relaxation and a static point-to-set scale with a lower bound linear in length for local dynamics. [Bouchaud and Biroli](https://arxiv.org/abs/cond-mat/0406317) relate configurational entropy to a mosaic scale. The causal-volume estimate here directly compares basin entropy density and decorrelation, without deriving or measuring a point-to-set scale. It gives only a ballistic-type power in $s_N^{-1/3}$ for fixed $l,r$, not an activated barrier law.

A quantitative extension allows a basin-determined symbol $Y_i$ from an alphabet of $q\ge2$ values in $[-1,1]$ and a local decoder $Z_i$ of radius $l$ with mean site error $\epsilon$. The decoder need not be basin determined. Conditional independence of the $Z_i(X_t)$ in a color class gives
$$
 \sum_{i\in C}H(Z_i(X_t)|X_0)
 \le H(B_t)+\sum_{i\in C}H(Z_i(X_t)|Y_i(X_t)).
$$
Encode the error indicator and one of $q-1$ wrong symbols. By concavity and summing over colors the second term costs at most $N[h_2(\epsilon)+\epsilon\log(q-1)]$ in total, without a color multiplier. The variance argument applied to the decoder and two uses of the triangle inequality therefore give
$$
 \sqrt{D_Y(2t)}\le 4\sqrt{\epsilon}
  +2\sqrt{K s_N+h_2(\epsilon)+\epsilon\log(q-1)} .
$$
For binary symbols this gives a directly testable necessary error floor at vanishing entropy density if decorrelation stays positive. A growing decoding radius or insufficiently accurate decoder can invalidate a divergence inference. Actual supercooled liquids need not have these decoders. Both bounds require the stated reversible stochastic local dynamics with fresh noise, not deterministic Newtonian evolution.
