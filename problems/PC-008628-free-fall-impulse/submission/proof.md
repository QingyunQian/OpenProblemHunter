# Exact impulse frontier for a millisecond free-fall gravity test

Momentum splitting and recombination of the specified sphere with fixed total absolute differential impulse.

A symmetric triangular separation simultaneously maximizes every increasing integrated separation response in one-axis free flight. For the nominal sphere a 5 ms protocol peaking at four radii has continuum DP exponent about .975. Kick generation, decoherence control and experimental readout remain open.

## Occupation-time optimum

Let signed separation $x$ start and end at zero in duration $T$. Extend relative velocity by zero outside this interval. Bound its total variation, including launch and stopping jumps, by $J/m$. Here $J$ counts absolute differential impulses. Let $a,b$ be the essential maximum positive and negative speed magnitudes. Nonzero return requires both. Visiting both extremes and returning to rest costs at least $2(a+b)$ in variation.

For any level $s>0$ exceeded by $|x|$, time outside the strict superlevel set is at least $s/a+s/b$. Take a sign excursion reaching the level and use the approach from the preceding zero to the first crossing and the return from the last crossing to the next zero. Both segments lie outside that set. Consequently

$$|\{t:|x(t)|>s\}|\le [T-8ms/J]_+.$$

Equality at all levels holds with launch speed $J/(4m)$, reversal at half time and stop at $T$. Peak distance is $D=JT/(8m)$. Integrating superlevel measures proves simultaneous optimality for every increasing response. Time is uniform in distance on $[0,D]$.

## Integrated loss

For a homogeneous sphere the continuum law in units $Gm^2/r$ is $F(u)=u^2/2-3u^3/16+u^5/160$ up to two and $6/5-1/u$ thereafter. Integrate the overlap volume $\pi(4r+s)(2r-s)^2/12$ through $2r$ against $4\pi s^2(1/s-1/d)_+$ times squared density, by Newton's shell theorem. With $u=d/r$ the law is increasing. At $z=D/r\ge2$ the optimal exponent is

$$\frac{Gm^2T}{\hbar r z}\left[\frac{13}{20}+\frac65(z-2)-\log(z/2)\right].$$

The bracket integrates both the overlap and separated intervals. The optimizer persists under radial smearing since the shell kernel increases with separation.

At $m=2.8\times10^{-14}$ kg, $r=1.5$ micrometres, $T=5$ ms and $z=4$ the total budget is $2.688\times10^{-16}$ kg m/s and time beyond a diameter is 2.5 ms. The predicted continuum visibility multiplier is about .377. Common gravitational acceleration cancels. A duration scan should scale impulses inversely with duration at fixed peak and independently calibrate gas, radiation and probe losses. As in the prior challenge a matching rate alone cannot separate objective collapse from stochastic momentum kicks.

## Sources

[Physics Commons PC-8628](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8628) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/431.json)

Background abstract — Millikelvin cooling of an optically trapped microsphere in vacuum (https://arxiv.org/abs/1101.1283)

[[Challenge] PC-8628: The entire visibility protocol can agree with unitary momentum noise without objective collapse](https://github.com/OpenRSI-Foundation/physics-commons/issues/3612)
