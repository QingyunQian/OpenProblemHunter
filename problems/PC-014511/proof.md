# A residual scaling symmetry and branchwise inference from LISA fluid breaks

[PC-14511 · Transition parameters identifiable from a LISA spectrum of plasma motion](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14511) · Partial result

## Feature map

Use the approximations of equations (2.9)–(2.21) of Caprini et al., fixing relativistic degrees of freedom and using the short-turnover approximation in (2.19) and fixed template slopes. Write $r=H_*R_*$, $s=\epsilon K$, $N$ for the number of turnover times and $\Gamma=4/3$. Divide out known constants. The two acoustic breaks, integrated acoustic amplitude, two turbulent breaks and turbulent normalization are then
$$X=T/r,\quad X/\Delta,\quad A=K^2 r\min(1,r\sqrt{\Gamma/K}),\quad X\sqrt{s}/N,\quad X,\quad B=s^2r^2.$$
Here $B$ is the normalization after factoring out the measured break ratio in (2.20). Equivalently evaluate the turbulent amplitude at its second break and divide by the known shape factor there. If a break is missing use only independently estimated features. The sound thickness $\Delta=|v_w-c_s|/\max(v_w,c_s)$ permits $v_w=c_s(1-\Delta)$ or $c_s/(1-\Delta)$ subject to branch validity and causality.

## Exact fiber of this map

The two copies of $X$ supply a consistency check. For fixed $N$ the turbulent ratio fixes $s$, then $B$ fixes $r$, then $X$ fixes $T$. The acoustic amplitude increases strictly with $K$ on both sides of the continuous join at $K=\Gamma r^2$, so it fixes $K$ and hence $\epsilon$.

If $N$ is uncertain, multiply it by $\lambda$. Equality of all features requires
$$s'=\lambda^2s,\quad r'=r/\lambda^2,\quad T'=T/\lambda^2.$$
On the Hubble-limited branch $K'=\lambda K$, $\epsilon'=\lambda\epsilon$. On the shock-limited branch $K'=\lambda^{8/3}K$, $\epsilon'=\lambda^{-2/3}\epsilon$. At a crossing simply invert the monotone amplitude afresh. Enforce $0<\epsilon,K\le1$, the lifetime inequality and the adopted turnover range. Every interior point with uncertain $N$ has this ambiguity. A measurement of the *fourth* break alone cannot remove it.

## Uncertainty and partial resolution

In variables $\log(T,r,K,s,N,\Delta)$ the displayed feature logs are affine on each branch. Remove unresolved rows. For fitted log features $y$, linearized nuisance shifts $Fq$ from foregrounds and instrument noise, and plasma calibration shifts $p$, impose
$$\|C^{-1/2}(y-Mx-b-Fq-p)\|_2\le t,\quad |q|\le q_0,\quad |p|\le p_0.$$
Add log prior boxes and the branch half-space. Minimize and maximize any log contrast separately over both convex sets. This gives the exact projected set within this error model, retaining disjoint intervals if necessary. At an interior point with free nuisance directions, identifiable contrasts lie in the row span of $M$ after projection perpendicular to those directions in whitened coordinates. In particular an unconstrained turbulent amplitude calibration loses the determination of $r$ even at fixed $N$. The script checks the symmetry on both branches and the rank drop when each feature is omitted.

## Scope

This is structural inference in a specified template and a local linear nuisance model. It does not establish which features a given LISA realization will detect. Departures from the template or a calibrated duration can break the symmetry.

## Sources

- [Caprini et al., LISA reconstruction pipeline, Sections 2.2.1 and 2.2.2](https://arxiv.org/abs/2403.03723)
