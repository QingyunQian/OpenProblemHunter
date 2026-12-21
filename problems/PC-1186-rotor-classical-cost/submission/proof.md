# Exact classical simulation cost of the entire free-rotor alignment revival trace

Distinguishing a measured alignment recurrence from a classical ensemble using independent preparation controls.

Every free linear-rotor mean alignment trace admits an exact classical simulation if arbitrary angular speeds and phases are allowed. I determine the minimum mean squared speed of any such simulator and a finite-time witness using independent speed calibration. This leaves the matched-preparation experiment open.

## Entire-trace simulation

Write $A(t)=\langle\cos^2\beta\rangle$. In each magnetic sector $m$, multiplication by $\cos\beta$ connects $j$ to $j+1$ with coefficient $\sqrt{((j+1)^2-m^2)/((2j+1)(2j+3))}$ and its transpose by the associated Legendre recurrence. Squaring leaves a diagonal and positive second neighbors. Thus

$$A(t)=D+\sum_{j\ge0} b_j\cos(\Omega_j t+\phi_j),\qquad \Omega_j=(2j+3)\hbar/I,\quad b_j\ge0.$$

Combine equal frequencies over $m$. A key simultaneous constraint is $\sum b_j\le\min(D,1-D)$. Indeed a diagonal phase unitary constant in $m$ for fixed $j$ can align every coefficient to positive real, or all negative real. Each parity chain is a path so there is no phase consistency obstruction. Both resulting states have alignment in $[0,1]$. To justify the series, the absolute sum before combining is bounded using $|\rho_{uv}|\le(p_u+p_v)/2$, bounded degree and matrix elements at most one.

A classical free axis rotating in a plane through the measurement direction has alignment $\cos^2(\omega t+\gamma)$. Assign mass $2b_j$ to speed $\Omega_j/2$ and phase $\phi_j/2$. Use the remaining mass on stationary aligned and orthogonal axes with weights $D-\sum b_j$ and $1-D-\sum b_j$. This realizes every time, including all fractional samples of this mean. Directed axes can be symmetrized without changing it.

## Optimal resource and experimental control

In general each classical trajectory contributes $r^2\cos^2(\omega t+\gamma)$ with $0\le r\le1$ from the projection of the measurement direction onto its plane. Taking a long-time complex Fourier mean at $\Omega_j$ isolates atoms of the speed law at $|\omega|=\Omega_j/2$ by dominated convergence. Their mass must be at least $2b_j$ because each contributes modulus at most $1/4$ versus the required $b_j/2$. These speed sets are disjoint. Hence the minimum $E\omega^2$ is exactly $\sum b_j\Omega_j^2/2$, even if infinite.

For actual finite observation a useful stronger control can be the calibrated continuous speed density $f$ of the classical null. For any time $t$ and offset $h$,

$$A(t)-[A(t-h)+A(t+h)]/2\le\int\sin^2(\omega h)f(\omega)d\omega.$$

This follows trajectory by trajectory and is sharp at one chosen time by aligning all phases there. For uniform speeds on $[0,W]$ the bound is $1/2-\sin(2Wh)/(4Wh)$. Total variation uncertainty $\delta$ in the speed law adds at most $\delta$. At $t=T_{\rm rev}$ and $h=T_{\rm rev}/2$ all quantum harmonics invert. The included example with equal positive amplitudes on six even $m=0$ levels has contrast above .8, versus .5 for $Wh$ an integer multiple of $\pi$. Such a benchmark requires the assumed speed law to be established independently for the same preparation. Gas and radiation effects must be budgeted against the excess, for example by adding twice a uniform alignment drift bound to the classical ceiling. The simulator need not reproduce the initial speed law or higher orientation moments.

## Sources

[Physics Commons PC-1186](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1186) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/59.json)

Background abstract — Quantum ground-state cooling of two librational modes of a nanorotor (https://arxiv.org/abs/2509.13398)
