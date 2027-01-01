# PC-15047 · A super-classical heat-transport exponent forces large reversed flux through entire wall layers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can infinite-Prandtl stress-free convection in three dimensions exceed the classical heat-transport exponent?](https://openrsi.foundation/openrsi-physics/commons/p/PC-015047/)

**Partial result**

For N = Nu along a realizing sequence of long times, a super-classical family requires a horizontal low-pass convective flux, averaged from the wall to some height, at most −c N⁴/(Ra log Ra). This holds separately at both walls. If the negative part is uniformly O(N), then N = O((Ra log Ra)^(1/3)).

A criterion involving cumulative flux does not assume phase coherence of individual modes or pointwise positivity at fixed heights. I do not prove that the required negative cumulative flux is absent.

## A necessary transport reversal

Write $R=Ra\ge2$, $N=Nu$. Use any sequence of times realizing the limsup and, after subselection, write an overbar for the corresponding limiting time and horizontal averages. Define
$$
 A_K(s)=\int_0^s \overline{(P_{\le K} w)(P_{\le K} T)}(z)\,dz,\qquad
 B=\sup_{R^{-2}\le s\le1,\,K>0}\frac{[-A_K(s)]_+}{s},
$$
where $P_{\le K}$ projects on horizontal frequencies of Euclidean norm at most $K$. Then with an absolute constant independent of both periods,
$$
 N^4\le C\{1+R\log R\,(N+B)\}. \tag{1}
$$
The same conclusion holds with the layer measured from the top and the sign convention still upward for the flux. Consequently, if $N\ge c R^\gamma$ with $\gamma>1/3$, at **each** wall a low-pass flux averaged over an entire adjacent layer must run backwards by at least $c' N^4/(R\log R)$, a diverging multiple of the total flux. A bound $B=O(N)$ at even one wall would exclude every such exponent.

### Averaging conventions

We can use a stationary statistical limit of empirical time measures for each fixed $R$ and fixed periods. To detail the passage, the excesses $(T-1)_+$ and $(-T)_+$ decay exponentially in $L^2$ by testing their equations and applying vertical Poincaré. Thus $T$ has bounded late-time $L^2$ norm. The homogeneous-boundary variable $T-(1-z)$ has bounded time-averaged squared $H^1$ norm by its energy identity and the Stokes energy estimate. Rellich compactness gives tightness of the empirical measures in $L^2$, and their limits are supported on $0\le T\le1$. All averages here can be taken against such a limit, without needing uniqueness of a statistical state. At fixed periods the Stokes solution depends continuously on $L^2$ temperature in $H^2$ by the sine and cosine expansion. Thus bounded-on-the-absorbing-ball continuous products, in particular the integrated heat fluxes, pass to the limit. The averaged heat equation passes weakly since its time endpoint term divided by elapsed time tends to zero. The plate values hold in the averaged trace by the averaged gradient bound. These arguments also apply after discarding any fixed initial time interval.

With $F(z)=\overline{wT}(z)$, the identities needed below are
$$
 A_\infty(s)=\int_0^s F=Ns+\overline T(s)-1\le Ns,\qquad
 \int_0^1\overline{|\nabla u|^2}=R(N-1).
$$
The first uses the constant averaged total flux and the second the Stokes equation. Cauchy–Schwarz, no penetration and the maximum bound give
$$
 |A_K(s)|\le C\sqrt{RN}\,s^{3/2}
 \quad (0<K\le\infty). \tag{2}
$$

### Weighted coercivity and a trace estimate

For each nonzero horizontal vector of length $k$ write $v,\tau$ for the Fourier coefficients of $w,T$, using normalized horizontal area. Then
$$
 (\partial_z^2-k^2)^2v=R k^2\tau,\qquad v=v''=0\quad(z=0,1).
$$
Fix $c=1/16$, let $m=k/(1+ckz)$ and put
$$
 E_k(v)=\int_0^1 m\big(k^{-2}|v''|^2+|v'|^2+k^2|v|^2\big)\,dz.
$$
Multiplying by $m\bar v/k^2$ (complex conjugation here) gives
$$
 E_k(v)\le 2R\int_0^1 m\,\Re(\bar v\tau)\,dz . \tag{3}
$$
Indeed after integration by parts the leading terms are those of $E_k$ with coefficient two on $|v'|^2$. The remaining integrand is the real part of $2m'\bar v'v''/k^2+m''\bar v v''/k^2+2m'\bar v v'$. Use $|m'|\le ck m$, $|m''|\le2c^2 k^2m$ and $2ab\le a^2+b^2$. The boundary terms vanish by the displayed stress-free conditions. In particular, without the weight the same identity gives $A_K(1)\ge0$ for every cutoff.

Uniformly in $k,z$,
$$
 |v(z)|^2\le C z^2 E_k(v). \tag{4}
$$
For $k\le1$, $v'$ has mean zero and $m/k^2$ is bounded below. For $k>1$ and $z\le1/k$ apply the one-dimensional interval estimate $\|f\|_\infty^2\le C(k\|f\|_2^2+k^{-1}\|f'\|_2^2)$ to $v'$ on $[0,1/k]$, where $m\gtrsim k$. Integrate from zero. For $z\ge1/k$ apply it to $v$ on $[z-1/k,z]$ where $m\gtrsim1/z$. This gives $|v(z)|^2\le C(z/k)E_k(v)\le Cz^2 E_k(v)$.

### Summing before discarding the signs

Let $W$ denote the sum of time-averaged right-hand work integrals in (3), **without** $2R$. Its value is nonnegative. Define $d_K(z)=(1+cKz)^{-2}$. Since $m(k,z)=\int_0^k d_K(z)\,dK$, horizontal summation followed by vertical integration by parts gives
$$
 W=\int_0^\infty \left[d_K(1)(A_\infty(1)-A_K(1))
 +\int_0^1(-\partial_z d_K)(A_\infty(z)-A_K(z))\,dz\right]dK.
$$
The original mode sum is absolutely integrable by $m\le k$ and the energy bound. The integrated terms are absolutely integrable by (2), since $\int_0^\infty d_K(1)dK=1/c$ and $\int_0^\infty(-\partial_z d_K)dK=1/(cz^2)$. The top endpoint term is at most $N/c$. For $z<R^{-2}$ use (2), at a cost $C\sqrt{N/R}$. Above that cutoff use $A_\infty-A_K\le z(N+B)$. Consequently
$$
 0\le W\le C (N+B)\log R.
$$
No hypothesis about the sign of a single Fourier channel has entered.

Finally (3)–(4) and Parseval give $\overline{|w|^2}(z)\le C z^2 R W$. Average total heat flux across $[0,l]$ to obtain $N\le l^{-1}+C l\sqrt{R W}$. Taking $l=2/N$ when $N\ge2$ proves (1). Reflection uses $(T,w)\mapsto(1-T,-w)$ with a hydrostatic pressure adjustment, preserving the low-pass averaged flux because the horizontal mean of $w$ is zero.

This reduces a super-classical exponent to a specific large compensating transport effect. It leaves open whether the temperature dynamics can sustain it.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015047/)

[Official PC-015047](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/752.json) · [Ding, Jin, Li and Wen](https://arxiv.org/pdf/2612.03184) · [Subsequent preprint listed in the problem](https://open-research-index.vercel.app/r/hexagon/2612.05155)

## Prior work on this problem

Ding et al. bound the exponent by 2/5 using fourth moments, and the problem reports a subsequent prefactor improvement. Here a mode-dependent Stokes estimate isolates a necessary reversal after both spectral and vertical integration. I found no matching solution issue.
