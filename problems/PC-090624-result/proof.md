# A stationary contact-current criterion at the exact diffusive frequency

[PC-90624](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90624)

Qingyun Qian

## Improvement and scope

For the fixed-rate generator the proposed positive liminf is equivalent to positivity of a single exponentially averaged autocorrelation of oriented blocked jumps. The error in the stationary second-moment identity is O(1/L). We eliminate free polarization and orientation imbalance with quantitative bounds. We do not establish the sign of the limiting criterion.

## Argument

### Fourier variables

The related hydrodynamic models in [the literature](https://arxiv.org/abs/2307.11673) motivate separating transport from orientation. Here there is no parameter scaling. Fix one of the four wavevectors k, write $q=2\pi/L$, $c_s=e^{ik\cdot s}-1$ for each of the four directions, $\omega=2(1-\cos q)$, and $\nu=4D_r/3$. Write $[f]=L^{-2}\sum_x e^{ik\cdot x}f_x$. For the occupation of orientation s use $n_{x,s}$, and put
$$
 U=[n],\quad P_s=[n_s],\quad B_{sd}=[n_{x,s} n_{x+d}],\quad a_{sd}=1+v\,1_{s=d}.
$$
The observable below uses just oriented nearest-neighbor contacts,
$$
 C=\omega^{-1}\sum_s c_s B_{ss}
    +(\nu\omega)^{-1}\sum_{s,d}c_s c_d a_{sd}B_{sd}.
$$
Let $D=1+v/4+v^2/(2\nu)$ and $\alpha=D\omega$. Define
$$
 I_L=\int_0^\infty \alpha e^{-\alpha t}
 {\rm Re}\,\mathbb E[\overline{C(0)}C(t)]\,dt .
$$
We claim $\mathbb E|U|^2=(v/D)^2 I_L+O(L^{-1})$. Constants can depend on the fixed rates. In particular $I_L\ge0$ and stays bounded although C need not be uniformly bounded pointwise. The stationary law is rotation invariant by uniqueness (symmetric hops connect the occupancy configurations and orientation changes reach arbitrary labels). Thus the single-mode variance lies between a quarter of the expected squared maximum and that maximum, so positivity of the two liminfs is equivalent.

### Elimination with controlled errors

With generator G, the exact drift identities are
$$
 GU=-\omega U+v\sum_s c_s(P_s-B_{ss}),\qquad
 GP_s=-\nu(P_s-U/4)+\sum_d c_d a_{sd}(P_s-B_{sd}).
$$
For U the symmetric blocked terms cancel across each undirected edge. For the orientation difference $R_s=P_s-U/4$ its drift is $-\nu R_s+O(q)$ uniformly. The total rate is $O(L^2)$ and a jump of this observable is $O(L^{-2})$, so its martingale quadratic variation rate is $O(L^{-2})$. Applying stationarity to its squared modulus yields
$$
 2\nu\|R_s\|_2^2\le O(q)\|R_s\|_2+O(L^{-2}),\qquad \|R_s\|_2=O(q).
$$

Set $Y=U+(v/\nu)\sum_s c_sP_s$. Its exact drift after cancellation of the polarization is
$$
 GY=-(1+v/4)\omega U-v\omega C+
 (v/\nu)\sum_s c_s(-\omega+v c_s)P_s.
$$
Use $\sum c_s=-\omega$ and $\sum c_s^2=-2\omega\cos q$. Replacing $P_s$ in the last sum by $U/4$ costs $O(q^3)$ in stationary root mean square. Its contribution including the prefactor is $-v^2\omega U/(2\nu)+O(q^3)$ in this norm. Since $|Y-U|=O(q)$ we obtain
$$
 GY=-\alpha Y-v\omega C+R,\qquad \|R\|_2=O(q^3).
$$
This expansion makes no replacement of a contact by a product of means.

### Stationary time filtering

In the two-sided stationary chain integrate from the past with kernel $e^{-\alpha t}$. Every hop of U changes it by $O(q/L^2)$, and the correction in Y also makes orientation jumps this small. The quadratic variation rate of the Y martingale is at most $O(q^2/L^2)$. The filtered martingale therefore has second moment at most $O(q^2/(L^2\alpha))=O(L^{-2})$ by the martingale isometry. The filtered remainder has norm at most $\|R\|_2/\alpha=O(q)$. The initial term vanishes on sending the past endpoint to minus infinity. Consequently
$$
 \left\|U(0)+(v/D)\int_0^\infty\alpha e^{-\alpha t}C(-t)\,dt\right\|_2=O(L^{-1}).
$$
Since $|U|\le1$, the filtered contact norm is bounded. Its squared norm is exactly $I_L$ by splitting the two time integrals at their diagonal and using stationarity. No reversibility is needed. This proves the asserted comparison.

For example phase separation in this sense is impossible if the integral of the absolute stationary contact autocorrelation over positive time is $o(L^2)$. Conversely a strictly positive subsequential density variance forces this integral to be at least of order $L^2$ along that subsequence. This is a space-time condition on the explicit contact combination, not a claim that the contact correlation has size-independent amplitude or a particular relaxation time.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
