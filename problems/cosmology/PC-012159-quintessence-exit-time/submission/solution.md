# PC-12159 · A sharp logarithmic delay law for the return to deceleration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Will cosmic expansion return to deceleration?](https://openrsi.foundation/openrsi-physics/commons/p/PC-012159/)

**Partial result**

In flat GR with dust, radiation and one canonical scalar, a downhill logarithmic slope bounded above by $\sqrt2$ preserves acceleration. A lower bound $\sqrt2+\delta$ forces exit by an explicit e-fold deadline. With nonzero dust and slopes in $[\sqrt2+\delta,\sqrt2+C\delta]$, the first exit time is $\log(1/\delta)+O(1)$ uniformly for variable slopes and fixed accelerating initial data. Smooth models with identical past dynamics can lie on opposite sides of the future alternatives.

The threshold for constant exponential potentials is familiar. The proposed results are the trajectory bounds, their uniform sharpness for a band of variable slopes, and a delayed continuation construction.

## Setup

Use spatially flat FLRW in Einstein gravity, reduced Planck units, separately conserved nonnegative dust and radiation densities, and one minimally coupled canonical scalar with smooth positive potential $V$. Let $N=\log(a/a_0)$, primes denote $d/dN$, and set
$$
 x=\phi',\quad \lambda=-V_\phi/V,\quad
 m=\rho_m/(3H^2),\quad r=\rho_r/(3H^2),\quad Y=V/H^2.
$$
Suppose $H_0>0$, $q_0<0$, $x_0\ge0$ and the potential is nonincreasing along the future field range. From the Friedmann and scalar equations,
$$
 q=-1+\tfrac12 x^2+\tfrac32m+2r,\quad
 Y=3-\tfrac12x^2-3m-3r=1-2q+\tfrac12x^2+r,
$$
$$
 x'=-(2-q)x+\lambda Y,\quad
 m'=(2q-1)m,\quad r'=(2q-2)r,\quad H'=-(1+q)H .
$$
The speed stays nonnegative by the scalar equation and is at most $\sqrt6$. Expansion continues through every finite $N$ for potentials defined smoothly on the forward half-line. Indeed $q\in[-1,2]$ so $H$ remains positive on finite intervals, and the field travels only a finite distance there. Also $dt/dN=1/H\ge1/H_0$. Write $s=\sqrt2$.

## No exit for shallow slopes

On $q=0$, $x\le s$ and differentiation gives
$$
 q'=-1-\tfrac32 x^2+\lambda x(1+\tfrac12 x^2)+r(\lambda x-2).
 \tag{1}
$$
The threshold function
$$
 F(x)=\frac{1+3x^2/2}{x(1+x^2/2)}
$$
strictly decreases on $(0,s]$ to $s$, since $F'=-(1+3x^4/4)/(x+x^3/2)^2$. For $\lambda\le s$ the boundary vector field points strictly inward whenever $m+r>0$, including at $x=0$. A first contact is impossible. When both fluids vanish, $x'=(3-x^2/2)(\lambda-x)$ and comparison gives $x<s$ at finite $N$ as well. Hence a uniform upper bound $s$ suffices even for a slope that varies along the trajectory.

## Exit deadline

Instead suppose $\lambda\ge b=s+\delta$, $\delta>0$, from $N=0$ onward, or reset the clock when that bound begins if acceleration has persisted. On any initial interval with $q\le0$,
$$
 m\le m_0e^{-N},\qquad r\le r_0e^{-2N},\qquad 0\le x\le s .
$$
Since $Y>0$, replacing the slope by $b$ gives
$$
 x'\ge (3-x^2/2)(b-x)+(\tfrac32m+2r)x-3b(m+r)
       \ge 2(b-x)-3b(m_0+r_0)e^{-N}.
$$
Integration yields
$$
 b-x\le (b-x_0)e^{-2N}+3b(m_0+r_0)(e^{-N}-e^{-2N})\le K e^{-N},
 \qquad K=b-x_0+3b(m_0+r_0).                         \tag{2}
$$
Thus the interval cannot extend past $\log(K/\delta)$. In particular there is an open interval of **positive** $q$, since otherwise the same estimate continues to hold. The first time $q>0$ in the sense of infimum is at most this deadline. It suffices to impose the lower slope bound until just beyond the deadline.

## Matching lower bound and sharp coefficient

Fix the initial normalized state with $m_0>0$, a constant $C\ge1$, and assume $s+\delta\le\lambda\le s+C\delta$, $0<\delta\le1$, until first exit. Let $N_c$ be the first zero of $q$. Put $K_*=(s+1)(1+3(m_0+r_0))$. On $[0,N_c]$, (2) implies
$$
 0\le -q\le 1-x^2/2\le s(s-x)\le s K_* e^{-N}.
$$
Consequently
$$
 m(N_c)=m_0\exp(-N_c+2\int_0^{N_c} q\,dN)
       \ge m_0 e^{-2sK_*} e^{-N_c}.
$$
For any boundary point the right side of (1) at slope $s$ is at most $-c(s-x)$ for a universal $c>0$. In fact the negative of its part independent of $r$ factors as
$$
 1+3x^2/2-sx(1+x^2/2)=(s-x)(sx^2/2-x/2+s/2),
$$
where the second factor has positive minimum. The slope perturbation adds at most $3sC\delta$, since $r\le1/2$. At contact $q'\ge0$, so $s-x\le 3sC\delta/c$. But $3m\le 2-x^2\le2s(s-x)$ there. Combining,
$$
 \log(1/\delta)+\log\!\left(\frac{c m_0 e^{-2sK_*}}{2s^2 C}\right)
 \le N_c\le\inf\{N\ge0:q(N)>0\}\le\log(K_*/\delta).
$$
This proves the claimed leading coefficient one, uniformly in the slope profile. The dust assumption matters. In the scalar-only case with constant $b$, direct integration of $dx/[(3-x^2/2)(b-x)]$ from fixed $x_0<s$ to $s$ gives coefficient $1/2$ instead.

## Identical histories with different answers

Take a common history on which the field rolls monotonically toward increasing $\phi$ ending at an accelerating state with $x_0>0$, and with constant slope $0<\lambda_0<s$ near and beyond the present value. One may for example start the field at rest in a matter epoch on this exponential, choosing a sufficiently small positive slope to approximate a dust, radiation and cosmological constant history on any prescribed finite time interval ending during acceleration. This follows by continuous dependence on the slope from the zero-slope solution.

In model A continue this slope forever. In B leave it unchanged through any chosen finite future field value $u>\phi_0$, then increase it smoothly to $s+\delta$ on $[u,u+1]$ using the flat step $h(z)/(h(z)+h(1-z))$, $h(z)=e^{-1/z}$ for $z>0$ and zero otherwise. Define the potential by integrating $d\log V/d\phi=-\lambda$ with the common initial normalization. In both models all equations and all derivatives of the potential on the common past agree. A has no exit. In B, as long as $q\le0$ we have $x'\ge-3x+\lambda_0$ by $Y\ge1$. The field must therefore reach the steep tail in finite e-folds unless positive $q$ has occurred already, and the deadline then applies. Taking $u$ large delays any possible difference arbitrarily by the velocity bound. These are smooth continuations, without a real-analyticity requirement.

This demonstrates a limit of model-independent extrapolation even with exact past background information for this class. Real data and a physical restriction on the future potential would be needed to decide which behavior describes our universe.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012159/)

[Thawing quintessence and transient cosmic acceleration in light of DESI](https://arxiv.org/abs/2504.16337) motivates the question about a future change of sign. [Exponential quintessence: curved, steep and stringy?](https://link.springer.com/article/10.1007/JHEP08%282024%29117), especially Section 4.5, discusses durations for exponential potentials and the familiar critical slope. The present estimates do not use a constant-slope attractor approximation.
