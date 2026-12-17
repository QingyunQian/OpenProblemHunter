# PC-90149 · Exact subcritical exponent for optimal joint success

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

## 1. The additional question and answer

In [Ruxuan Chen's experiment](https://github.com/OpenRSI-Foundation/physics-commons/issues/1636) let $S_T=1-R_T(\kappa)$, the supremum over estimators of their **worst-case probability of success** within $1/T$ in each coordinate. [Zhang and Cui, #2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/2026) give the sharp recovery threshold and limiting critical window. In particular, below the threshold $S_T\to0$. How fast does it go to zero?

With $J_j=J_j(1)$, define two scales
$$
\rho=\frac{345888}{6900025},\quad
\kappa_c=\frac{2}{\rho J_0},\qquad
\kappa_*=\frac{2}{\rho\sqrt{1-J_0^2}},\qquad
c=\frac{\kappa}{\kappa_c},\quad u=\frac{\kappa}{\kappa_*}.
$$

**Theorem.** At every fixed $0<\kappa<\kappa_*$ the original joint minimax problem has
$$
\boxed{\displaystyle S_T=T^{-D+o(1)},\qquad
D=(1-c)_+^2+(1-u)^2, \qquad z_+=\max(z,0).}
$$

The exponent has a second breakpoint at $\kappa_c<\kappa_*$. Below $\kappa_c$ there are two additive costs. Between $\kappa_c$ and $\kappa_*$ only the modulation cost remains. As $\kappa$ decreases to zero, $D$ tends to two, the exponent for guessing both frequencies. At and above $\kappa_*$ the exponent is zero by the limiting theorem. We give [a self-contained companion derivation of that limiting theorem](proof.md). The additional result here is the exact exponent, not a priority claim for the threshold.

Throughout let $L=\ln T$, $h=\sqrt{L/T}$, $A=\rho\kappa$, $R=(1-J_0^2)/2$. Thus $c=AJ_0/2$, $u=A\sqrt{R/2}$ and $c/u=J_0/\sqrt{1-J_0^2}>1.18$. We use $K=\lceil L\rceil$. All asymptotics are for fixed $\kappa>0$.

## 2. Observed laws and uniform estimates

[Sections 1–2 of the companion proof](proof.md) derive the following facts directly on the observed alphabet. For a bounded real array $m$ use the independent product law $P[m]$ with one-round density $1+h m_t Y_t$ relative to the unmodulated observed law. Here $Y_t$ is the bounded statistic $U(y_t)U(z_t)/\rho$, with mean zero and variance one at zero signal. For all sufficiently large $T$ these are positive probability laws. Under $P[m]$ the mean of $Y_t$ is exactly $h m_t$, and the independent centered errors have variance $1+O(h)$. The actual law is $P[m]$ with
$$
m_t=C p_t + A W_t,\quad C=AJ_0=2c,\quad
p_t=\cos(2\pi f t+\phi),\quad W_t=H_t-J_0p_t .
$$
Here $H_t=\cos(2\pi f t+\phi+\sin(2\pi\nu t+\theta))$. The first $K$ orders on either side of the carrier give the truncation of $W$, with sup error $e_K$ smaller than any inverse power of $L$. The sum of absolute Bessel coefficients beyond order three is $e_3<0.006$. The amplitude cap is inactive for all sufficiently large $T$.

Write $\langle a,b\rangle_T=T^{-1}\sum_t a_tb_t$. Always $\langle p,p\rangle_T=1/2+O(1/T)$. When all distinct signed labels $\sigma(f+j\nu)$ for $|j|\le K$ are separated modulo one by at least $2L/T$, the geometric-sum estimates give
$$
\langle W,W\rangle_T=R+O(1/L),\qquad
\langle p,W\rangle_T=O(1/L).
$$
For the second formula the two carrier signs are compared with every noncarrier sign. Absolute summability makes both estimates uniform.

## 3. Converse by two nested moment bounds

Choose zero phases and equal-spaced carrier points at step $3/T$ in $[0.16,0.19]$. For each carrier choose modulation points at step $3/T$ in $[0.031,0.043]$, removing all points with distinct signed labels within $4L/T$. For slopes differing by a nonzero integer $d$, a label comparison deletes $O(|d|+1)$ intervals of length $O(L/(T|d|))$ each and hence $O(L+|d|)$ grid points. Equal slopes separate by $\|2f\|_{\mathbb T}$. There are $O(L^2)$ comparisons. Thus we can keep $M\asymp T$ carriers and exactly $N\asymp T$ modulation choices per carrier. The joint success boxes are pairwise disjoint.

Let $Z_{ij}$ be the density of each alternative relative to $P[0]$. Let $F_i$ be the density for its carrier alone and $V_{ij}=Z_{ij}/F_i$. For any fixed $1\le r\le s<\infty$,
$$
\begin{aligned}
\log\mathbb E_0 F_i^r&=(r^2-r)c^2 L+O(1),\\
\log\mathbb E_0 F_i^r V_{ij}^s
&=\big[(r^2-r)c^2+(s^2-s)u^2\big]L+O(1).
\end{aligned}
$$
Indeed at one round put $b=Cp_t$, $d=A W_t$. Expand
$(1+h bY_t)^{r-s}(1+h(b+d)Y_t)^s$
under $P[0]$. The log expectation has quadratic term
$$
\tfrac12 h^2\big[(r^2-r)b^2+2s(r-1)bd+(s^2-s)d^2\big].
$$
The remainder is uniformly $O(h^3)$, including when $r-s<0$. Sum over rounds, use $Th^3=o(1)$ and Section 2. No independence between templates is used.

By averaging over the packed alternatives and using disjointness, even allowing randomized estimation,
$$
S_T\le\frac{\mathbb E_0\max_{i,j} Z_{ij}}{MN}.
$$
Tilt the null law separately for carrier $i$ by density $F_i^r/\mathbb E_0F_i^r$, writing the expectation as $\mathbb E_i'$. Then
$$
\mathbb E_0\max_{i,j}Z_{ij}
\le\left\{\sum_i\mathbb E_0 F_i^r
  \left(\sum_j\mathbb E_i' V_{ij}^s\right)^{r/s}\right\}^{1/r}.
$$
For the outer maximum use the $\ell^r$ norm and concavity of the $1/r$ power. Inside each tilted expectation bound the maximum by the $\ell^s$ norm and apply concavity of the $r/s$ power. Substituting the uniform moments gives
$$
\limsup\frac{\ln S_T}{L}
\le -2+\frac1r+\frac1s+(r-1)c^2+(s-1)u^2 .
$$
Take $r=\max(1,1/c)$ and $s=1/u$. This order is admissible because $c>u$ and $u<1$. The right side is $-D$.

## 4. A single estimator under auxiliary laws

Fix $0<\epsilon<0.01$. We first give **one estimator**, the same for all true parameters. Use the regular frequency and phase grids of [Section 4 of the companion proof](proof.md) of spacings comparable to and at most $1/(TL)$ and $1/L$, respectively. Write $F_Y(w)=2|\sum_{t<T}Y_te^{-2\pi iwt}|/T$.

1. Keep carrier points $g$ with $F_Y(g)>(2+\epsilon/2)h$.
2. For each retained $g$ and every modulation grid point $v$, automatically keep $(g,v)$ if two distinct signed labels $\sigma(g+jv)$ with $|j|\le K$ are within $4L/T$ modulo one. Otherwise keep it if some phase grid pair gives
$$
\langle Y,z\rangle/\|z\|_2>\sqrt{2L}+1,
$$
where the inner product is the ordinary sum and $z$ is the corresponding truncated noncarrier cosine series with coefficients $J_j$.
3. Output the surviving pair maximizing $F_Y(g+v)$. Use a fixed tie rule and any legal default if empty.

For analysis only, let $(g_0,v_0)$ be the grid pair nearest the true frequencies. Call the truth protected if that pair meets the automatic rule. Define an auxiliary law $P[m']$ by $m'_t=C'p_t+B W_t$ with

| Case | $C'$ | $B$ |
|---|---|---|
| Unprotected | $\max(C,2+\epsilon)$ | $\kappa_*/\kappa\cdot A+\epsilon$ |
| Protected | $\max(C,2.05)$ | $A$ |

The case distinction and the auxiliary observations are used only to bound probabilities. The procedure does not need the true frequencies, phases or case. In both cases $C'<2.4$ and $0<B<3.2$. Under these auxiliary laws success tends to one uniformly, as we now show.

### Carrier screen

In units of $h$, the nearest carrier point receives carrier response $C'+o(1)$. If unprotected, the true signed lines are separated by at least $2L/T$ for large $T$ since each label moves by at most $(K+1)/(TL)$ on rounding. Thus the noncarrier contribution at $g_0$ is $o(1)$. If protected, it is at most $2B e_3+o(1)<0.0384+o(1)$, since no orders one through three enter the carrier band. Thus both cases clear $2+\epsilon/2$ with probability tending to one.

Here is a detail needed for the sharp exponent when $\epsilon$ is very small. Put aside every carrier grid point within $L/T$ of any signed true line through order $K$. There are only $O(L^3)$ of them. Their noise is $o(h)$ uniformly. At such a point with $|g-f|\ge1/(2T)$ the response in units of $h$ is at most
$$
2C'/\pi+2B e_3+o(1)<2.
$$
At **all other** points the signal contribution is $o(h)$ by the geometric-sum bound, while the maximum noise is at most $(2+o(1))h$. Thus every retained carrier is within $1/(2T)$ with high probability. Treating the entire high-order tail as a fixed error on all $T$ times polylogarithmically many points would not justify this conclusion as $\epsilon$ decreases.

### Modulation screen and final choice

If unprotected, the nearest template has mean score $B\sqrt{RL}+O(L^{-1/2})$ by Section 2 and nearest-grid approximation. Since $B\sqrt R=\sqrt2+\epsilon\sqrt R$, it clears the threshold with probability tending to one. A protected pair is kept automatically.

On the deterministic $O(L)$ possible carrier points, put aside the automatic pairs and all pairs with a noncarrier signed line within $L/T$ of any true signed line through order $K$. There are $O(L^5)$ such pairs in total by the same interval count as in Section 3, now with grid step of order $1/(TL)$. On every other template the mean score is $O(L^{-1/2})$, and the largest noise score is at most $\sqrt{2L}+o(1)$ with high probability by Section 2 of the companion proof. Thus the surviving pairs lie in that deterministic small family with high probability.

On this family the noise in $F_Y(g+v)$ is uniformly $o(h)$. The carrier and all low orders other than the first upper line are separated by fixed gaps from this scan as $|g-f|<1/(2T)$. The nearest pair has response at least $h[B(J_1-2e_3)-o(1)]$, and for $|v-\nu|>1/T$ the response is at most $h[B(2J_1/\pi+2e_3)+o(1)]$. The first constant is strictly larger, since $B$ is bounded below by a positive constant depending on the fixed $\kappa$. This proves the uniform auxiliary success assertion.

## 5. Cost of transferring success back to the true model

Under $P[m']$, the log likelihood ratio against $P[m]$ has mean and variance
$$
\mathbb E_{m'}\log\frac{dP[m']}{dP[m]}
=\frac{L}{2}\langle m'-m,m'-m\rangle_T+o(1),\qquad
\operatorname{Var}_{m'}\log\frac{dP[m']}{dP[m]}=O(L).
$$
These follow by the same one-round expansion as before for bounded means. All bounds are uniform.

For unprotected truth the mean divided by $L$ is
$$
\frac{(C'-C)^2}{4}+\frac{(B-A)^2R}{2}+o(1)
=(1+\epsilon/2-c)_+^2+
 (1-u+\epsilon\sqrt{R/2})^2+o(1).
$$
The cross term is $O(1/L)$ by signed-line separation. For protected truth **the noncarrier signal was left unchanged**, so no orthogonality of the actual sidebands is needed. The cost divided by $L$ is just $(1.025-c)_+^2+o(1)$.

This last cost is at most $D+o(1)$. For $c\ge1.025$ it vanishes. Otherwise put $d=(1-c)_+$. We have $0\le d\le1$ and $1-u>0.13+0.84d$ by $c/u>1.18$ (check the endpoints $c=0,1,1.025$ of the linear pieces). Hence
$$
(1.025-c)_+^2\le(d+0.025)^2
\le d^2+(0.13+0.84d)^2\le D .
$$

Let $D_\epsilon=(1+\epsilon/2-c)_+^2+(1-u+\epsilon\sqrt{R/2})^2\ge D$. For every fixed $\eta>0$, Chebyshev bounds the log likelihood ratio by $(D_\epsilon+\eta)L$ except on an event of uniformly vanishing auxiliary probability. Intersect with success and change measure to get, for the same estimator at every truth,
$$
P[m]\{\text{success}\}\ge (1-o(1))T^{-D_\epsilon-\eta}.
$$
Taking the infimum over the truth, then the lower limit of $\ln S_T/L$, and finally letting $\eta,\epsilon$ decrease to zero gives the required $-D$ lower bound. Together with Section 3 this proves the theorem.

The result concerns a logarithmic exponent. It does not give a multiplicative equivalent for $S_T$ or a hardware error rate.
