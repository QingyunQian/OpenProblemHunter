# PC-90149 · Companion proof of the threshold and critical window

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

This note solves [Ruxuan Chen's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1636) about a clock visible only in the correlations between two syndrome histories. The observation model and one-round comparison are due to the proposer. We use [the specified version](https://github.com/Csusheu/qec-correlation-clock/tree/d9390c1779d46d0a8e1ccd7c587fd4c2d74d83e2).

This independent derivation was written before we saw [Zhang and Cui's #2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/2026), which gives the same threshold and critical window. The new contribution of this package is the [subcritical exponent](rates.md).

## Theorem

Write $J_j=J_j(1)$ for the Bessel coefficients of the first kind, $L=\ln T$ and $\Phi$ for the standard normal distribution function. Define

$$
\rho=\frac{345888}{6900025},\qquad
R=\frac{1-J_0^2}{2},\qquad
\kappa_*=\frac{\sqrt{2}}{\rho\sqrt R}=\frac{2}{\rho\sqrt{1-J_0^2}}.
$$

Then $61.972255707748<\kappa_*<61.972255707749$. With the success tolerance $1/T$ in **both** frequencies, the minimax probability of error satisfies

$$
\lim_{T\to\infty} R_T(\kappa)=
\begin{cases}
1 & 0<\kappa<\kappa_*,\\
1/2 & \kappa=\kappa_*,\\
0 & \kappa>\kappa_* .
\end{cases}
$$

In fact, for every real $x$ and any known sequence of the form

$$
\kappa_T=\kappa_*\big(1+x/\sqrt{2L}+o(L^{-1/2})\big),
\qquad R_T(\kappa_T)\longrightarrow \Phi(-x).
$$

The strict inequalities answer the stated question. The critical window is an additional conclusion. The reason the carrier energy $J_0^2$ is subtracted is that the carrier alone can localize $f$ yet provides no information for distinguishing many possible $\nu$ at a common $f$. The proof must still show that the remaining energy is usable even when spectral lines coincide.

## 1. Reduction on the observed alphabet

In each of two blocks the observation is the pair of changes $(L_{\rm bit}\oplus M,M\oplus R_{\rm bit})$. Write $p=1/20$ for either middle marginal and $q=1/50$ for each independent outer marginal. For a block output $y$ and middle bit $b$, let $j$ count the ones in $y\oplus (b,b)$ and put
$$
g_b(y)=q^j(1-q)^{2-j},\qquad
\mu=(1-p)g_0+p g_1,\qquad U(y)=p(g_1(y)-g_0(y))/\mu(y).
$$

For joint middle probability $p^2(1+h)$ of two ones, the change from independence in order $00,01,10,11$ is $p^2h(1,-1,-1,1)$. Thus after summing out the hidden bits the observed law is
$$
P_h(y,z)=\mu(y)\mu(z)\,[1+h S(y,z)],\qquad S(y,z)=U(y)U(z).
$$

Here $\mathbb E_\mu U=0$. Only outputs $00,11$ contribute to $\mathbb E_\mu U^2$, with marginal probabilities $2281/2500$ and $121/2500$. Consequently
$$
\mathbb E_\mu U^2=p^2(1-2q)^2(2500/2281+2500/121)=\rho,\qquad
\mathbb E_{P_0}S^2=\rho^2 .
$$

Set
$$
H_t=\cos(2\pi ft+\phi+\sin(2\pi\nu t+\theta)),\quad 0\le t<T.
$$
We use the prescribed bands $f\in[0.16,0.19]$, $\nu\in[0.031,0.043]$ and arbitrary phases modulo $2\pi$. Write $\kappa_T=\kappa$ for a fixed amplitude parameter, or use the stated local sequence. In both cases the cap is eventually inactive. Put $a=\kappa_T\sqrt{L/T}$, $A=\rho\kappa_T$, $\lambda=\rho a$. The observed data have independent laws $P_{a H_t}$. The statistic
$$
Y_t=S(y_t,z_t)/\rho=\lambda H_t+\xi_t
$$
has independent centered errors $\xi_t$ with uniformly bounded magnitude and variance $1+O(a)$, by the first two moments of the affine law. All constants below are uniform over the four signal parameters. No estimator sees the hidden bits.

## 2. Uniform deterministic and probabilistic bounds

### Harmonics

The [Bessel generating function](https://dlmf.nist.gov/10.12) follows here by expanding $\exp(w/2)\exp(-w^{-1}/2)$ on $|w|=1$. Taking $w=\exp(i(2\pi\nu t+\theta))$ gives
$$
H_t=\sum_{j\in\mathbb Z}J_j\cos(2\pi(f+j\nu)t+\phi+j\theta),
\qquad J_{-j}=(-1)^jJ_j,\qquad \sum_j J_j^2=1 .
$$
The last identity follows from Parseval on the unit circle. A time sample can have aliases. For $j\ge0$, the alternating series
$$
J_j=\sum_{\ell\ge0}\frac{(-1)^\ell}{2^{2\ell+j}\ell!(j+\ell)!}
$$
gives $|J_j|\le1/(2^j j!)$. Hence the absolute sum and the first absolute moment of the coefficients are finite. Put $e_k=\sum_{|j|>k}|J_j|$. We use $K=\lceil L\rceil$ so $e_K=o(L^{-m})$ for every fixed $m$. Also
$$
e_3<0.006,\quad 0.765<J_0<0.766,\quad 0.440<J_1<0.441,\quad \sqrt{1-J_0^2}<0.644.
$$
The [finite calculation](verify.py) bounds these numbers by rational inequalities.

Write $\|u\|_{\mathbb T}$ for distance to the nearest integer. The normalized geometric sum $D_T(u)=T^{-1}\sum_{t<T}e^{2\pi iut}$ satisfies
$$
|D_T(u)|\le\min\{1,1/(2T\|u\|_{\mathbb T})\}.
$$
For $1/(2T)\le\|u\|_{\mathbb T}\le L/T$ it is at most $2/\pi+o(1)$ by the sine formula. Above $L/T$ it is at most $1/(2L)$.

For fixed $g,v$ call the labels $(\sigma,j)$, $\sigma=\pm1,\ |j|\le K$, the signed lines at frequencies $\sigma(g+jv)$ modulo one. If distinct labels are separated by more than $4L/T$, the noncarrier sum
$$
u_t(g,v,\alpha,\beta)=
\sum_{1\le |j|\le K}J_j\cos(2\pi(g+jv)t+\alpha+j\beta)
$$
obeys $\|u\|_2^2/T=R+O(1/L)$. Indeed the diagonal sum over signed lines is $\frac12\sum_{1\le |j|\le K}J_j^2$. The off-diagonal sum is bounded by $(\sum |J_j|)^2/(8L)$. The same absolute-sum argument bounds a normalized inner product of two such signals by $O(1/L)$ when all cross-distances exceed $L/T$. These estimates have constants independent of $K$.

### Scores

For any deterministic family of at most $TL^c$ real unit vectors $v$ with entries $O(T^{-1/2})$, where $c$ is fixed, set
$$
b_T=\sqrt{2L}+\frac{(\ln L)^2}{\sqrt L}.
$$
With probability tending to one the largest absolute $\langle \xi,v\rangle$ is at most $b_T$. For a family of at most $L^c$ vectors it is at most $\ln L$ with the same guarantee. Indeed for $|s|=O(\sqrt L)$ Taylor expansion gives
$$
\log\mathbb E\exp(s\langle \xi,v\rangle)
=\tfrac12s^2(1+O(a))+O(|s|^3/\sqrt T)=s^2/2+o(1).
$$
Use $\sum |v_t|^3=O(T^{-1/2})$, then Chernoff at $s$ equal to either signed threshold and a union bound. The excess $b_T^2/2-L$ dominates every fixed multiple of $\ln L$.

For a **single** such deterministic vector the score converges to $N(0,1)$ uniformly. More generally for any array of independent centered summands with total variance one and a deterministic maximum magnitude $o(1)$, the sum converges to this normal law. At each fixed real argument $s$ the characteristic function has log $-s^2/2+o(1)$ since the sum of third absolute moments tends to zero and the largest individual variance vanishes. The continuity theorem yields the assertion. Uniformity follows by applying this argument along every sequence of allowed parameters. The vectors may depend on the fixed truth, but the probability estimates never condition on selection by the data.

Define the scan $F_Y(w)=2|\sum_{t<T}Y_te^{-2\pi iwt}|/T$. On frequency bands separated from $0,1/2$ modulo one its noise contribution is at most $(2+o(1))\sqrt{L/T}$ on the larger family, and $o(\sqrt{L/T})$ on the smaller one. Approximate the complex argument on an angular mesh $1/L$ and use that each real sinusoid has norm $\sqrt{T/2+O(1)}$. The mesh increases the family size by a factor $O(L)$ and changes the maximum by a factor $1+o(1)$.

## 3. Converse for arbitrary estimators

Fix $f=0.175$ and both phases zero. Start with points spaced $3/T$ in the $\nu$ band. Remove points where some signed labels are within $4L/T$. Equal signed slopes for distinct labels give constant separation $\|2f\|_{\mathbb T}$. For slopes differing by $d\ne0$ the bad set is a union of $O(|d|+1)$ intervals of length $O(L/(T|d|))$ each. Hence each label pair removes $O(L+|d|)$ points, and all pairs remove $O(L^3)$. The remaining $M\asymp T$ points have disjoint success boxes even with endpoints included.

At point $i$ let $P_i$ be the full product law and $H^{(i)}$ its signal. Use one comparison law $Q$ with independent rounds $P_{aB_t}$ where $B_t=J_0\cos(2\pi ft)$. It need not be an allowed signal. By Section 2,
$$
\frac1T\sum_{t<T}(H_t^{(i)}-B_t)^2=R+O(1/L).
$$
For $|h|,|h'|\le a$ expand the one-round log likelihood $\log(1+hS)-\log(1+h'S)$ under $P_h$. Its mean is $\rho^2(h-h')^2/2+O(a^3)$ and its variance is $\rho^2(h-h')^2+O(a^3)$. Indeed $\mathbb E_h S=h\rho^2$, $\mathbb E_h S^2=\rho^2+O(a)$ and $S$ is bounded. Since $Ta^3=o(1)$, the full log likelihood $\ell_i=\log(dP_i/dQ)$ has
$$
m_i=\mathbb E_i\ell_i=A^2RL/2+O(1),\qquad
s_i^2=\operatorname{Var}_i\ell_i=A^2RL+O(1).
$$

For any estimator denote its success events by $B_i'$ and augment the laws by the same independent random seed for randomized estimators. Splitting at $\ell_i=L-\ln L$ and using disjointness gives
$$
\frac1M\sum_i P_i(B_i')\le
\max_i P_i(\ell_i>L-\ln L)+\frac{T}{ML}.
$$
For fixed $\kappa<\kappa_*$ the first term tends to zero by Chebyshev, since the mean lies below $L$ by a fixed fraction of $L$. Thus worst-case error tends to one.

In the critical window $A\sqrt{RL}=\sqrt{2L}+x+o(1)$. Consequently $m_i=L+x\sqrt{2L}+o(\sqrt L)$ and $s_i/\sqrt{2L}\to1$. The centered summands divided by $s_i$ are uniformly $O(a/\sqrt L)=O(T^{-1/2})$, so the normal limit in Section 2 applies. The first term tends to $\Phi(x)$. This bounds the minimax error from below by $\Phi(-x)-o(1)$.

## 4. Achievability with all frequencies and phases continuous

For fixed $\kappa>\kappa_*$ or any of the local sequences above, use a regular grid on each frequency band with spacing comparable to and at most $1/(TL)$. Divide each band into the ceiling of its length times $TL$ equal intervals. Use circular phase grids of comparable spacing at most $1/L$. Denote the points nearest the truth by $g_0,v_0,\alpha_0,\beta_0$ in the order $f,\nu,\phi,\theta$. The estimator tries the grids without this knowledge. Use index order to break ties and an arbitrary legal output if a list is empty.

### A. Localize the carrier

Keep every $g$ with $F_Y(g)>0.70\lambda$. With probability tending uniformly to one, the list contains $g_0$ and every retained point satisfies $|g-f|<1/(2T)$.

Indeed in the band $[0.16,0.19]$ all positive lines of orders $1\le |j|\le3$ are separated from the entire band by at least $0.001$. The negative images of all $|j|\le3$ are uniformly separated too. The discarded tail contributes at most $2e_3\lambda$. At the nearest point the carrier response divided by $\lambda$ is $J_0+o(1)$. Within $L/T$ of the truth only $O(L^2)$ points occur, with noise $o(\lambda)$, and at distance at least $1/(2T)$ there the carrier contributes at most $(2J_0/\pi+o(1))\lambda$. Farther than $L/T$ the carrier contributes $o(\lambda)$ and noise is at most $(2/A+o(1))\lambda$. Since $\limsup 2/A\le\sqrt{1-J_0^2}<0.644$, the bounds in Section 2 give the claimed strict margins.

Hence for probability estimates we need consider only the **deterministic** family $\mathcal G_f$ of $O(L)$ points within $1/(2T)$ of the true carrier. The estimator itself uses the retained list.

### B. Preserve possible aliases and screen the remaining pairs

For each retained $g$ and every grid value $v$ of the modulation frequency apply these rules.

1. Keep $(g,v)$ automatically if two distinct signed labels, including the carrier, have circular distance at most $4L/T$.
2. Otherwise keep $(g,v)$ if for some phase grid pair the noncarrier vector $u$ from Section 2 satisfies
$$
\frac{\langle Y,u\rangle}{\|u\|_2}>b_T+L^{-1/4}.
$$

For any fixed $g$ at most $O(L^4)$ choices of $v$ qualify automatically. For each of $O(K^2)$ label pairs the counting argument from Section 3 now gives $O(L^2+K)$ grid points, because the grid has spacing of order $1/(TL)$. Equal signed slopes have constant separation $\|2g\|_{\mathbb T}$.

Consider the nearest pair. If the first rule applies, it survives with certainty whenever the carrier is retained. Otherwise use its nearest-phase template. The template approximates the true truncated noncarrier signal entrywise to $O(1/L)$, by $\sum_j(1+|j|)|J_j|<\infty$. Its normalized inner product $T^{-1}\langle u,J_0\cos(2\pi f t+\phi)\rangle$ is $O(1/L)$, because the nearest grid carrier is separated from all template lines by more than $4L/T$ and $|f-g_0|\le1/(TL)$. The tail is bounded by $e_K$. Since $\|u\|_2^2/T=R+O(1/L)$ the mean of this score is
$$
\frac{\lambda\langle H,u\rangle}{\|u\|_2}=A\sqrt{RL}+O(L^{-1/2}).
$$
The normalized entries are uniformly $O(T^{-1/2})$. For fixed $\kappa>\kappa_*$ this score clears the threshold with probability tending to one. In the local window its mean is $\sqrt{2L}+x+o(1)$ while the threshold is $\sqrt{2L}+o(1)$. By the single-vector normal limit the survival probability is at least $\Phi(x)-o(1)$, also allowing for the probability that the carrier step fails. These are unconditional bounds for a deterministic nearest template.

For the analysis call a pair a match if some noncarrier signed candidate line lies within $L/T$ of a true signed line of any order $|j|\le K$. For a fixed $g$ the $O(K^2)$ comparisons have nonzero candidate slope, so again at most $O(L^4)$ values of $v$ are matches. For every nonautomatic pair outside these matches, the cross-distance bound and tail bound give a mean score of magnitude $O(L^{-1/2})$, uniformly over the phases. Over $\mathcal G_f$, the modulation grid and both phase grids there are $O(TL^4)$ tests. Their absolute noise scores are at most $b_T$ with high probability, and $O(L^{-1/2})<L^{-1/4}$ eventually.

Thus except on a uniformly vanishing event, every surviving pair belongs to a deterministic family of size $O(L^5)$ consisting of the automatic pairs and the matches over $\mathcal G_f$. This includes all exact and near collisions without imposing a nonresonance hypothesis on the true signal.

### C. Choose by the first upper sideband

Output the surviving pair maximizing $F_Y(g+v)$. Over that deterministic small family noise in this statistic is uniformly $o(\lambda)$ with high probability. For $|j|\le3$ only the positive $j=1$ line can approach $g+v$. Indeed $|g-f|<1/(2T)$, $0.031\le v\le0.043$ and $2\nu\ge0.062$. All other low lines and their negative images stay a fixed distance away.

At the nearest pair the response divided by $\lambda$ is at least $J_1-2e_3-o(1)$. At any surviving pair with $|v-\nu|>1/T$, the first sideband frequency error exceeds $1/(2T)$ and is less than $1/2$. Its response is at most $2J_1/\pi+2e_3+o(1)$ in the same units. The inequalities in Section 2 strictly separate these values. The carrier already meets its tolerance. Consequently whenever the nearest pair survives, the procedure succeeds except on an event of probability $o(1)$.

The resulting worst-case error tends to zero for each fixed $\kappa>\kappa_*$. In the local window it is at most $1-\Phi(x)+o(1)=\Phi(-x)+o(1)$, matching Section 3. The bounds are uniform even along parameter sequences approaching resonances. Setting $x=0$ gives the equality case.

## Scope and checks

The [reproduction guide](README.md) covers finite checks of the exact observed law, score moments, Bessel and scan margins, and examples of the two alias rules. The limit theorem follows from the estimates above. No efficiency guarantee or inference about physical devices is intended.
