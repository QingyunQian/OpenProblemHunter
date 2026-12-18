# Bounded variance at every fixed positive squeezing in the brickwall optical circuit

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [profile](https://github.com/QingyunQian)

Use [the model of PC-90273](https://github.com/OpenRSI-Foundation/physics-commons/issues/2654) with $L=2d$ independent alternating layers, $n=4L+4$, $k=n/2$, $P$ the left half projection, $W$ the first $k$ rows of $U=G_L\cdots G_1$ and $t=\tanh(2s)$. Each gate is independent Haar on its pair, with independent Haar phases on unmatched end sites. $B$ in the question is the upper right block of $UU^T$.

**Theorem.** For every fixed $0<s<\infty$,
$$
 \sup_{d\ge1}\operatorname{Var}\big[\tfrac12\log\det(I+\sinh^2(2s)\,BB^\dagger)\big]<\infty.
$$
Together with [Zhang and Cui, #2756](https://github.com/OpenRSI-Foundation/physics-commons/issues/2756), this gives both inequalities in the question. No uniform bound as $s\to\infty$ is claimed.

We use the conditional phase theorem of [Zhang and Cui, #2838](https://github.com/OpenRSI-Foundation/physics-commons/issues/2838), [proof §§1–3](https://github.com/DelicateNorman/pc-90273-upper/blob/5bacab64f3d2e97dde5de856c79415833f07ed4e/submission/proof.md). Their circuit estimate for the total variance treats $\sinh^2(2s)=O(L^{-1/6})$. The new step is a dimension-independent estimate for **deterministic** comparison weights in that theorem, including concentration of the weighted log determinant. A pair of scalar averaging processes determines the weights. To avoid assuming that a tilted projection obeys the same spreading law as an untilted one, we separate the circuit into dyadic segments. A separate estimate for the scalar part of a two-site block uses the precise interaction between the two averages.

Constants below may depend on the fixed $t<1$. We take $L$ sufficiently large depending on $t$, since finitely many depths have finite variance.

## 1. Circuit smoothing

Write $P_j$ for averaging on layer $j$ (including singleton blocks), $R=\sqrt L$. All matrix norms without subscripts are operator norms. Use $\|\cdot\|_F$ for the Frobenius norm and $S_p$ for Schatten norms. All comparison constants can also depend on fixed moment orders. The following estimates hold also for segments or adjoint segments of the alternating circuit.

The average of $b$ successive layers is written $A_b$, with the starting layer implicit. Its kernel is bounded by $C h_b(i,x)$, where
$$
 h_b(i,x)=(b+1)^{-1/2}\exp[-c(i-x)^2/(b+1)].
$$
A first difference on either index costs a further factor $(b+1)^{-1/2}$, one on both a factor $(b+1)^{-1}$. These statements include reflections at open ends. In fact, extend by reflection about the two outer half-integers with period $2n$. After the first pair averaging, pair centres perform a simple symmetric walk with steps of one, on alternating parity classes. A difference of adjacent sites is zero or a difference of successive allowed binomial weights. The Gaussian bounds follow by the ratio of successive binomial coefficients, bounding the central mass by $C/\sqrt{b+1}$ and absorbing the linear factor from the difference in a weaker Gaussian. Split a product in half for the mixed difference. Summing reflected images preserves these bounds for $b\le 2L$. We also use that a vector of opposite entries on each pair gains one difference at the source when averaged on subsequent layers.

For a product $V_b$ of $b$ independent layers and any fixed finite $p$,
$$
 \big\|| (V_b)_{xi}|^2\big\|_{L^p}\lesssim_p h_b(i,x).                 \tag{1}
$$
Here and below the exponent constant can decrease. We include the end convention in the argument of [Zhang and Cui, spread.md](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/31d594d7a6c2b6e78049cf15231462650b4bed16/optnoise/spread.md). A single column redistributes each incident pair mass in a uniform split. Its integer moment of order $m$ is the transition probability of $m$ labelled walkers using those same splits. On site tuples a single averaging kernel has reversible weight $\mu(x)=\prod_z n_z!$, where $n_z$ is occupancy at site $z$. Within each pair it resamples the outgoing labels with probability $a!b!/(a+b+1)!$ for a specified split into sizes $a,b$. Thus each layer is an orthogonal projection in $\ell^2(\mu)$ and $\mu$ is comparable with counting measure.

For clarity, in a two-layer product the loss of squared norm dominates a constant times the sum of the two layer Dirichlet forms on the starting function, by the triangle inequality and orthogonal projection. Those forms together dominate the nearest-neighbour grid energy on $\{1,\dots,n\}^m$, since a single label can move one edge with the others fixed with probability bounded below in terms of $m$. On this box the Nash estimate is
$$
 \|f\|_2^{2+4/m}\lesssim_m
 (\mathcal E_{\rm grid}(f)+n^{-2}\|f\|_2^2)\|f\|_1^{4/m}.
$$
Indeed reflect to the periodic box of side $2n$ and split Fourier frequencies at radius $r\in[1/n,1]$ in normalized units. The low contribution is at most $C_m r^m\|f\|_1^2$, the high at most $C_m r^{-2}\mathcal E$. Optimize, using the extra term if the desired radius is below $1/n$. Starting from a point density, the squared norm $v$ therefore decreases by at least $c_m v^{1+2/m}$ per two layers while $v>C_m n^{-m}$. This gives $v\lesssim_m (1+b)^{-m/2}$ in the range used. Apply the estimate at both ends of the product and Cauchy–Schwarz. Taking the $m$th root and interpolating with the mean Gaussian proves (1) for $p<m$.

Here are two consequences for **arbitrary deterministic Hermitian** $M$. For $B=V_b^* M V_b$ write $B^\circ$ for the block diagonal part on any disjoint neighbouring pairs, with the scalar part of each block removed. Put $w=\sqrt{b+1}$. Then
$$
 \big\|\|B^\circ\|_F\big\|_{L^8}\lesssim w^{-1/2}\|M\|_F,\qquad
 \big\|\sum_{i\ne j}|B_{ij}|^4\big\|_{L^2}\lesssim w^{-1}\|M\|_{S_4}^4 .             \tag{2}
$$
They also hold conditionally for independent $M$.

For the off-diagonal part of $M$, insert independent uniform phases at the output. The eighth norm squared of any entry, including diagonal, is at most
$$
 C\sum_{x,y} h_b(i,x)h_b(j,y)|M_{xy}|^2 .
$$
Indeed the phase polynomial has degree two with different indices. Randomly bipartition its indices and retain directed terms from one part to the other. Their average is one fourth of the original sum. Two applications of the eighth-moment inequality for independent phases bound the retained eighth norm by a constant times its coefficient Euclidean norm. Use (1) and Minkowski. For the local estimate sum over adjacent entries and diagonals, using $\sum_i h_b(i,x)h_b(i+e,y)\lesssim1/w$ for $|e|\le1$. For the global estimate use Minkowski in $L^2$, square and sum over all pairs. With $H=(h_b(i,x))$ and $J=(|M_{xy}|^2\mathbf1_{x\ne y})$ this costs $\|H J H^T\|_F^2$. In fact
$$
 \|HJ\|_F^2\lesssim w^{-1}\sum_y(\sum_x|M_{xy}|^2)^2 .
$$
This suffices since $\|H\|\lesssim1$ and $\sum_y (M^*M)_{yy}^2\le\|M\|_{S_4}^4$.


For the diagonal part $m$ use a martingale revealing the circuit from the input, as in [entry.md](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/31d594d7a6c2b6e78049cf15231462650b4bed16/optnoise/entry.md). Its mean is the heat average on the diagonal. Put $a_i=w^{-1}\sum_x e^{-|x-i|/w}m_x^2$. The eighth norm squared of a centred entry is at most
$$
 C e^{-c(i-j)^2/w^2}a_i/w.                                        \tag{3}
$$
Indeed after $r$ layers the next single-gate difference is the contraction of the two incident columns against the randomly conjugated traceless part of the remaining averaged diagonal on that gate. Denote its half-difference by $z_{r,y}$ for gate position $y$. By (1), summing squared eighth norms of the martingale differences costs at most
$$
 C\sum_{0\le r<b,y} z_{r,y}^2 (r+1)^{-1}
    e^{-c((i-y)^2+(j-y)^2)/(r+1)}.
$$
Here we use $\|\sum D_i\|_8^2\le C\sum\|D_i\|_8^2$ for martingale differences, also valid in Hilbert space by expanding $\|X+D\|^8$ conditionally and using Hölder. Extract the Gaussian in (3) with a smaller constant. For $r<b/2$, the first difference kernel bound gives $z_{r,y}^2\lesssim w^{-2} e^{|y-i|/w}a_i$. Summing over $y$ costs $O(\sqrt{r+1})$. For $r\ge b/2$ the remaining weight is at most $Cw^{-2}e^{-|y-i|/w}$. The weighted sum of $z_{r,y}^2$ over the entire averaging evolution is $O(w a_i)$. To see this, on replacing $u\pm z$ by $u$, the loss in the squared norm weighted by $e^{-|x-i|/w}$ is at least $c e^{-|y-i|/w}z^2$ minus $C/w^2$ times that pair's weighted squared norm, by Young's inequality. Iterate for at most $w^2$ steps. This proves (3). For adjacent diagonal differences the deterministic mean has square $O(w^{-2}a_i)$ by kernel smoothing. Sum (3) locally and its square globally, using $\sum a_i^2\lesssim\sum m_i^4$. This proves (2), with $b=0$ handled directly.

## 2. Two coupled scalar profiles

Put $\epsilon=t^2$, $R=\sqrt L$. For $0\le x,y,z\le1$ define
$$
 M_z(x,y)=
 \frac{x/(1-\epsilon zx)+y/(1-\epsilon zy)}
      {1/(1-\epsilon zx)+1/(1-\epsilon zy)} .
$$
Its value is between the inputs. As a function of $z$ it increases from their arithmetic mean to their quasi-arithmetic mean with generator $\phi(x)=x/(1-\epsilon x)$. Indeed $M_z$ is the quasi-arithmetic mean with generator $x/(1-\epsilon zx)$, as follows by substitution.

Construct profiles $u_j,p_j$ on wires just after layer $j$, in $[0,1]$. On each pair of layer $j$ take
$$
 u_j=M_{p_{j-1}}(u_{j-1}^{(1)},u_{j-1}^{(2)}),\qquad
 p_{j-1}=M_{u_j}(p_j^{(1)},p_j^{(2)}).
$$
Each output of a mean is repeated on its pair. Singletons copy through. Impose $p_L=\operatorname{diag}P$ and $u_0=p_0$. Existence follows by applying Brouwer on the cube of trial $p$'s constant on each required pair. Compute $u$ forwards from the trial data, then a new $p$ backwards. Uniqueness is unnecessary. Both profiles are nonincreasing in site index since averaging disjoint ordered pairs preserves this property.

### Smoothing with arbitrary parameters

For **any** sequence of these alternating mean operations on data in $[0,1]$ with arbitrary parameters in $[0,1]$, after $m$ steps the neighbouring differences are $O((1+m)^{-1/2})$ in supremum norm, with constants depending only on the fixed squeezing. Here are the complete details showing why dependence between the two evolutions introduces no extra regularity assumption.

Let $\bar{A}_k$ denote the single-step nearest-neighbor Markov averaging matrix at step $k$. By iteration of the two bounding means over any $b$ steps starting from $f \in [0,1]$, the resulting value at site $i$ lies between $(A_b f)_i$ and $\phi^{-1}((A_b\phi(f))_i)$. Both endpoints are convex averages of $f$ with probability weights comparable to the heat row $A_b(i,\cdot)$: the second endpoint follows by differentiating wrt $f$ (and by the Radon--Nikodym reweighting $1/(1-\epsilon f)$ normalized to total mass $1$), which bounds the density ratio relative to $A_b(i,\cdot)$ above and below by positive constants depending only on the fixed squeezing. Hence the actual value at $i$ admits a probability representation $\sum_\ell \mu_i(\ell) f(\ell)$ dominating $c_1 A_b(i,\cdot)$ for a fixed $c_1 \in (0,1]$ depending only on the squeezing.

**Exact forcing identity.** At a single step $k$, write $p_i := (\bar{A}_k f_k)_i = \sum_\ell w_{i,\ell} f_{k,\ell}$ for the linear nearest-neighbor average (with $\sum_\ell w_{i,\ell} = 1$, supported on neighboring sites at distance $\le 1$). Expanding $\phi(f_{k,\ell})$ around $p_i$ to second order gives
$$
 \phi(f_{k,\ell}) = \phi(p_i) + \phi'(p_i)(f_{k,\ell} - p_i) + R_2(p_i, f_{k,\ell}), \qquad |R_2(p_i, f_{k,\ell})| \le \tfrac12 \|\phi''\|_{L^\infty([0,1])}|f_{k,\ell}-p_i|^2.
$$
Multiplying by $w_{i,\ell}$ and summing over $\ell$ annihilates the linear term $\sum_\ell w_{i,\ell}(f_{k,\ell} - p_i) = 0$. Since $\sum_\ell w_{i,\ell}|f_{k,\ell} - p_i|^2 = \frac{1}{2}\sum_{\ell,\ell'} w_{i,\ell}w_{i,\ell'}|f_{k,\ell} - f_{k,\ell'}|^2 \le \frac{1}{2}\|\nabla f_k\|_\infty^2$, applying $\phi^{-1}$ and the mean value theorem (with $\inf_{[0,1]}\phi' > 0$ and $\|\phi''\|_{L^\infty([0,1])} < \infty$ at fixed squeezing) yields the exact forcing decomposition
$$
 f_{k+1} = \bar{A}_k f_k + q_k, \qquad \|q_k\|_\infty \le C_0 \|\nabla f_k\|_\infty^2.
$$

**Explicit Hölder coupling modulus $(\kappa, D, \eta)$.** Write $\omega_m(r) := \max_{|i-i'|\le r}|f_m(i) - f_m(i')|$ for positive integer $r$. Given $|i - i'| \le r$ and block length $b = \lceil C_3 r^2 \rceil$, Section 1 gives $\|A_b(i,\cdot) - A_b(i',\cdot)\|_{\ell^1} \le C_1 r/\sqrt{b}$, so fixing $C_3 := \lceil 4 C_1^2 \rceil$ ensures $\sum_\ell \min(A_b(i,\ell), A_b(i',\ell)) \ge 1 - \frac{1}{2} C_1 r/\sqrt{b} \ge \frac{3}{4}$. Since the representations $\mu_i, \mu_{i'}$ of the $b$-step update from time $m-b$ to $m$ both dominate $c_1 A_b$, their overlap satisfies
$$
 \kappa := \sum_\ell \min\big(\mu_i(\ell), \mu_{i'}(\ell)\big) \ge \frac{3}{4} c_1 > 0,
$$
depending only on the fixed squeezing. Couple $(\ell, \ell')$ identically on mass $\kappa$ (contributing $0$ to $|f_{m-b}(\ell) - f_{m-b}(\ell')|$) and independently on the remaining mass $1-\kappa$. By the Gaussian tail bound of Section 1, $\mathbb{E}[|\ell - \ell'|] \le C_2 r$ for a fixed constant $C_2$ (as $|\ell - \ell'| \le |\ell - i| + r + |i' - \ell'|$ and $\sqrt{b} \lesssim r$). For any integer $D \ge 2$, chaining each unequal pair along intervals of length $\le Dr$ bounds $|f_{m-b}(\ell) - f_{m-b}(\ell')| \le (1 + |\ell - \ell'|/(Dr))\,\omega_{m-b}(Dr)$, so
$$
 \omega_m(r) \le \Bigl(1 - \kappa + \frac{C_2}{D}\Bigr)\omega_{m-b}(Dr) \le (1 - \kappa/2)\,\omega_{m-b}(Dr)
$$
upon fixing $D := \max\bigl(2, \lceil 2 C_2/\kappa \rceil\bigr)$. Iterating with $r_s = D^s r$ and $b_s = \lceil C_3 D^{2s} r^2 \rceil \le (C_3+1) D^{2s} r^2$, we can complete $K$ blocks whenever $\sum_{s=0}^{K-1} b_s \le m$, which holds for $K = \lfloor \log_D(\sqrt{c_4(m+1)}/r) \rfloor$ with $c_4 := (D^2-1)/(C_3+1)$ whenever $r \le \sqrt{c_4(m+1)}$. Since $\omega_0 \le 1$, this yields
$$
 \omega_m(r) \le (1 - \kappa/2)^K \le C_{\mathrm{Hol}}\Bigl(\frac{r}{\sqrt{m+1}}\Bigr)^{\eta}, \qquad \eta := \frac{\log\big((1 - \kappa/2)^{-1}\big)}{\log D} \in (0, 1),
$$
with $C_{\mathrm{Hol}} := \max(1, c_4^{-\eta/2})(1-\kappa/2)^{-1}$ (and trivially true when $r > \sqrt{c_4(m+1)}$ because $\omega_m \le 1$).

**Duhamel gradient bootstrap.** Let $A := \max_{0 \le m \le L} \sqrt{m+1}\|\nabla f_m\|_\infty$ over all times in the finite evolution, and fix a maximizing time $m$. By the Hölder estimate at $r=1$,
$$
 \frac{A}{\sqrt{m+1}} = \|\nabla f_m\|_\infty \le \omega_m(1) \le C_{\mathrm{Hol}}(m+1)^{-\eta/2} \implies m + 1 \ge \Bigl(\frac{A}{C_{\mathrm{Hol}}}\Bigr)^{2/(1-\eta)}.
$$
Split off the last $b$ layers with integer $1 \le b \le m/2$, and write $\bar{A}_{k,m}$ for the linear transition kernel from step $k$ to $m$. Iterating the exact forcing identity $f_{k+1} = \bar{A}_k f_k + q_k$ gives Duhamel's formula
$$
 \nabla f_m = \nabla\big(\bar{A}_{m-b,m} f_{m-b}\big) + \sum_{k=m-b}^{m-1} \nabla\big(\bar{A}_{k+1,m} q_k\big).
$$
By Section 1, the zero-sum spatial difference kernel $\nabla \bar{A}_{m-b,m}(i,\cdot)$ has $\ell^1$ norm $O(b^{-1/2})$ and Gaussian tail on scale $\sqrt{b}$, so subtracting $f_{m-b}(i)$ gives $\|\nabla(\bar{A}_{m-b,m} f_{m-b})\|_\infty \le C_5 b^{-1/2} \omega_{m-b}(\sqrt{b})$. Likewise $\|\nabla \bar{A}_{k+1,m}\|_{\ell^\infty\to\ell^\infty} \le C_5 (m-k)^{-1/2}$ (bounded by $C_5$ at $k=m-1$). Since $k \ge m - b \ge m/2$, we have $m-b+1 \ge (m+1)/2$, $\|\nabla f_k\|_\infty \le A/\sqrt{k+1} \le \sqrt{2}\,A/\sqrt{m+1}$, and $\|q_k\|_\infty \le 2 C_0 A^2/(m+1)$. Applying the Hölder estimate to $f_{m-b}$ and summing $(m-k)^{-1/2}$ over $k=m-b,\dots,m-1$ gives
$$
 \frac{A}{\sqrt{m+1}} \le C_6\, b^{-1/2}\Bigl(\frac{\sqrt{b}}{\sqrt{m+1}}\Bigr)^{\eta} + C_7\, \frac{\sqrt{b}\, A^2}{m+1},
$$
where $C_6 := 2^{\eta/2} C_5 C_{\mathrm{Hol}}$ and $C_7 := 4 C_0 C_5$. Set $c := (4 C_7)^{-2} > 0$ and $b := \lfloor c(m+1)/A^2 \rfloor$. If $A \ge A_{\max}$ with $A_{\max} > 0$ chosen large enough that
$$
 A_{\max}^2 \ge 4 c, \qquad c\, C_{\mathrm{Hol}}^{-2/(1-\eta)} A_{\max}^{2\eta/(1-\eta)} \ge 2, \qquad 2^{(1-\eta)/2} C_6\, c^{-(1-\eta)/2} A_{\max}^{-\eta} \le \frac{1}{4},
$$
then (i) $m + 1 \ge (A/C_{\mathrm{Hol}})^{2/(1-\eta)} \ge 2$ gives $m \ge 1$, so $b \le c(m+1)/A^2 \le \frac{1}{4}(m+1) \le m/2$, and (ii) $c(m+1)/A^2 \ge 2$, so $b \ge \frac{1}{2} c(m+1)/A^2 \ge 1$. Substituting this $b$ bounds the second term by $C_7\sqrt{c}\,\frac{A}{\sqrt{m+1}} = \frac{1}{4}\frac{A}{\sqrt{m+1}}$ and the first term by $2^{(1-\eta)/2} C_6 c^{-(1-\eta)/2} A^{-\eta} \frac{A}{\sqrt{m+1}} \le \frac{1}{4}\frac{A}{\sqrt{m+1}}$, yielding $\frac{A}{\sqrt{m+1}} \le \frac{1}{2}\frac{A}{\sqrt{m+1}}$, a contradiction. Thus $A \le A_{\max}$, proving the smoothing assertion.

**Forward bound $\sup_j \|\nabla d_j\|_\infty \lesssim 1/R$.** Since $u_0$ sits at backward depth $m \asymp L \asymp R^2$, smoothing gives $\|\nabla u_0\|_\infty \le A_{\max}/\sqrt{L+1} \lesssim 1/R$. For the forward evolution $d_j$ ($0 \le j \le L$), let $M_j := \max_{0 \le k \le j} \|\nabla d_k\|_\infty$. By Section 1, linear averaging preserves Lipschitz bounds up to a fixed factor $C_{\mathrm{lin}}$, and Duhamel with the gradient kernel over $j$ steps adds at most $C_8 \sqrt{j}\, M_j^2$. Fix $C' := 2 C_{\mathrm{lin}} A_{\max}$ and $c' > 0$ small enough that $C_8 \sqrt{c'}\, C'^2 \le \frac{1}{2} C'$. For $0 \le j \le c' L$ (so $\sqrt{j} \le \sqrt{c'} R$), induction on $j$ maintains $M_j \le C'/R$. For $j > c' L$, applying the smoothing assertion directly to the forward alternating-mean evolution gives $\|\nabla d_j\|_\infty \le A_{\max}/\sqrt{j+1} \le A_{\max}/\sqrt{c' L} \lesssim 1/R$. Monotonicity preserves $[0,1]$-bounds and gives total variation at most one.

### Cancellation identities

Set $d_j=1-\epsilon u_j$ and $q_j=p_j/(1-\epsilon u_jp_j)$. Write
$m=P_jd_{j-1}$, $e=d_{j-1}-m$, $h=P_jq_j$. On each pair the equations are equivalently
$$
 d_j=m-e^2\frac{p_{j-1}}{1-(1-m)p_{j-1}},\qquad
 h=\frac{p_{j-1}}{1-(1-d_j)p_{j-1}},\qquad
 q_{j-1}=\frac h{1+(d_{j-1}-d_j)h}.
$$
In particular, componentwise and uniformly,
$$
 d_j=m-e^2 h+O(e^4),\qquad q_{j-1}=h-e h^2+O(|e|^3).             \tag{4}
$$
The quadratic terms cancel in the second expansion. Also $q_L=\operatorname{diag}(P)/d_L$ and $q_0=(1-d_0)/(t^2-(1-d_0)^2)$. We have
$$
 1-t^2\le d_j\le1,\quad
 \|\nabla d_j\|_\infty\lesssim1/R,\quad
 \|\nabla d_j\|_p\lesssim R^{1/p-1},\quad \|\nabla q_j\|_2\lesssim1 .       \tag{5}
$$
Here $1\le p\le\infty$ in the gradient bound. The last assertion follows from monotonicity of both inputs in the formula for $q_j$ and their bounded ranges.

## 3. Random tilted compressions

Let $W_j$ denote the first $k$ rows of $G_L\cdots G_{j+1}$, so $W_L$ selects the left half. Put
$$
 D_j=\operatorname{diag}d_j,\qquad
 K_j=W_j^*(W_jD_jW_j^*)^{-1}W_j.
$$
These matrices have norm at most $1/(1-t^2)$. We need
$$
 \sup_j\big\|\|K_j^\circ\|_F\big\|_{L^8}\lesssim1,\qquad
 \big\|\sum_{i\ne l}|(K_0)_{il}|^4\big\|_{L^2}\lesssim1.                          \tag{6}
$$
The circle can use any one matching. Split the suffix of length $b=L-j$ after $a$ layers, writing $V_a=G_{j+a}\cdots G_{j+1}$. Compare $V_a^* K_{j+a}V_a$ at $a=0,1,2,4,\ldots$ up to $b$, including the last shorter interval. The final approximation $V_b^*K_LV_b$ can be treated directly. For its step part, the martingale above has $|z_{r,y}|\lesssim (b-r)^{-1/2}\exp(-c(y-k)^2/(b-r))$. The squared eighth norm of a centred entry is then bounded by
$$
 C(b+1)^{-1/2}\exp[-c((i-k)^2+(l-k)^2)/(b+1)] .
$$
Indeed sum $\sqrt{\min(r+1,b-r)}/((r+1)(b-r))$ over $r$. For the actual diagonal $P/d_L$, split off the jump at the cut with its actual magnitude. The remaining continuous-across-the-cut diagonal has gradient $\ell^2$ norm $O(R^{-1/2})$ and supremum gradient $O(1/R)$. These bounds persist under averaging up to constants. In the same martingale estimate, the supremum over entries of the squared eighth norm of its noise is $O(\sqrt{b+1}/R^2)$ and the sum over entries at fixed offset $i-l$ is
$O(\sqrt{b+1}/R)\exp[-c(i-l)^2/(b+1)]$, using the gradient bounds and summing $(r+1)^{-1/2}$. These imply both required estimates, including the local mean differences. For $b=0$ use (5) and the single jump.

Each successive difference is $V_a^* M V_a$ with $M$ independent of $V_a$. Write $B=G_{j+a'}\cdots G_{j+a+1}$ for the next segment, $a'-a\le a+1$, and $w=\sqrt{a+1}$. By the inverse difference identity,
$$
 \|M\|_{S_p}\lesssim\|B D_{j+a} B^*-D_{j+a'}\|_{S_p}\quad(p=2,4).
$$
For $p=2,4$ the eighth norm in probability of the right side is at most
$$
 C\, R^{1/p}(w/R).                           \tag{7}
$$

**Proof of the commutator Schatten estimate.** For a segment $B$ of length $\le w^2$ and any real diagonal matrix $D_f = \operatorname{diag} f$, we claim
$$
 \big\|\|[B, D_f]\|_{S_p}\big\|_{L^8} \lesssim w\|\nabla f\|_p \qquad (p \in \{2,4\}).
$$
Partition the wire lattice into disjoint contiguous intervals $I_k$ of length $q := \lceil w \rceil$, and let $\Pi_{I_k}$ be the coordinate projection onto $I_k$. Decompose $[B, D_f] = \sum_{r \in \mathbb{Z}} T_r$ by signed block offset $r$, where $T_r := \sum_k T_{r,k}$ and $T_{r,k} := \Pi_{I_k} [B, D_f] \Pi_{I_{k+r}}$. For each fixed $r$, the blocks $\{T_{r,k}\}_k$ have pairwise orthogonal ranges and pairwise orthogonal supports, so $\|T_r\|_{S_p}^p = \sum_k \|T_{r,k}\|_{S_p}^p$. Let $J_{k,r}$ be the minimal contiguous interval containing $I_k \cup I_{k+r}$ (of length $\le (2+|r|)q$), and choose a constant $c_{k,r}$ equal to $f$ at one endpoint of $J_{k,r}$. Since $c_{k,r} I$ commutes with $B$, we may replace $f$ by $f - c_{k,r}$ inside $T_{r,k}$: setting $B_{k,r} := \Pi_{I_k} B \Pi_{I_{k+r}}$ and $\Delta_{k,r} := \max_{x \in J_{k,r}} |f(x) - c_{k,r}|$, we obtain
$$
 \|T_{r,k}\|_{S_p} \le 2\Delta_{k,r} \|B_{k,r}\|_{S_p}, \qquad \Delta_{k,r} \le \sum_{x \in J_{k,r}} |(\nabla f)(x)| \le \big((2+|r|)q\big)^{1-1/p} \|\nabla f\|_{\ell^p(J_{k,r})}.
$$
Since $\|B_{k,r}\| \le \|B\| \le 1$ and $p \in \{2,4\}$, Schatten interpolation yields $\|B_{k,r}\|_{S_p}^p \le \|B_{k,r}\|^{p-2} \|B_{k,r}\|_{S_2}^2 \le \|B_{k,r}\|_{S_2}^2$, hence $\|T_r\|_{S_p}^p \le 2^p \sum_k \Delta_{k,r}^p \|B_{k,r}\|_{S_2}^2$. For both $p=2$ and $p=4$, $8/p \ge 2 \ge 1$, so Minkowski's inequality in $L^{8/p}$ gives
$$
 \big\|\|T_r\|_{S_p}\big\|_{L^8}^p = \big\|\|T_r\|_{S_p}^p\big\|_{L^{8/p}} \le 2^p \sum_k \Delta_{k,r}^p \big\|\|B_{k,r}\|_{S_2}^2\big\|_{L^4}.
$$
By (1) applied to the squared Frobenius norm $\|B_{k,r}\|_{S_2}^2$, $\big\|\|B_{k,r}\|_{S_2}^2\big\|_{L^4} \lesssim q e^{-cr^2}$. Since each edge of $\nabla f$ belongs to at most $2+|r|$ spans $J_{k,r}$, summing over $k$ yields $\big\|\|T_r\|_{S_p}\big\|_{L^8}^p \lesssim q^p (2+|r|)^p e^{-cr^2} \|\nabla f\|_p^p$. Taking $p$-th roots and summing over $r \in \mathbb{Z}$ by the triangle inequality in $L^8(S_p)$ proves $\big\|\|[B, D_f]\|_{S_p}\big\|_{L^8} \lesssim q\|\nabla f\|_p \asymp w\|\nabla f\|_p$.

**Three-term proof of (7).** Since $B$ is a product of local co-isometries, $B B^* = I$, so $B D_{j+a} B^* - D_{j+a} = [B, D_{j+a}] B^*$. Let $D_{j+a}^{\mathrm{heat}} := \mathbb{E}[B D_{j+a} B^*]$ denote the diagonal matrix obtained by linear heat evolution of $d_{j+a}$ over the $a'-a$ steps. Decompose
$$
 B D_{j+a} B^* - D_{j+a'} = [B, D_{j+a}] B^* + \bigl(D_{j+a} - \mathbb{E}[B D_{j+a} B^*]\bigr) + \bigl(D_{j+a}^{\mathrm{heat}} - D_{j+a'}\bigr).
$$
1. *Random commutator term:* Since $\|B^*\| \le 1$ and $\|\nabla d_{j+a}\|_p \le O(R)^{1/p} \|\nabla d_{j+a}\|_\infty \lesssim R^{1/p}/R$ by Section 2, the commutator Schatten estimate gives $\big\|\|[B, D_{j+a}] B^*\|_{S_p}\big\|_{L^8} \lesssim R^{1/p}(w/R)$.
2. *Deterministic expectation term:* Writing $D_{j+a} - \mathbb{E}[B D_{j+a} B^*] = -\mathbb{E}[[B, D_{j+a}] B^*]$ and applying Jensen's inequality in $S_p$ bounds this deterministic term by $\mathbb{E}\|[B, D_{j+a}]\|_{S_p} \le \big\|\|[B, D_{j+a}]\|_{S_p}\big\|_{L^8} \lesssim R^{1/p}(w/R)$.
3. *Deterministic nonlinear-forcing drift term:* Summing the $O(\|\nabla d_k\|_\infty^2) = O(R^{-2})$ per-step error in (4) over $a'-a \le w^2$ steps gives $\|D_{j+a}^{\mathrm{heat}} - D_{j+a'}\|_\infty \lesssim w^2 R^{-2}$, hence $\|D_{j+a}^{\mathrm{heat}} - D_{j+a'}\|_{S_p} \lesssim R^{1/p}(w/R)^2 \le R^{1/p}(w/R)$ (as $w \lesssim R$).

Combining these three terms with (5) proves (7).

Apply (2) to each successive difference. In the two norms of (6), taking the fourth root for the global sum, the resulting bounds are $C(w/R)^{1-1/p}$ for $p=2,4$, respectively. These are summable on the dyadic scales. This proves (6).


## 4. Controlling the scalar parts

Write $Z_j=\operatorname{diag} K_j-q_j$ as a vector, and let $B_j=\|\|Z_j\|_2\|_{L^4}$. This is finite for finite $L$. We prove a dimension-free bound by a backward recursion. Condition on the suffix strictly after gate layer $j$, write $g=G_j$, $K=K_j$, and put
$$
 X=g\,\operatorname{diag}(e)\,g^*,\quad H=\operatorname{diag}(h),
 \quad C=\operatorname{diag}(e^2)H,\quad \Delta=X+C+\operatorname{diag}(m-d_j-e^2 h),\quad
 Y=(I+K\Delta)^{-1}K .
$$
Then $K_{j-1}=g^*Yg$ by the inverse identity. Write $\alpha_j=C_2/R$ with $C_2$ large fixed so that $\|e\|_\infty\le\alpha_j$ and $\|e\|_2\le \sqrt R\,\alpha_j$. Denote the pair-block restriction of $K-H$ by $J$. Its Frobenius norm has fourth norm $O(1+B_j)$ by (5),(6).

Expand
$$
 Y=K-KXK+K(XKX-C)K+E_3,\qquad
 \|E_3\|_F\lesssim\sqrt R\,\alpha_j^3 .                          \tag{8}
$$
This follows from the norm-convergent geometric series, using the Frobenius bound on one input. Write $\mathcal{F}_j$ for the $\sigma$-algebra generated by the suffix layers $> j$. Conditionally on $\mathcal{F}_j$, independent traceless rotations have mean zero, and $X H X=C$, so the conditional expectation of $XKX-C$ has Frobenius norm $\le \alpha_j^2\|J\|_F$.

**Self-contained $L^4$ Hilbert-space martingale inequality.** Before proving (9) and (10), we record an elementary $L^4$ inequality for any martingale difference sum $S_M = \sum_{m=1}^M \zeta_m$ in a Hilbert space $(\mathcal{H}, \|\cdot\|)$ with respect to a filtration $(\mathcal{G}_m)$ (i.e. $\mathbb{E}[\zeta_m \mid \mathcal{G}_{m-1}] = 0$). Writing $S_m = S_{m-1} + \zeta_m$ and expanding $\|S_m\|^4 = (\|S_{m-1}\|^2 + 2\langle S_{m-1}, \zeta_m\rangle + \|\zeta_m\|^2)^2$, the term $4\|S_{m-1}\|^2\langle S_{m-1},\zeta_m\rangle$ has conditional mean zero, while
$$
 4\langle S_{m-1},\zeta_m\rangle^2 + 2\|S_{m-1}\|^2\|\zeta_m\|^2 + 4\|\zeta_m\|^2\langle S_{m-1},\zeta_m\rangle \le 8\|S_{m-1}\|^2\|\zeta_m\|^2 + 2\|\zeta_m\|^4
$$
by Cauchy--Schwarz and $4\|S_{m-1}\|\|\zeta_m\|^3 \le 2\|S_{m-1}\|^2\|\zeta_m\|^2 + 2\|\zeta_m\|^4$. Taking expectations and summing from $m=1$ to $k \le M$ yields
$$
 \mathbb{E}\|S_k\|^4 \le 8\sum_{m=1}^k \mathbb{E}\big[\|S_{m-1}\|^2\|\zeta_m\|^2\big] + 3\sum_{m=1}^k \mathbb{E}\|\zeta_m\|^4 \le 8 U V + 3 V^2,
$$
where $U := \max_{1 \le m \le M} (\mathbb{E}\|S_m\|^4)^{1/2}$ and $V := \sum_{m=1}^M \|\zeta_m\|_{L^4(\mathcal{H})}^2$ (using Cauchy--Schwarz on each term and $\sum_m \|\zeta_m\|_{L^4(\mathcal{H})}^4 \le V^2$). Maximizing over $k$ gives $U^2 \le 8 U V + 3 V^2$, so $U \le (4+\sqrt{19})V \le 9 V$, i.e.,
$$
 \Big\|\sum_{m=1}^M \zeta_m\Big\|_{L^4(\mathcal{H})}^2 \le 9 \sum_{m=1}^M \|\zeta_m\|_{L^4(\mathcal{H})}^2.
$$
In particular, if $F(g_1,\dots,g_M) \in \mathcal{H}$ is a conditionally centred function ($\mathbb{E}[F \mid \mathcal{F}_j] = 0$) of independent variables $g_1,\dots,g_M$ given $\mathcal{F}_j$, and changing $g_a$ to an independent copy $\tilde{g}_a$ changes $F$ by at most $D_a$ ($\mathcal{F}_j$-measurable), then exposing $g_1,\dots,g_M$ sequentially defines martingale differences $\zeta_a := \mathbb{E}[F \mid \mathcal{F}_j, g_1,\dots,g_a] - \mathbb{E}[F \mid \mathcal{F}_j, g_1,\dots,g_{a-1}]$ with $\|\zeta_a\|_{\mathcal{H}} \le D_a$. Applying the inequality conditionally on $\mathcal{F}_j$ gives $\mathbb{E}[\|F\|_{\mathcal{H}}^4 \mid \mathcal{F}_j]^{1/2} \le 9\sum_{a=1}^M D_a^2$, and taking the $L^2(\mathcal{F}_j)$ norm yields
$$
 \|F\|_{L^4(\mathcal{H})}^2 \le 9 \Big\|\sum_{a=1}^M D_a^2\Big\|_{L^2}.
$$

**Derivation of (9).** Let $v$ be any real vector of test values on input wires of layer $j$, with $v_0 = P_j v$ and $v_1 = v - v_0$. Decompose $Z_{j-1} - P_j Z_j = b_j + c_j + \xi_j$, where $b_j := P_j\mathbb{E}[Z_{j-1}-P_j Z_j \mid \mathcal{F}_j]$, $c_j := (I-P_j)\mathbb{E}[Z_{j-1}-P_j Z_j \mid \mathcal{F}_j]$, and $\xi_j := Z_{j-1} - \mathbb{E}[Z_{j-1} \mid \mathcal{F}_j]$.
- Testing the diagonal of $g^* Y g$ against $v_0$, the rotations $g_a$ commute with the block-constant vector $v_0$, so the leading term cancels against $P_j Z_j$, leaving $\mathbb{E}[\langle v_0, Z_{j-1} - P_j Z_j\rangle \mid \mathcal{F}_j]$ bounded in magnitude by $C\|v_0\|_2(\alpha_j^2\|J\|_F + \sqrt{R}\,\alpha_j^3)$ (the cubic term arising from the $O(|e|^3)$ correction in (4) and $O(e^4)$ in (8)).
- Testing against $v_1$, the linear $K$ term averages to zero. Replacing both $K$'s by $H$ in $-KXK$ gives $-\langle v_1, e h^2\rangle$, which cancels the linear term in $Z_{j-1}$. For the remaining quadratic error, in block $a$ only $X_a$ contributes to the conditional expectation (since $g_a v_{1,a} g_a^*$ is centred and the other blocks are independent; vectors in matrix products denote diagonal matrices). Replacing the two diagonal blocks costs $C\alpha_j\|v_1\|_2\|J\|_F$, while the remaining terms cost $C\sqrt{R}\,\alpha_j^2\|v_1\|_2$ by (8) and the higher-order corrections.

Taking $\sup_{\|v\|_2 \le 1}$ conditionally on $\mathcal{F}_j$, then taking $L^4$ norms with $B_j := \|Z_j\|_{L^4(\ell^2)}$ and $\|\|J\|_F\|_{L^4} \lesssim 1 + B_j$, proves
$$
 \|b_j\|_{L^4(\ell^2)}\lesssim\alpha_j^2(1+B_j)+\sqrt R\,\alpha_j^3,\qquad
 \|c_j\|_{L^4(\ell^2)}\lesssim\alpha_j(1+B_j)+\sqrt R\,\alpha_j^2.
                                                                    \tag{9}
$$

**Derivation of (10).** Fix $i < j$, set $r = j - i$, and let $A = P_{i+1}\cdots P_{j-1}$ carry $\xi_j$ back to level $i$. By Section 1, the columns of $A$ have $\ell^2$ norm $O(r^{-1/4})$ and neighbouring column differences have $\ell^2$ norm $O(r^{-3/4})$. We claim
$$
 \|A\xi_j\|_{L^4(\ell^2)}^2\lesssim
 r^{-3/2}(1+n\alpha_j^2)+r^{-1/2}R\alpha_j^2 .                   \tag{10}
$$
To prove (10), condition on $\mathcal{F}_j$ first and expose the independent gates $\{g_a\}$ within layer $j$. Changing a single gate $g_a$ to $\tilde{g}_a$ alters $A\xi_j$ through two terms:
1. Changing $g_a$ inside $Y$ alters $Y$ by a rank-at-most-two matrix of trace norm $O(|e_a|)$ (by the inverse identity), where $|e_a|$ is the absolute half-difference on block $a$. Unitary conjugation preserves trace norm, and taking the diagonal produces a vector of $\ell^1$ norm $O(|e_a|)$, so multiplying by $A$ gives an $\ell^2$ change bounded by $(\max_\ell \|A e_\ell\|_2)\cdot O(|e_a|) = O(r^{-1/4}|e_a|)$.
2. With $Y$ held fixed, changing the outer conjugation $g_a^* Y g_a$ alters only the two diagonal entries of block $a$ while preserving their trace, so the two sites shift by equal and opposite amounts of magnitude $O(\|Y_{aa}^\circ\|_F) = O(\|K_{aa}^\circ\|_F + \alpha_j)$ (since $\|Y - K\| \lesssim \alpha_j$). Multiplying by $A$ pairs this difference against neighbouring column differences of $A$, costing at most $C r^{-3/4}(\|K_{aa}^\circ\|_F + \alpha_j)$. Singleton wires contribute zero.

Applying the conditional bounded-difference $L^4$ inequality with $D_a = C r^{-1/4}|e_a| + C r^{-3/4}(\|K_{aa}^\circ\|_F + \alpha_j)$ (measurable wrt $\mathcal{F}_j$), and summing over $a$ before taking the $L^2(\mathcal{F}_j)$ norm, gives
$$
 \|A\xi_j\|_{L^4(\ell^2)}^2 \lesssim r^{-1/2}\Big\|\sum_a |e_a|^2\Big\|_{L^2} + r^{-3/2}\Big(\Big\|\sum_a \|K_{aa}^\circ\|_F^2\Big\|_{L^2} + n\alpha_j^2\Big).
$$
Since $\sum_a |e_a|^2 \lesssim R \alpha_j^2$ and $\sum_a \|K_{aa}^\circ\|_F^2 \le \|K^\circ\|_F^2$, whose $L^2$ norm is $O(1)$ by (6), this proves (10).

The $O(|e|^3)$ correction in (4) has Euclidean norm $O(\sqrt R\,\alpha_j^3)$ and is covered in (9), as is the $O(e^4)$ diagonal correction in (8).

**Schur's test and backward $\delta L$ induction.** Iterating backward from $Z_L = 0$ gives $Z_i = \sum_{j=i+1}^L A_{i,j}(b_j + c_j + \xi_j)$, where $A_{i,j} = P_{i+1}\cdots P_{j-1}$ (with $A_{i,i+1} = I$). Because $A_{i,j}$ is deterministic, $\{A_{i,j}\xi_j\}_{j=L}^{i+1}$ is a reverse martingale difference sequence in $\ell^2$ for the filtration $\{\mathcal{F}_j\}$ (as $j$ decreases from $L$ to $i+1$). Applying the $L^4$ Hilbert-space martingale inequality and (10) with $n = O(R^2)$, $\alpha_j \lesssim 1/R$, $\sum_{r=1}^L r^{-3/2} \lesssim 1$, and $\sum_{r=1}^L r^{-1/2} \lesssim \sqrt{L} \lesssim R$ gives
$$
 \Big\|\sum_{j=i+1}^L A_{i,j}\xi_j\Big\|_{L^4(\ell^2)}^2 \le 9\sum_{j=i+1}^L \|A_{i,j}\xi_j\|_{L^4(\ell^2)}^2 \lesssim \sum_{r=1}^{L-i}\big(r^{-3/2}(1+n\alpha_{i+r}^2) + r^{-1/2}R\alpha_{i+r}^2\big) \lesssim 1.
$$
For the drift terms, $b_j$ uses $\|A_{i,j}\|_{\ell^2\to\ell^2} \le 1$, while $P_j c_j = 0$ gives $A_{i,j} c_j = A_{i,j}(I - P_j) c_j$. By Section 1, the kernel difference $T := A_{i,j}(I - P_j)$ has both $\ell^1\to\ell^1$ and $\ell^\infty\to\ell^\infty$ operator norms bounded by $C(j-i)^{-1/2}$, so Schur's test $\|T\|_{\ell^2\to\ell^2} \le \sqrt{\|T\|_{1\to 1}\|T\|_{\infty\to\infty}}$ yields $\|A_{i,j}(I - P_j)\|_{\ell^2\to\ell^2} \lesssim (j-i)^{-1/2}$. Substituting $\alpha_j \lesssim 1/R$ into (9) therefore gives
$$
 B_i \le C + C\sum_{j>i}\big[R^{-2} + R^{-1}(j-i)^{-1/2}\big] B_j.
$$
Fix $\delta \in (0,1)$ small enough that on any block of length $\lfloor \delta L \rfloor$ the partial kernel sum satisfies $C\sum_{r=1}^{\lfloor \delta L \rfloor}[R^{-2} + R^{-1}r^{-1/2}] \le C'(\delta + 2\sqrt{\delta}) \le \frac{1}{2}$ (using $L \lesssim R^2$), whereas the full sum over $1 \le r \le L$ is bounded by a fixed constant $C_{\mathrm{full}}$. Partition $\{0,\dots,L\}$ backwards from $L$ into $S \le \lceil 2/\delta \rceil$ contiguous intervals $I_1,\dots,I_S$ of length at most $\lfloor \delta L \rfloor$, and set $M_s := \max_{i \in I_s} B_i$. For each $i \in I_s$, splitting $\sum_{j>i}$ into $j \in I_s$ and $j \in \bigcup_{u < s} I_u$ yields
$$
 B_i \le C + \frac{1}{2} M_s + C_{\mathrm{full}}\max_{1 \le u < s} M_u \implies M_s \le 2C + 2 C_{\mathrm{full}}\max_{1 \le u < s} M_u.
$$
By finite induction on $s = 1,\dots,S$ (at fixed squeezing, where $S$ is independent of $R$), every $M_s \lesssim 1$, proving $\sup_j B_j \lesssim 1$.

## 5. The log determinant with deterministic weights

**Sylvester expansion.** Set $F_j=\log\det(W_jD_jW_j^*)$. Applying Sylvester's determinant identity $\det(I + AB) = \det(I + BA)$ to express the ratio $\det(W_{j-1} D_{j-1} W_{j-1}^*)/\det(W_j D_j W_j^*)$ gives $F_{j-1} - F_j = \log\det(I + K\Delta)$. Because $\|K\Delta\| \lesssim \alpha_j \ll 1$ for large $R$, the matrix logarithm expands in its norm-convergent power series
$$
 F_{j-1}-F_j=\log\det(I+K\Delta)
 =\operatorname{Tr}(K\Delta)-\tfrac12\operatorname{Tr}\big((K\Delta)^2\big)+\sum_{m\ge 3}\frac{(-1)^{m-1}}{m}\operatorname{Tr}\big((K\Delta)^m\big).
$$
For every $m \ge 3$, factoring out two Frobenius norms and $m-2$ operator norms gives $|\operatorname{Tr}((K\Delta)^m)| \le \|K\Delta\|_{S_2}^2 \|K\Delta\|^{m-2} \lesssim R\alpha_j^2 \cdot \alpha_j^{m-2}$, which sums to $O(R\alpha_j^3)$. In the quadratic term, replacing $\Delta$ by $X + C$ incurs an $O(R\alpha_j^3)$ error (using $\|K\Delta\|_{S_2} \lesssim \sqrt{R}\alpha_j$ and $\|C\| \lesssim \alpha_j^2$). In $\operatorname{Tr}(K\Delta)$, replacing the full diagonal correction by $C$ costs $O(R\alpha_j^4)$ in trace norm by (4), which is absorbed into the $O(R\alpha_j^3)$ remainder. Thus
$$
 F_{j-1}-F_j=\operatorname{Tr}(KX)+\operatorname{Tr}(KC)-\tfrac12\operatorname{Tr}(KXKX)+O(R\alpha_j^3).
$$

**Conditional martingale bounds.** Let $Q_j := \frac{1}{2}\operatorname{Tr}(KXKX)$ and $\tilde{Q}_j := Q_j - \mathbb{E}[Q_j \mid \mathcal{F}_j]$.
1. *Linear term:* Since $X = \bigoplus_a X_a$ consists of independent traceless rotations conditionally on $\mathcal{F}_j$, $\mathbb{E}[\operatorname{Tr}(KX) \mid \mathcal{F}_j] = 0$, and orthogonality of $\operatorname{Tr}(K_{aa}^\circ X_a)$ across blocks $a$ gives
   $$
    \operatorname{Var}\big(\operatorname{Tr}(KX)\mid \mathcal{F}_j\big) = \sum_a \operatorname{Var}\big(\operatorname{Tr}(K_{aa}^\circ X_a)\mid \mathcal{F}_j\big) \lesssim \alpha_j^2 \|K^\circ\|_F^2.
   $$
   Since $\{\operatorname{Tr}(KX)\}_{j=L}^1$ is a reverse martingale difference sequence wrt $\{\mathcal{F}_j\}$, its conditional variances add; taking outer expectation and summing over $j$ gives $O(1)$ by (6) and $\sum_j \alpha_j^2 \lesssim 1$.
2. *Centred quadratic term:* Conditionally on $\mathcal{F}_j$, changing one gate $g_a$ alters $X$ by a rank-at-most-two perturbation $\delta X_a$ with $\|\delta X_a\|_{S_1} \lesssim |e_a|$, changing $\operatorname{Tr}(KXKX)$ by at most $\|K(\delta X_a)K\|_{S_1}\|2X + \delta X_a\| \lesssim |e_a|\alpha_j$ (as $\|K\|\lesssim 1$ and $\|X\| \lesssim \alpha_j$). By Efron--Stein conditionally on $\mathcal{F}_j$, $\operatorname{Var}(\tilde{Q}_j \mid \mathcal{F}_j) \lesssim \alpha_j^2 \sum_a |e_a|^2 \lesssim R\alpha_j^4$. Because $\{\tilde{Q}_j\}_{j=L}^1$ is a reverse martingale difference sequence, summing over $1 \le j \le L$ ($L \lesssim R^2$, $\alpha_j \lesssim 1/R$) gives $\sum_j \mathbb{E}[\tilde{Q}_j^2] \lesssim R^3 R^{-4} = O(1/R) \lesssim 1$.

**Exact block cancellation and proof of (11).** Write $K$ in block form $K = (K_{ab})$ and expand $\mathbb{E}[\operatorname{Tr}(KXKX)\mid\mathcal{F}_j] = \sum_{a,b}\mathbb{E}[\operatorname{Tr}(K_{ab}X_b K_{ba} X_a)\mid\mathcal{F}_j]$. Off-diagonal terms ($a \ne b$) vanish by conditional independence and centering ($\mathbb{E}[X_a\mid\mathcal{F}_j]=0$). On each diagonal block $a=b$, decompose $K_{aa} = H_{aa} + J_{aa}$ (where $H$ is the deterministic scalar profile and $J = K - H$ is $\mathcal{F}_j$-measurable). Using symmetry $\operatorname{Tr}(H_{aa}X_a J_{aa} X_a) = \operatorname{Tr}(J_{aa}X_a H_{aa} X_a)$ and the block identity $X_a H_{aa} X_a = C_a$ gives
$$
 \operatorname{Tr}(K_{aa}C_a) - \frac{1}{2}\mathbb{E}\big[\operatorname{Tr}(K_{aa}X_a K_{aa}X_a)\mid\mathcal{F}_j\big]
 = \big(\operatorname{Tr}(H_{aa}C_a) + \operatorname{Tr}(J_{aa}C_a)\big) - \Big(\frac{1}{2}\operatorname{Tr}(H_{aa}C_a) + \operatorname{Tr}(J_{aa}C_a) + \frac{1}{2}\mathbb{E}\big[\operatorname{Tr}(J_{aa}X_a J_{aa}X_a)\mid\mathcal{F}_j\big]\Big).
$$
The linear $J_{aa}$ terms cancel identically, leaving the deterministic increment $\frac{1}{2}\operatorname{Tr}(HC)$ plus a remainder $-\frac{1}{2}\sum_a \mathbb{E}[\operatorname{Tr}(J_{aa}X_a J_{aa}X_a)\mid\mathcal{F}_j]$ bounded in magnitude by $C'\alpha_j^2 \|J\|_F^2$. By Section 4, $\sup_j \|Z_j\|_{L^4(\ell^2)} \lesssim 1$, so $\sup_j \|\|J\|_F^2\|_{L^2} = \sup_j \|\|J\|_F\|_{L^4}^2 \lesssim 1$; summing over $j$ gives $\sum_{j=1}^L \alpha_j^2 \|\|J\|_F^2\|_{L^2} \lesssim 1$. The deterministic $O(R\alpha_j^3)$ remainders also sum to $\sum_{j=1}^L R\alpha_j^3 \lesssim R^2\cdot R\cdot R^{-3} = 1$, and both $F_L$ and $\frac{1}{2}\sum_{j=1}^L \operatorname{Tr}(HC)$ are deterministic. Combining the $L^2$ norms of all components proves
$$
                         \operatorname{Var}F_0\lesssim1 .           \tag{11}
$$

In this last expansion replacing the full diagonal correction by $C$ costs $O(R\alpha_j^4)$ in trace norm by (4), which is included in the error.

### Why brickwall circuits work and where general co-isometries fail

The proof of $\operatorname{Var}F_0 \lesssim 1$ relies specifically on four structural features of brickwall orthogonal/unitary circuits that fail for arbitrary co-isometries:
1. **Nearest-neighbor 2-site locality and diffusive cone:** Each gate acts strictly on adjacent pairs of wires, yielding the nearest-neighbor heat-kernel comparison and Gaussian tail bound (1). General non-local co-isometries mix distant wires in one step and break the spatial block-offset commutator estimate $[B, \operatorname{diag} f]$ on scale $w = \sqrt{a+1}$ in Section 3.
2. **Monotone pair dynamics:** Adjacent 2-site random rotations induce diagonal variance updates bounded between two monotone means (linear vs $\phi$-reweighted), enabling the coupling Hölder and Duhamel gradient smoothing $\|\nabla d_j\|_\infty \lesssim 1/R$ in Section 2. Non-local or higher-rank gates have no such one-dimensional monotone coupling.
3. **Layer-wise block independence and exact $X_a H_{aa} X_a = C_a$ cancellation:** Disjoint 2-wire blocks in a brickwall layer carry independent traceless rotations $X_a$, giving conditional martingale bounds across blocks in Section 4 (Eq. (10)), Efron--Stein control on $Q_j$, and the exact block algebraic cancellation between $\operatorname{Tr}(KC)$ and $\frac{1}{2}\mathbb{E}[\operatorname{Tr}(KXKX)]$ in Section 5. Correlated layers or global co-isometries lack both block independence and the block identity $X H X = C$.
4. **Co-isometry identity $B B^* = I$ with $\alpha_j \lesssim 1/R$:** Because every layer is unitary/orthogonal, segments satisfy $B B^* = I$, allowing $B D_{j+a} B^* - D_{j+a} = [B, D_{j+a}] B^*$ in (7). General co-isometries with nontrivial kernel defects ($B B^* \neq I$) or large step sizes ($\alpha_j \not\lesssim 1/R$) introduce $O(1)$ rank shifts per segment and leave the $O(R\alpha_j^3)$ perturbative regime.

## 6. Applying the phase comparison

Append independent uniform input phases to $U$, absorbed in law by the first Haar layer, and denote phase expectation by $E_\theta$. Write $S$ for the entropy after this randomization. Use the phase comparison in [#2838, equations (2)–(4) and §3](https://github.com/DelicateNorman/pc-90273-upper/blob/5bacab64f3d2e97dde5de856c79415833f07ed4e/submission/proof.md) **conditionally on the original circuit**, with weights $d=d_0$ in the allowed box. In our notation put
$$
 N=\sum_{i\ne l}|(K_0)_{il}|^4+\|\operatorname{diag}K_0-q_0\|_2^2,\qquad
 \psi(x)=\tfrac12\log\frac{t^2}{t^2-(1-x)^2}.
$$
The precise consequences needed are
$$
 \operatorname{Var}_\theta S\lesssim N,\qquad
 |E_\theta S-k\log\cosh(2s)-F_0-\sum_i\psi(d_{0,i})|\lesssim N .
$$
Indeed $q_0=g(d_0)$ in their notation by (4) and the boundary condition, so their real-block $N_0$ differs only by constant factors from $N$. Their (4) is for arbitrary comparison weights. For the variance use their Theorem A and $J_*\lesssim N_0$ in §3. Equivalently, strong convexity in log weights bounds squared distance to the optimizer by a constant times the squared gradient at our weights, at most $\|\operatorname{diag}K_0-q_0\|_2^2$ up to a constant. The projection varies Lipschitzly in Frobenius norm and has bounded entries. These facts permit deterministic comparison without controlling a circuit-dependent minimizing profile.

By (6) and Section 4, $E N^2\lesssim1$. The penalty sum is deterministic. Total variance and (11) now give
$$
 \operatorname{Var} S\le C E N+2\operatorname{Var} F_0+C E N^2=O_s(1).
$$
Together with the strictly positive liminf from [#2756, Theorem (1)](https://github.com/DelicateNorman/pc-90273/blob/73854043c75a4967dda3b03cd49160ec7f1e92f9/submission/proof.md), this proves the full variance statement. It does not assert convergence of the variance or a limiting distribution.

