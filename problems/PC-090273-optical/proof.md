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

For **any** sequence of these alternating mean operations on data in $[0,1]$ with arbitrary parameters in $[0,1]$, after $m$ steps the neighbouring differences are $O((1+m)^{-1/2})$ in supremum norm. Here are details to ensure that dependence between the two evolutions creates no regularity assumption.

After any $b$ steps starting from $f$, the resulting value at $i$ lies between $(A_b f)_i$ and $\phi^{-1}((A_b\phi(f))_i)$ by iteration of the two bounding means. Both endpoints are averages of $f$ with probability weights comparable to the heat row, the second by reweighting by $1/(1-\epsilon f)$ and normalizing. Thus the actual value also has such a representation. Two rows starting at distance $\le r$ with $b=\lceil C_3r^2\rceil$ have a common probability mass at least $\kappa>0$ in these representations. Indeed the heat rows have $\ell^1$ distance $O(r/\sqrt b)$ by Section 1, and $C_3$ can be fixed large. This assertion is used only for $b\le L$.

Write $\omega_m(r)$ for the largest oscillation at distance $\le r$ after $m$ operations, for positive integer $r$. Couple the two rows identically on their common mass and arbitrarily on the rest. For integer $D$ large enough, uniformly in $m\ge b$,
$$
 \omega_m(r)\le (1-\kappa/2)\omega_{m-b}(Dr).
$$
Indeed each unequal coupled pair at distance $h$ costs at most $(1+h/(Dr))\omega_{m-b}(Dr)$ by chaining. The expected $h$ is $O(r)$ by the Gaussian bound. Iterate with $r,Dr,\ldots$ while there is time for the next block. The geometric sum of the lengths gives $\omega_m(r)\le C(r/\sqrt{m+1})^\eta$ for some $0<\eta<1$.

For the gradient improvement let $A$ be the maximum of $\sqrt{m+1}\|\nabla f_m\|_\infty$ over all times in the finite evolution. At a maximizing time $m$, split off the last $b\le m/2$ layers. Each operation is linear averaging plus a forcing bounded by a constant times the squared pair difference, by the formula for $M_z$. Convolving each forcing with a gradient kernel and applying the Hölder estimate to the first term gives
$$
 \frac A{\sqrt{m+1}}\le
 C b^{-1/2}\big(\sqrt b/\sqrt{m+1}\big)^\eta+
 C\sqrt b\, A^2/(m+1).
$$
If $A$ were arbitrarily large, $m$ would be large and $A/\sqrt{m+1}$ would tend to zero by the Hölder estimate. Take $b=\lfloor c(m+1)/A^2\rfloor$ with $c$ small fixed. This is eventually positive and at most $m/2$. The second term is at most half the left side and the first divided by the left side is $O_c(A^{-\eta})$, a contradiction. This proves the smoothing assertion.

In particular $\|\nabla u_0\|_\infty\lesssim 1/R$. The forward evolution retains this bound throughout. Indeed heat averaging preserves a Lipschitz bound up to a fixed factor by the centre walk, and on the first $j$ steps Duhamel adds at most $C\sqrt j$ times the square of the maximum preceding gradient. Induction gives $C'/R$ up to $j=c'L$ for a sufficiently large $C'$ and sufficiently small fixed $c'>0$. Thereafter use the smoothing assertion. Monotonicity gives total variation at most one.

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
To see this, the difference between $d_{j+a'}$ and the heat evolution of $d_{j+a}$ is bounded in $\ell^p$ by $CR^{1/p}(w/R)^2$ by summing (4). For the random part first compare with the unchanged starting diagonal. For a segment of length $\le w^2$ and diagonal $f$,
$$
 \big\|\|[B,\operatorname{diag}f]\|_{S_p}\big\|_{L^8}
 \lesssim w\|\nabla f\|_p .
$$
Partition into intervals of length $\lceil w\rceil$ and group blocks by signed offset $r$. At each offset the Schatten powers sum over blocks with disjoint rows and columns. Subtract one scalar on the span of the paired intervals. The oscillation is bounded by $C((1+|r|)w)^{1-1/p}$ times the $\ell^p$ gradient on that span. The eighth norm of the block Schatten norm is $O(w^{1/p}e^{-cr^2})$ by its operator norm bound one and (1) applied to its squared Frobenius norm. Each gradient occurs in at most $2+|r|$ spans. Minkowski and summation over offsets prove the estimate. Taking expectations also controls the deterministic difference of the unchanged and heat-evolved diagonals. Now use (5).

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
This follows from the norm-convergent geometric series, using the Frobenius bound on one input. The conditional expectation of $XKX-C$ has Frobenius norm $\le \alpha_j^2\|J\|_F$. Indeed independent traceless rotations have mean zero, and $X H X=C$.

Let $v$ be any real vector of test values on input wires of this layer, $v_0=P_jv$, $v_1=v-v_0$. In testing the diagonal of $g^*Yg$ against $v_0$, rotations commute with the test, so the conditional contribution after the leading term is at most
$$
 C\|v_0\|_2\big(\alpha_j^2\|J\|_F+\sqrt R\,\alpha_j^3\big).
$$
In testing against $v_1$, the $K$ term averages to zero. Replacing both $K$'s by $H$ in $-KXK$ gives exactly $-\langle v_1,e h^2\rangle$. For the error, in block $a$ only $X_a$ contributes to the mean, since $g_av_{1,a}g_a^*$ is centred and the other blocks are independent (vectors in matrix products denote diagonal matrices). Replacing the two diagonal blocks costs $C\alpha_j\|v_1\|_2\|J\|_F$. The remaining terms cost $C\sqrt R\,\alpha_j^2\|v_1\|_2$ by (8). Consequently
$$
 Z_{j-1}=P_j Z_j+b_j+c_j+\xi_j ,
$$
where $b_j=P_jb_j$, $P_jc_j=0$, the last term is conditionally centred, and
$$
 \|b_j\|_{L^4(\ell^2)}\lesssim\alpha_j^2(1+B_j)+\sqrt R\,\alpha_j^3,\qquad
 \|c_j\|_{L^4(\ell^2)}\lesssim\alpha_j(1+B_j)+\sqrt R\,\alpha_j^2.
                                                                    \tag{9}
$$

Fix $i<j$ and let $A=P_{i+1}\cdots P_{j-1}$ carry this noise back to level $i$. Write $r=j-i$. The norms of columns of $A$ are $O(r^{-1/4})$ and neighbouring column differences have norm $O(r^{-3/4})$. We claim
$$
 \|A\xi_j\|_{L^4(\ell^2)}^2\lesssim
 r^{-3/2}(1+n\alpha_j^2)+r^{-1/2}R\alpha_j^2 .                   \tag{10}
$$
To prove this expose independent gates within this layer, conditional on the suffix. Changing just one gate $g_a$ first changes $Y$ by a rank-at-most-two matrix of trace norm $O(|e_a|)$ by the inverse identity, where $|e_a|$ is the absolute half-difference on that pair. Taking the diagonal after unitary conjugation costs at most this much in $\ell^1$, so after $A$ this costs $O(r^{-1/4}|e_a|)$. Changing the outer conjugation with $Y$ held fixed gives opposite changes on the two sites, costing at most $C r^{-3/4}(\|K_{aa}^\circ\|_F+\alpha_j)$ since $\|Y-K\|\lesssim\alpha_j$. The fourth-moment martingale bound, these conditional bounded differences and (6) give (10). Singleton wires contribute zero.

The $O(|e|^3)$ correction in (4) has Euclidean norm $O(\sqrt R\,\alpha_j^3)$ and is covered in (9), as is the $O(e^4)$ diagonal correction in (8).

Iterate back from $Z_L=0$. Apply the Hilbert-space martingale bound to the noise sum in decreasing $j$. The right side of (10) sums to $O(1)$ since $n=O(R^2)$ and $\sum_{r\le L}r^{-1/2}\lesssim R$. For the drifts use $\|A\|\le1$ and $\|A(I-P_j)\|\lesssim r^{-1/2}$ from the kernel difference bound. By (9)
$$
 B_i\le C+C\sum_{j>i}\big[R^{-2}+R^{-1}(j-i)^{-1/2}\big] B_j.
$$
On a time interval of length $\delta L$ the kernel has row sum at most $C(\delta+2\sqrt\delta)$. Choose $\delta>0$ fixed to make this smaller than $1/2$ and split into at most $2/\delta+1$ such intervals. Bound the supremum on each from the already bounded supremum on later intervals by absorption inside the current one. This proves $\sup_j B_j\lesssim1$ at any fixed squeezing.

## 5. The log determinant with deterministic weights

Set $F_j=\log\det(W_jD_jW_j^*)$. The increment is
$$
 F_{j-1}-F_j=\log\det(I+K\Delta)
 =\operatorname{Tr}(K X)+\operatorname{Tr}(KC)
 -\tfrac12\operatorname{Tr}(KXKX)+O(R\alpha_j^3) .
$$
The error follows by using two Frobenius factors and the remaining operator norms in the power series. The leading term has conditional mean zero and conditional variance $\lesssim\alpha_j^2\|K^\circ\|_F^2$, by independence. The quadratic term has conditional variance $O(R\alpha_j^4)$ by changing one gate at a time, since a single change costs $O(|e_a|\alpha_j)$ by the trace norm bound. These estimates sum to $O(1)$ in expectation, by (6). Their centred parts are reverse martingale differences.

In the conditional mean only same-block terms survive in the quadratic expression. On each block the linear dependence on $K-H$ cancels between $\operatorname{Tr}(KC)$ and the quadratic expression because $XHX=C$. This gives the deterministic increment $\tfrac12\operatorname{Tr}(HC)$ plus an error bounded by $C'\alpha_j^2\|J\|_F^2$. Its second norm sums to $O(1)$ by Section 4. The cubic errors also sum to $O(1)$ and $F_L$ is deterministic. Therefore
$$
                         \operatorname{Var}F_0\lesssim1 .           \tag{11}
$$


In this last expansion replacing the full diagonal correction by $C$ costs $O(R\alpha_j^4)$ in trace norm by (4), which is included in the error.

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

