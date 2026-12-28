# A computable critical-width limit for segmented reflectors

The limit exists for **every** $`\lambda>0`$. Below is my answer for the function. It is a sequence of finite linear programs with a proved error bound. It uses no large-facet-count optimization as an oracle.

Take any integer $`L>1+\lambda`$. For any integer $`m\ge1`$, set


```math
\delta=\frac1{100m},\qquad W=\frac{10 L}{\delta},\qquad
 h=\frac{\delta^2}{1000L},\qquad K=1/h.
```


Let $`P_m`$ be the rational LP value in Section 2. Then


```math
\boxed{\quad P_m-15h\ \le\
 \liminf_N J_N(\lambda/N)\ \le\ \limsup_N J_N(\lambda/N)\
 \le P_m+400\delta .\quad} \tag{1}
```


In particular $`F(\lambda)=\lim_m P_m`$. Even the precision used in setting up each program is specified. The sizes are very large. The formula is meant to identify the function and permit arbitrary accuracy in principle.

The key resource in the limit is a packet of viewing angles of width $`W/N`$. Inside this packet, the allowed target offsets induce order-one motions in magnified coordinates. One has to retain the whole pattern of earlier and later reflections in a packet. A scalar upper bound for its total overlap would lose information. The linear program mixes these patterns across the aperture. Its recovery proof reserves enough room to illuminate **every** interior point.

## 1. Geometric estimates

I use the coordinates and sign observation from [Zhang and Cui, Sections 4–5](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md), the note accompanying [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/10408). Here the width is $`\lambda/N`$ throughout. See [the point-target supplement](point.md) for a correction to the endpoint benchmark, which is not needed for the positive-width argument. Write


```math
\begin{aligned}
 t&=\log\frac2{2-x},& T&=\log 2,& d(t)&=2e^{-t},& A(t)&=1/d(t),\\
 s&=\operatorname{arsinh}\frac{6-y}{d(t)},&
 S(t)&=\operatorname{arsinh}\frac6{d(t)},&
 g(t,s)&=d(t)^2e^{-s}.
 \end{aligned}
```


We have $`0\le t\le T`$, $`0<s<S(t)`$ on a mirror, $`1.8<S<3`$, and $`A,S`$ are increasing and 1-Lipschitz. The two partials of $`g`$ have magnitudes bounded respectively by 8 and 4 for $`s\ge0`$.

Put $`u=\lambda w/N`$ with $`0\le w\le1`$, and $`r=\operatorname{arsinh}(\sinh s/(1+uA(t)))`$. The outgoing slope is $`\sinh r`$, so the mirror slope is $`e^r`$. In particular $`u`$ is continuous up to each facet end by one-sided limits, since the outgoing slope is positive there. Equivalently one can prescribe smooth $`u`$ and solve


```math
s'=\frac{\sinh s-e^r}{\cosh s},\qquad
 -1\le s'\le -1+2\lambda/N. \tag{2}
```


Indeed $`0\le s-r\le\log(1+uA(t))\le u`$. Conversely (2) gives the specular slope by differentiating $`f=6-d\sinh s`$. The cost per $`dt`$ is $`d(d+u)e^{-r}`$, between $`g`$ and $`g+6\lambda/N`$. A ray emitted at $`(t,s)`$ has coordinate at $`v\ge t`$ given by


```math
\sigma(v)=\operatorname{arsinh}\left(\sinh s\,\frac{1+u A(v)}{1+u A(t)}\right).
```


This is nondecreasing, with drift at most $`\lambda/N`$ over the aperture. It cannot meet its own decreasing facet again. Uniformly,


```math
N(\sigma(v)-s)=\lambda w\tanh s\,(A(v)-A(t))+O_\lambda(1/N). \tag{3}
```


For example expand $`\operatorname{arsinh}(e^z\sinh s)`$ at $`z=0`$ using the log of the ratio. Its first derivative there is $`\tanh s`$ and its second derivative is bounded by one.

For each earlier and later pair of facets, $`\sigma_t(v)-s(v)`$ has constant strict sign on the product of the two open intervals by continuity and no contact. Weak inequalities of this same sign hold on taking endpoint limits. The observation also applies after cutting a facet into pieces. In recovery, strict separation will hold even between different closed pieces.

## 2. Finite linear program

Use $`K`$ equal time bins of length $`Th`$ with left labels $`\tau_j=jTh`$, and $`3K`$ rows of height $`h`$ in $`[0,3)`$ with lower labels $`q=ph`$. Time bins and rows are indexed from zero. Choose rational approximations


```math
T\le T^+\le T+h,\quad
 S_j\simeq S(\tau_j),\quad g_{jq}\simeq g(\tau_j,q),\quad
 D_{qjk}\simeq\lambda\tanh(q)\big(A(\tau_k)-A(\tau_j)\big)
```


with absolute errors at most $`h`$, nonnegative, and $`D_{qjj}=0`$. These choices are immaterial within the tolerance. For rational $`\lambda`$ they can be obtained by interval evaluation of elementary functions, for instance reducing log and exp arguments and using Taylor bounds. For arbitrary $`\lambda`$ one can use enclosures of it to sufficient accuracy.

A pattern $`P`$ belongs to one row $`q`$. It is a nonempty ordered list of entries, each consisting of

* a time bin $`j_i`$, nondecreasing along the list, with $`q\le S_{j_i}+3h`$,
* an interval $`[a_i,b_i]\subset[0,W]`$ of length $`\ell_i\ge\delta`$, both ends multiples of $`h`$,
* two numbers $`w_i(a_i),w_i(b_i)\in[0,1]`$ on the same mesh. Use affine interpolation on the interval.

For every $`i<l`$, require **one common choice of side** for both endpoints $`z=a_i,b_i`$,


```math
\begin{aligned}
 &z+D_{q j_i j_l} w_i(z)\ \le\ a_l+E\quad\text{at both ends},\\
 &\hspace{12mm}\text{or}\\
 &z+D_{q j_i j_l} w_i(z)\ \ge\ b_l-E\quad\text{at both ends},
 \qquad E=\delta^2/8.
 \end{aligned} \tag{4}
```


It then holds on the entire interval. A list may have any ordering within a bin. Since the left endpoints in the same bin are at least $`\delta-E`$ apart, there are at most $`1+2W/\delta`$ entries per bin. Thus this is a finite menu, with only rational tests.

Let $`k_P`$ be the number of entries, $`l_{Pj}`$ their total length in time bin $`j`$, $`l_P=\sum_j l_{Pj}`$ and $`q(P)`$ their common row. Introduce one nonnegative variable $`x_P`$ per pattern. Write $`P_m`$ for the minimum of


```math
\sum_P x_P\sum_j l_{Pj}g_{j,q(P)} \tag{5}
```


subject to


```math
\begin{aligned}
 \sum_{P:q(P)=q}x_P &\le h/W &&\text{for each row},\\
 \sum_P x_P k_P &\le 1+\delta,\\
 \sum_P x_P l_{Pj} &\le T^+h &&\text{for each time bin},\\
 \sum_P x_P l_P &\ge T^+-2\delta .
 \end{aligned} \tag{6}
```


The units of $`x_P`$ are copies per facet budget, not copies per used facet. Feasibility follows below. The program is bounded and can for example be evaluated by enumerating vertices.

## 3. From arbitrary optics to a feasible vector

Fix $`m,L,\lambda`$ throughout the passage $`N\to\infty`$. Divide the $`s`$ axis into cells of width $`W/N`$ with an origin to be chosen. Cut each facet at time-bin boundaries and wherever it crosses a cell boundary. Each facet is strictly decreasing for large $`N`$. The piece count is at most


```math
N+K+ N T/W .
```


A fixed grid can incur an extra cut on *each* arbitrarily short facet. To obtain the displayed bound, translate the whole grid by a common offset uniform in $`[0,W/N)`$ and choose a translate for which the number of crossings is at most its expectation. The expectation is $`N/W`$ times total variation on the separate facet interiors, at most $`NT/W`$ by (2). Use this translated grid from now on. The clipped first and last cells are allowed. Assign a cell with bottom $`s_0`$ to the row containing $`\max(0,s_0)`$, so it is within $`h+W/N`$ of its row label. Row counts are at most $`Nh/W+2`$.

Each piece gives a time stamp and a scaled interval of the coordinate $`z=N(s-s_0)`$. Round its ends inwards on the mesh. Discard it if the rounded length is below $`\delta`$. In total at most $`\delta+2h`$ scaled length is lost per piece. For the retained endpoints use the actual emitting points there, rounding their $`w`$ to the mesh. These operations are on the data for the program only.

The row condition follows from $`s\le S(t)`$ and the Lipschitz bound for $`S`$. Group the entries of each cell in chronological order. To see (4), compare each retained emitting endpoint with the appropriate retained endpoint of the later piece. The same side works for both by Section 1. Formula (3) differs in scaled drift from the program by at most


```math
(4L+1)h+O_{\lambda,W}(1/N).
```


Indeed changing the two times costs at most $`2Lh`$, the row and rounding the offset together cost at most $`2Lh+O_{\lambda,W}(1/N)`$, and the coefficient tolerance costs $`h`$. This is strictly below $`E`$ eventually. This argument requires no bound on the rate at which a facet changes its aim.

Use the resulting multiplicities divided by $`N`$ and pass to a converging subsequence in the finite menu. The first two limits in (6) follow from the counts and $`T/W<\delta`$. Scaled length divided by $`N`$ never exceeds the piece duration, so the time upper bounds hold. Before rounding the total divided by $`N`$ is at least $`T(1-2\lambda/N)`$. Hence in the limit the total is at least


```math
T-(\delta+2h)(1+T/W)>T^+-2\delta .
```


For example the single point-aimed facet $`s=1.5-t`$ is admissible, so this also proves feasibility. Each cost coefficient differs from the true $`g`$ on its piece by at most $`13h+O_W(1/N)`$. Dropped lengths have nonnegative cost. Applying the argument to layouts approaching the liminf gives $`P_m\le\liminf J_N+15h`$.

## 4. Constructing layouts for every sufficiently large $`N`$

Start with a minimizing vector in (6). We will meet the physical upper bound $`s<S(t)`$, use fewer than $`N`$ facets, and fill all the time bins exactly. Put


```math
\alpha=1-\delta,\qquad \gamma=1-4\delta,\qquad \Phi(v)=\delta+\alpha v.
```


**Reserve.** Partition $`[0,1)`$ in the row coordinate into $`m`$ equal intervals of width $`R=100\delta=1/m`$. These are unions of rows. One, say $`[c,c+R)`$, has total load $`\sum x_P l_P\le T^+ R`$, using the time upper bounds. Discard its patterns. For each remaining pattern make $`\lfloor\gamma N x_P\rfloor`$ copies. For fixed $`m`$ the menu is finite, so rounding losses in total lengths divided by $`N`$ tend to zero.

**Position of cells.** In each occupied row $`[q,q+h)`$ take as many equal slots as there are copies in the row and use their midpoints $`v`$. A copy gets center $`\bar s=\Phi(v)`$ and a physical cell about this center of width $`\alpha W/N`$. The scaled coordinate $`z`$ in the cell means physical coordinate


```math
\bar s+\frac{\alpha}{N}(z-W/2).
```


By (6) the center distances, including across rows, are at least $`\alpha W/(\gamma N)`$. Thus the clear gaps exceed $`2L/N`$. Each cell fits inside the transformed row. Each also has center bounded below by $`\delta`$ and, in its assigned time bins, strictly below $`S(t)`$ with a fixed margin. Indeed $`v\le S(t)+5h`$, so


```math
S(t)-\bar s \ge \delta(S(t)-1)-5h>0.7\delta .
```


The use of $`\Phi`$ also gives $`\tanh\bar s\ge\alpha\tanh q`$ by monotonicity and concavity on the positive half-line.

**Scheduling.** In every copy shorten each interval symmetrically to $`[a_i',b_i']`$ of length $`\alpha\ell_i`$. Assign it duration $`\alpha^2\ell_i/N`$. Schedule these durations consecutively inside their time bin, respecting order in each copy (different copies can be concatenated in any order). They fit because $`\gamma\alpha^2 T^+<T`$. Leave any unused time as one final piece per bin. The total unused time $`U`$ satisfies


```math
\begin{aligned}
 U &\le T-\gamma\alpha^2 (T^+-2\delta-T^+R)+o(1)\\
   &\le 6\delta T^+ + 2\delta+ T^+ R +o(1) < 80\delta .
 \end{aligned} \tag{7}
```


Here $`T^+<0.70`$. The number of pieces including fillers is at most $`\gamma(1+\delta)N+K\le N`$ eventually.

**Actual facets.** For an entry beginning at time $`t_0`$ prescribe


```math
z(t)=b_i'-\frac{N}{\alpha}(t-t_0),\qquad
 u(t)=\frac{\lambda}{N}\frac{\alpha\tanh q}{\tanh\bar s}\,w_i(z(t)).
```


Keep the original interpolant $`w_i`$ restricted to the shortened interval. The ratio is in $`[0,1]`$. Start (2) at the physical coordinate corresponding to $`b_i'`$ and solve on the scheduled interval. Its solution differs from $`\bar s+\alpha(z(t)-W/2)/N`$ by at most $`2\lambda W/N^2`$, by (2). The initial margin and this bound give existence over the full interval and $`0<s<S`$ for large $`N`$, by continuation from the initial point. These are smooth graphs including one-sided data. The normalized interval ends are at distance at least $`\delta^2/2`$ inside their old ends, so even the actual facets remain inside the assigned cells.

Fix a ray from entry $`i`$ and a point of a later entry $`l`$ of the same copy. In the cell coordinate, (3) places the ray at


```math
z(t)+D_{q j_i j_l}w_i(z(t))+\text{error},
 \qquad |\text{error}|\le (2L+1)h+O_{\lambda,W}(1/N).
```


Indeed the velocity scaling cancels the change from $`\tanh\bar s`$ to $`\tanh q`$ and the spatial scale factor $`\alpha`$. Replacing the actual emission coordinate by $`\bar s`$ in the drift costs only $`O_{\lambda,W}(1/N)`$. The later point has cell coordinate in $`[a_l+\delta^2/2,b_l-\delta^2/2]`$ up to $`O_{\lambda,W}(1/N)`$. Because


```math
E+(2L+1)h<\delta^2/2,
```


(4) gives **strict** clearance throughout, including the later endpoints. The estimates are uniform in the entry indices and the positions, including in the same time bin. Distinct cells cannot interfere by the gap and the drift bound.

**Fillers.** Use the reserved transformed interval $`[\Phi(c),\Phi(c+R)]`$, omitting a margin $`5\delta`$ at each end. It has remaining length at least $`89\delta>U`$. Give each unused time piece its own disjoint closed interval of exactly its duration there, separated by positive gaps. Use $`s'=-1`$ from its upper end. Such a facet aims at $`u=0`$ and its rays keep constant $`s`$. All these coordinates are positive and at most 1. They miss each other, and the margins exceed the maximum drift of other rays for large $`N`$.

This accounts for all different facets. On a single facet (2) and the monotone ray coordinate exclude another contact. A launched ray meets its graph first since the horizontal domains have disjoint interiors. Beyond the aperture there are no more mirrors. The change from $`t`$ to $`x`$ takes the pieces to a partition by nondegenerate intervals, omitting zero-duration pieces.

## 5. Cost and consequence

On the ordinary pieces $`|s-q|\le2\delta+h+O_W(1/N)`$, and the time error is at most $`h`$. The actual cost per unit time is therefore at most $`g_{jq}+8\delta+13h+o(1)`$. By nonnegativity, deletion, thinning, shortening and rounding make the contribution computed with the coefficients $`g_{jq}`$ at most $`P_m`$. On the point-aimed fillers the cost per unit time is at most 4. Equation (7) now gives


```math
\limsup_N J_N(\lambda/N)
 \le P_m + T(8\delta+13h)+320\delta
 \le P_m+400\delta .
```


Together with Section 3 this proves (1). The rounding slack in the program can be fixed before the large-$`N`$ limit, so no interchange of an optimum with a formal hydrodynamic limit is involved.

For instance, for an error tolerance $`\varepsilon>0`$ choose $`m`$ such that $`400\delta+15h<\varepsilon`$ and use (1). The program uses only a bounded search over lists with a finite mesh, followed by rational linear optimization. Its impractical size is a limitation of this characterization.

## 6. A regularity check

The characterization also implies continuity on $`(0,\infty)`$. Fix $`L`$ on a compact parameter interval and first compute the rational drift coefficients at one parameter with error at most $`h/3`$. For any change in $`\lambda`$ of size less than $`h/2`$, the very same coefficients are admissible since the multiplier of $`\lambda`$ has magnitude at most one. All other data can be kept identical. Thus the variation of $`F`$ is at most $`400\delta+15h`$ on these pairs. In particular even an exact equality in a rounded comparison cannot introduce a jump in the answer. Monotonicity follows from receiver inclusion. The [supplement](point.md) proves continuity down to zero with a corrected endpoint value, and gives a global Lipschitz estimate.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
