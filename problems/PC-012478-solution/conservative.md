# A conservative counterexample in the smallest possible dimension

The construction here uses a single binary stream. A countable partition of small entropy replaces the independent second stream of the [five-dimensional example](proof.md).

**Theorem.** Given any $`0<\delta<1`$, there is a $`C^\infty`$ volume-preserving diffeomorphism of a flat three-torus with a locally maximal mixing hyperbolic set $`J`$ such that

* $`J`$ has Hausdorff dimension one and zero one-dimensional Hausdorff measure.
* Every ergodic invariant probability on $`J`$ has Hausdorff dimension strictly below one. For each $`j\ge2`$ there is one, $`\mu_j`$, of dimension exactly $`1-1/j`$.
* The $`\mu_j`$ converge weakly to the unique measure of maximal entropy, whose Hausdorff dimension is less than $`\delta`$.
* The derivative on $`J`$ in a fixed frame is a constant diagonal matrix with three different rates. In particular all invariant measures on $`J`$ have the same Lyapunov exponents.

A mixture assigning positive mass to each $`\mu_j`$ has dimension one, since any full set has full measure under every component. Thus this is a counterexample for the supremum over **all** invariant probabilities. In dimension two, [Barreira and Wolf, Corollary 3](https://citeseerx.ist.psu.edu/document?doi=aa7bd74c346be3fe55887ecc83bf5a2842b82e69&repid=rep1&type=pdf#page=3) gives ergodic attainment under the hypotheses of the question. See also the [published paper](https://doi.org/10.1007/s00220-003-0858-9). Dimension one reduces to that case by taking the product with a circle diffeomorphism at an isolated hyperbolic attracting fixed point. The product with that point preserves the metric dimension and all the invariant probabilities on the given set, and remains locally maximal and mixing. This proves minimality.

## 1. Parameters and smooth shear

Use base-two logarithms. First choose an integer $`M\ge2`$ so large that $`1/M+1/(M+1)<\delta/2`$. Set

```math
\lambda=2^{-(M+2)/(M+1)},\qquad r=\lambda^M,\qquad
 \beta=\lambda^{M+1}=r\lambda,\qquad b=\log(1/\lambda)=1+1/(M+1).
```

We have $`0<r<\lambda<1/2`$ and $`\beta<1/3`$. On a two-sided sequence $`a`$ of zeros and ones write

```math
Z(a)=(1-\beta)\sum_{i\ge0}\beta^i a_i,\qquad
 Y(a)=(1-r)\sum_{l\ge1}r^{l-1}a_{-l}.
```

Write $`\sigma`$ for the left shift and $`K`$ for the Cantor range of $`Z`$.

Take an integer $`C`$ sufficiently large that for $`q_j=j2^{-j-C}`$, $`j\ge2`$,

```math
\sum_{j\ge2}H_2(q_j)<\delta/4,\qquad
 H_2(q)=-q\log q-(1-q)\log(1-q).
```

This is possible by the exponential tail. Use $`C\ge4`$. Let $`m_j=j(j+C)`$ and $`U_j`$ be the set of futures with some residue class modulo $`j`$ entirely zero on the first $`m_j`$ digits. For fair independent digits its probability is at most $`q_j`$.

Let $`h_j`$ equal the indicator of $`U_j`$ on $`K`$, extended smoothly with $`0\le h_j\le1`$ and constant near each length-$`m_j`$ cylinder. Indeed the cylinder intervals have length $`\beta^{m_j}`$ and gaps at least $`(1-2\beta)\beta^{m_j-1}`$. Cutoffs on disjoint slightly larger intervals give derivative bounds $`C_p\beta^{-p m_j}`$ in order $`p`$, uniformly in $`j`$. Put

```math
\psi(z)=\sum_{j\ge2}\epsilon_j u_j h_j(z),\qquad
 \epsilon_j=2^{-m_j^2},\qquad 1\le u_j\le2 .
```

This is smooth, bounded by $`1/4`$, and has all derivatives of positive order zero on $`K`$. The single parameter sequence $`u`$ for all the conclusions will be chosen in Section 5.

## 2. A volume-preserving global diffeomorphism

Use coordinates $`(z,y,X)`$ on a large Euclidean chart of a flat three-torus. On neighborhoods of the two boxes

```math
Q_i=[(1-\beta)i,(1-\beta)i+\beta]\times[0,1]\times[-1,1],\qquad i=0,1,
```

prescribe

```math
(z,y,X)\longmapsto
 \left(\frac{z-(1-\beta)i}{\beta},\ r y+(1-r)i,\ \lambda X+i\psi(z)\right).
 \tag{1}
```

These maps have determinant one and the target boxes are separated in $`y`$. The following construction extends both prescriptions simultaneously.

First omit the last shear. The source boxes are disjoint in $`z`$. Translate them farther apart along that axis to respective centers with $`z`$ coordinates $`-10,10`$. About the moved centers apply the diagonal path with entries $`\beta^{-t},r^t,\lambda^t`$ for $`0\le t\le1`$. Move the $`y`$ centers to $`r/2+(1-r)i`$. The boxes remain disjoint in $`z`$ throughout. Now bring their $`z`$ centers to $`1/2`$, maintaining separation in $`y`$. These affine motions give (1) without the shear. On each resulting box add the vertical translation $`i\psi(\beta z+(1-\beta)i)`$ to $`X`$, using the new $`z`$ coordinate. The swept regions for these last motions remain separated in $`y`$. All separations persist for a sufficiently small enlargement of both original boxes.

To localize the motions with volume preserved, use smooth changes of time flat at stage endpoints. Each instantaneous velocity, extended by its formula to Euclidean space, has zero divergence. This follows for the diagonal motion from $`\beta=r\lambda`$, and for the final shear from independence of $`X`$. Such velocities have smooth vector potentials. For example, for a divergence-free field $`v`$ take

```math
A(x)=-x\times\int_0^1 t\,v(tx)\,dt .
```

Taking the curl gives $`\int_0^1 (d/dt)[t^2v(tx)]\,dt=v(x)`$. The construction is smooth in any additional time parameter. For each moving box cut off its vector potential in a neighborhood of its instantaneous track, with cutoff one near the box, disjoint from the corresponding neighborhood for the other box at the same time. Such smooth space-time cutoffs exist by compactness and the positive separations in each stage. Sum the curls of the cut-off potentials. This gives a compactly supported divergence-free time-dependent velocity agreeing with both prescribed motions on the boxes. Its flow agrees on slightly smaller neighborhoods by uniqueness. Extending by zero outside the chart gives the desired volume-preserving diffeomorphism on the torus.

Take as isolating neighborhood a union of slightly enlarged open boxes where (1) holds. Along a trapped orbit the symbol $`a_i`$ names the box at time $`i`$. The bounded forward and backward recursions force the coordinates at time zero to be

```math
\Phi_u(a)=\left(Z(a),Y(a),
 \sum_{l\ge1}\lambda^{l-1}a_{-l}\psi(Z(\sigma^{-l}a))\right).
 \tag{2}
```

Every sequence gives such an orbit in the original boxes, since $`\|\psi\|_\infty/(1-\lambda)<1`$. The first two coordinates recover both halves of the sequence. Thus the maximal invariant set $`J`$ is conjugate to the full two-sided binary shift, hence mixing. The shear derivative vanishes on $`J`$ and the diagonal derivative is $`(\beta^{-1},r,\lambda)`$. This proves uniform hyperbolicity. The fair law is the unique measure of maximal entropy. Indeed every binary stationary law has entropy rate at most one bit, with equality forcing every finite block to be uniform by subadditivity.

## 3. Word covers

Put $`p_k=\lceil k/(M+1)\rceil`$. Fixing the word on $`[-k,p_k-1]`$ gives image diameter $`O(\lambda^k)`$ in (2). The first two coordinates cost at most $`\beta^{p_k}`$ and $`r^k`$. In the last coordinate the tail after $`k`$ is $`O(\lambda^k)`$, and the $`l`$th earlier argument of $`\psi`$ changes by at most $`\beta^{p_k+l}`$, so summing the Lipschitz bounds suffices. Since $`k+p_k=bk+O(1)`$ we obtain $`\dim_H J\le1`$.

For every nonfair ergodic law some finite word has a probability different from the uniform one. Almost surely its frequency in these windows stays separated from the uniform value for all sufficiently large $`k`$, by the ergodic theorem in both directions. For a fixed positive separation the number of these words of length $`k+p_k`$ is at most $`C'2^{k+p_k}e^{-c k}`$ for some $`c>0`$. Indeed under fair counting, divide possible starts of the test word into residue classes modulo its length. Each class consists of independent trials, and a fixed deviation forces one class to deviate. A binomial tail bound suffices. Cover for each fixed onset of the frequency bound and then take a countable union over onsets. This gives a strict dimension gap for that law.

## 4. The dimension of the fair law

The same digits control both the amplitude and the bit it multiplies. Instead of specifying digits needed to evaluate cutoffs, record the actual finite index set

```math
S(a)=\{j\ge2:a_0=1,\ a\in U_j\}.
```

It is finite almost surely since $`\sum q_j<\infty`$. On the common full set this holds also for every translate. Give each finite subset $`S`$ reference weight

```math
w(S)=\prod_{j\in S}q_j\prod_{j\notin S}(1-q_j).
```

The weights are positive and sum to one, by independent inclusion and summability. The expected information cost under the fair law satisfies

```math
\mathbb E[-\log w(S(a))]\le\sum_{j\ge2} H_2(q_j)<\delta/4.
```

Indeed membership at $`j`$ has probability at most $`q_j<1/2`$, and its expected cost is increasing in that probability. Sum the nonnegative costs. No independence of the actual memberships is assumed.

By the ergodic theorem almost surely for all large $`k`$, the product weight of the sequence $`S(\sigma^{-l}a)`$ for $`1\le l\le k`$ is at least $`2^{-k\delta/2}`$. There are at most $`2^{k\delta/2}`$ such sequences because their product weights sum to at most one. Each one specifies the first $`k`$ terms of the last coordinate of (2) exactly, including all simultaneous activations. Additionally specify the $`p_k`$ future digits and the first $`\lceil k/M\rceil`$ past digits for $`Z,Y`$. Thus at scale $`O(\lambda^k)`$ we need at most

```math
2^{p_k+\lceil k/M\rceil+k\delta/2}
```

sets for the trajectories obeying the cost bound. Taking a countable union over onsets as before gives the fair law dimension at most

```math
\frac{1/(M+1)+1/M+\delta/2}{b}<\delta .
```


In fact $`\mathcal H^1(J)=0`$. The images of the typical sequences just covered have zero one-dimensional measure. Every fair-null set of sequences also has image of zero one-dimensional measure. To see this, enclose the null set in an open set of arbitrarily small fair mass. It is a disjoint union of cylinders from the nested sequence of windows in Section 3, by taking first contained cylinders starting at any prescribed large level. The image diameter of each cylinder is at most a constant times its fair mass, since $`2^{-(k+p_k)}`$ is comparable to $`\lambda^k`$. Sum the costs and let the initial level increase and the open mass tend to zero.

## 5. Ergodic measures with dimension tending to one

Choose a uniform phase modulo $`j`$. Set all digits in that residue class to zero and the others independently fair, on the entire two-sided sequence. This invariant law $`\nu_j`$ is ergodic because the $`j`$th power is a Bernoulli block shift on each chosen phase and the shift cycles them. Equivalently work on the extension retaining the phase. Write $`d_j=1-1/j`$ and $`\mu_{j,u}=(\Phi_u)_*\nu_j`$. For each phase the Section 3 window has at most $`d_j(k+p_k)+1`$ free digits. Therefore $`\dim_H\mu_{j,u}\le d_j`$. The $`\nu_j`$ converge weakly to the fair law since a window of fixed length $`m`$ meets the zero phase with probability at most $`m/j`$. For fixed $`u`$, continuity of (2) transfers the convergence.

Give all parameters independent uniform laws on $`[1,2]`$. For two independent sequences with law $`\nu_j`$ use the **same** parameters. If the images are within $`\lambda^k`$ in maximum distance the first $`p'_k=\lfloor k/(M+1)\rfloor`$ future digits must agree. Indeed a first difference there costs at least $`(1-2\beta)\beta^{p'_k-1}>\lambda^k`$ when $`p'_k\ge1`$. For any $`l\ge1`$, the probability of this future match and a match of the first $`l-1`$ past digits is at most

```math
2^{1-d_j(p'_k+l-1)}.
```

Fix the whole first sample and just the phase of the second. The indicated contiguous window of the second sample contains at least $`d_j(p'_k+l-1)-1`$ independent fair digits.

For sequences with first past difference at $`-l`$, the difference of last coordinates is affine in $`u_j`$ with slope of magnitude at least

```math
\epsilon_j\lambda^{l-1}\frac{1-2\lambda}{1-\lambda}.
```

This holds because **every** shift of each sequence belongs to $`U_j`$, and the leading differing digit dominates the tail. Conditional on both sequences and the other parameters, integration over $`u_j`$ bounds the chance that the last coordinates agree to $`\lambda^k`$ by $`C_j\lambda^{k-l}`$ for $`l\le k`$. Separate agreement of the first $`k`$ past digits. The full proximity probability, averaged also over the parameters, is at most

```math
C_j 2^{-d_j p'_k}
 \left(2^{-d_j k}+\sum_{l=1}^k 2^{-d_j(l-1)}\lambda^{k-l}\right)
 \le C'_j 2^{-d_j(k+p'_k)}
 \le C''_j\lambda^{k d_j}.
```

The geometric ratio is $`\lambda 2^{d_j}<1`$. Constants may depend on the fixed map parameters $`M,C`$ and on $`j`$.

For each $`0<s<d_j`$, summing this last bound against $`\lambda^{-s(k+1)}`$ over shells proves finite expected $`s`$-energy. The diagonal has mass zero by the bound itself. Finite $`s`$-energy gives dimension at least $`s`$ to every full-measure set by restricting to a positive-mass subset with bounded pointwise potential and applying the ball covering bound. Intersect the probability-one parameter sets over all $`j`$ and positive rational $`s<d_j`$. One choice of $`u`$ now gives $`\dim_H\mu_{j,u}=1-1/j`$ for every $`j`$ in a single smooth conservative system. Together with the upper estimates this proves the theorem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
