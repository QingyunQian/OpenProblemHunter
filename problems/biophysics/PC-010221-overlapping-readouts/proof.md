# An exact population gain criterion and two leak regimes for overlapping coincidence readouts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Network and discrimination criterion

Use $M$ identical readouts, each with $n=12$ afferents. A core of $r$ inputs is common to all readouts and the rest are disjoint, so $N=r+M(n-r)$. Over a unit window with stimulus $x=\pm1$ split time into $k$ equal blocks. Each afferent fires as a conditionally independent Poisson process with intensity
$$
 \lambda_i(t)=\mu(1+.12x+.7 Z_{i,b(t)})/n .
$$
The block signs are fair and refreshed independently between blocks. With probability $c$ per trial use a single sign in each block for all neurons, otherwise independent signs. Thus noise covariance between distinct rates is $c(.7\mu/n)^2$ in the same block and zero across blocks. The law of any one afferent is identical in the two conditions. The shared direction is the signal direction. For pooled input counts, ignoring physical duplication of afferents, the stimulus-independent part of the variance due to rate fluctuations is
$$
 (.7\mu/n)^2[N+cN(N-1)]/k.
$$
Thus input SNR declines with sharing for $N>1$. No artificial synchronization of Poisson events between distinct inputs is used.

Each spike adds one unit to a leaky voltage initially zero, $\dot V=-V/\tau$, threshold $\theta=m-.78$, reset to zero. Let $d$ be the output count mean difference, $v$ its pooled within-class variance, and $w$ the pooled within-class covariance of a distinct pair. By symmetry the mean shift is $d{\bf1}$ and pooled covariance $(v-w)I+w{\bf1}{\bf1}^T$. A centered component of any weight vector can only add variance, so the exact optimum is
$$
 D_M^2=\frac{M d^2}{v+(M-1)w}.
$$
This also holds for identical readouts on their non-null subspace. For a general nonexchangeable network use the covariance pseudoinverse on the signal subspace, with infinite discrimination if a null direction has a nonzero signal.

Let 0 label independent rates and 1 the tested sharing. A gain survives exactly when
$$
 (d_1^2 v_0-d_0^2 v_1)+(M-1)(d_1^2 w_0-d_0^2 w_1)>0.
$$
At fixed $n,r$ this is affine in population size. With disjoint inputs and independent baseline $w_0=0$, any strictly positive $w_1$ eventually defeats a finite single-cell gain. Overlap can raise the baseline covariance enough to avoid that crossover, even though it reduces the absolute number of independent observations.

## Finite leak, finite window

If $m-1<\theta\le1+(m-1)e^{-1/\tau}$, a readout emits exactly at every $m$th arrival. The left inequality rules out fewer inputs and the right covers the earliest possible previous arrivals in the window. This holds for every displayed $m$ at $\tau=10$. It holds after every reset. Write $f(j)=\lfloor j/m\rfloor$.

For a pair put $Z$ equal to the shared afferent **count** and let $P_1,P_2$ be the two private counts. Conditional on the trial type and the common rate signs when present, $Z,P_1,P_2$ are independent, with identical private laws. In the independent-rate case a set of $l$ neurons has mixing intensity
$$
 (\mu l/n)\left(1+.12x+.7[2B/(lk)-1]\right),\quad B\sim{\rm Bin}(lk,1/2).
$$
The empty set gives zero. For common rates replace $lk$ by $k$ using the same binomial variable for every group. Consequently, writing $g_j(z)=E[f(z+P_1)^j\mid\text{conditioning}]$, the three required raw moments are
$$
 E g_1(Z),\quad E g_2(Z),\quad E[g_1(Z)^2].
$$
Mix the raw moments over trial types **before centering** within each stimulus. This computes the whole $M$ dependence without simulating $M$ spike trains.

## Opposite limit and the intervening range

For $m\ge2$ and fixed $k,M$, the following also quantifies the short-leak limit. Let $\Lambda$ be the instantaneous total afferent rate of one cell and $\Lambda_r$ the rate on the shared subset. Write $a_x=E\int_0^1\Lambda^m dt$ and $b_x=E\int_0^1\Lambda_r^m dt$. If $C_m$ is the volume of
$$
 0<u_1<\cdots<u_{m-1},\qquad 1+\sum_j e^{-u_j}\ge\theta ,
$$
then
$$
 (d,v,w)= C_m\tau^{m-1}
 (a_+-a_-,(a_++a_-)/2,(b_++b_-)/2)+o(\tau^{m-1}).
$$
The volume is positive and bounded because every preceding contribution must be at least $\theta-(m-1)>0$.

For a proof split the **union of distinct afferent arrivals** at gaps exceeding $\tau|\log\tau|$. A cluster starts with voltage at most $\theta\tau$. Fewer than $m$ inputs cannot fire for small enough $\tau$. Clusters with at least $m+1$ arrivals contribute $O((\tau|\log\tau|)^m)$ even to second moments. Indeed bounded conditional rates give this bound by integrating $m$ consecutive small gaps and allowing the remaining Poisson count a quadratic weight. Two disjoint firing clusters similarly cost $O((\tau|\log\tau|)^{2m-2})$. In a cluster of exactly $m$ arrivals firing both cells requires all $m$ to be shared. Integrate backwards from the last arrival with delays $\tau u_j$. The admissible scaled times stay in a fixed compact set, the boundary has zero volume, and outside block endpoints the conditional rates converge to those at the last arrival. Excluding additional nearby arrivals costs a vanishing relative error. Ordered Poisson densities now give the formula, with no extra factorial. In particular the absolute discriminability decays even if the ratio improves.

Between the two regimes the same affine criterion is exact. Condition on all signs and integrate the three raw moments over ordered times of the marked union process, applying the reset recursion. Truncation at $J$ arrivals has error bounded for second moments by $E[K^2;K>J]$ for a dominating Poisson count with mean $2(1.82)\mu$. The finite sums reduce to integrals with threshold boundaries of measure zero for these noninteger thresholds. This supplies a convergent prescription for arbitrary fixed leak.

## Examples

At $\mu=2,k=1,m=7,\tau=10$ the shared-to-independent ratio is

|core size|1 cell|8 cells|32 cells|4096 cells|
|---:|---:|---:|---:|---:|
|0|1.224|1.102|.859|.105|
|3|1.224|1.026|.869|.759|
|9|1.224|1.120|1.097|1.088|
|12|1.224|1.224|1.224|1.224|

Here $c=1$. At zero overlap, shortening the block to $1/16$ reduces the one-cell ratio to 1.007 and the eight-cell ratio to .989. At $k=1$ reducing sharing to $c=.5$ gives an eight-cell ratio of .977. The linear-count control $m=1$ gives a one-cell ratio .739 at full sharing. The transition depends on rate, nonlinearity and overlap, not just on marginal firing rates.

The program sums through 36 arrivals for each independent count. For a marginal cell with Poisson mixing mean at most 3.64 the omitted tail is bounded by the corresponding second-moment Poisson tail. For a cross product use $Y_1Y_2\le(Y_1^2+Y_2^2)/2$ and a union bound, or condition on the oversized component and use the bounded remaining Poisson moments. The values are rounded numerical illustrations. Very low firing rates can give large ratios with poor absolute discrimination.
