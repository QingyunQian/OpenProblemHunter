# PC-10221 · Leak reverses the population gain for 32 coincidence readouts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10221) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12119#issuecomment-8175913339) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/cafc824d4f805099be7c85dc1d165ce5828c2331/problems/biophysics/PC-010221-overlapping-readouts)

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

## When leak changes the count

The long-leak $m=7$ table is a control since $\tau=10$ counts every seventh input. For example, the exact guarantee holds when $\tau\ge-1/\log(5.22/6)$. The following independent calculation uses event times, full reset and the same threshold 6.22 even when that guarantee fails. Here $\mu=2,c=1$. For disjoint afferents and 32 readouts the shared-to-independent ratio changes as follows. Parentheses contain one estimated standard error.

|block count $k$|$\tau=.5$|$\tau=1$|$\tau=10$|
|---:|---:|---:|---:|
|1|2.276 (.009)|1.662 (.002)|.859 (exact count mixture to displayed precision)|
|2|2.010 (.008)|1.413 (.002)|.729 (.001)|
|4|1.736 (.006)|1.268 (.002)|.798 (.001)|

At $\tau=1,k=1$, the gain survives up to 128 cells in the tested disjoint grid (ratio 1.399) but disappears by 4096 (ratio .387). At 32 cells the actual discriminabilities are .161 and .268, compared with .469 and .403 for long leak. A larger ratio can coexist with **lower** discrimination in both conditions. For $r=3$ or 9 common inputs at $\tau=1,k=1$, the ratios are respectively 1.397 (.007) and 1.603 (.003) at 32 cells, and 1.068 (.015) and 1.586 (.004) at 4096. Shortening the noise blocks weakens the disjoint gain at $\tau=1$, with all marginal laws matched within each comparison.

### How to integrate the joint output

For disjoint cells condition on common signs in all $k$ blocks. Use sorted independent uniform timestamps given a proposal count $j$ in one window. For block rates $L_b$ and proposed counts $j_b$, weight the output and its square by

$$
e^{-\sum_b L_b/k}\prod_b L_b^{j_b}/j!.
$$

This follows by dividing the ordered Poisson density by the uniform order-statistic density $j!$. The simulator updates the voltage analytically between events. Average weights over the independent binomial mixture separately in each block for baseline cells. For common rates keep each of $2^k$ sign vectors separate. The cross moment for distinct disjoint cells is the average product of their conditional means, including the same common sign vector in both factors. The independent case has exactly zero covariance. Its jackknife uses the linearization of the squared mean, which preserves that cancellation to first order.

The overlap check uses three Poisson proposals with means $7f$, $f=r/12,1-r/12,1-r/12$ for the common and two private inputs. Reuse the common event times. For a group count $j$ and true mean $Lf$, the likelihood ratio is $e^{(7-L)f}(L/7)^j$. Integrate these factors separately for independent sign groups and jointly for a common sign, weighting the product of the two output counts. The means and squares use the more precise marginal integration above.

For each $j=7,\ldots,23$ the marginal calculation averages 16 independent batches of 1800 timestamp proposals. At rate at most 3.64 the missing second moment is bounded by $E[J^2\mathbf1_{J>23}]<9\times10^{-10}$ for a Poisson count of mean 3.64. For the overlap product use 100000 samples per batch without count truncation. The tables use plug-in moments and delete-one-batch jackknife standard errors, with common random numbers across conditions. Products of estimated conditional means have finite-sample bias of order inverse sample count. Standard errors concern Monte Carlo sampling, not a validated error bound on the ratio.

### A specified unequal-weight network

Split the 32 disjoint cells into two groups of 16 with per-input weights 1 and 1.11 respectively. All other parameters stay fixed. Conditional on each stimulus and common signs let $m$ denote the two conditional means and $s^2$ the conditional within-cell variances. The covariance of the two group averages is

$$
\operatorname{Cov}(m)+\operatorname{diag}(E s^2)/16.
$$

Use the two group mean shifts and the inverse of the pooled matrix to obtain the exact optimal linear formula. Permutation symmetry within each group implies a within-group centered weight has zero signal and zero covariance with either group mean. The optimum is therefore unchanged by compression to group averages. The quadrature starts at six arrivals. At $k=1$ the gain ratios for leak times .5, 1 and 10 are 1.961 (.0035), 1.407 (.0013), .649 (.00002). At $\tau=1$ shortening the block from one to one quarter lowers the ratio to 1.127 (.0011). The tested rank-two covariance stays positive definite. These examples vary weights across cells but retain exchangeable afferents within each group.


## Scope of the conclusion

The analytic criterion covers identical core-plus-private readouts with blockwise two-valued rates. Event-time calculations test finite leak, overlap and a separate unequal-weight example. General heterogeneous connectivity and arbitrary covariance kernels remain open.

[Sources and reproduction](README.md)
