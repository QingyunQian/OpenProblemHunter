# Stationary word frequencies with directional lexical turnover

## How demand and word identity can evolve at different rates

A topic may persist even as different words come to express it. Conversely, a word can move between widely different amounts of use as it gains or loses ground in a niche. Model the finite vocabulary in an observation period by $n=2N$ positive usage opportunities. Each has one incumbent lexical type, possibly used across many contexts. The total can be fixed even while types are continually born and lost. There are two dynamics, one for amounts of use and one for competition between incumbents. Both change the frequencies of individual words.

### 1. Generating and evolving the amounts

Suppose demand accumulates multiplicatively at rate $g>0$ during the age of an opportunity, and the opportunity is reset to unit demand by a Poisson clock of rate $b>0$. In a reference stationary population the age $A$ has $\Pr(A>t)=\exp(-bt)$ by absence of resets. Therefore $X=\exp(gA)$ has
$$
 \Pr(X>x)=x^{-1/s},\quad x\ge1,\qquad s=g/b.
$$
Rates of similar magnitude give a slope near one. To permit a break take the growth rate to be $bs_2$ before age $a_*$ and $bs_1$ afterwards. With $U=\exp(-bA)$ uniform and $u_*=\exp(-ba_*)$, this gives
$$
 X=Q(U),\qquad
 Q(u)=\begin{cases}
 u_*^{-s_2}(u_*/u)^{s_1}&u\le u_*,\\
 u^{-s_2}&u\ge u_* .
 \end{cases}
$$
Thus the best established demands determine the head slope. This growth model generates a distribution for capacities. During lexical turnover use the following *conservative* evolution of that distribution, in place of independent resets. Draw $n$ independent capacities and order them $x_1>\cdots>x_n$. The frequency at rank $r$ is $f_r=x_r/S$, $S=\sum x_i$.

At each step redistribute the sum of an adjacent pair, holding its neighbours fixed. If the sum is $v$, propose a uniform new upper value $a$ in the interval where $a>v-a$ and both values stay between the two neighbours and above one. Accept with probability
$$
 \min\left(1,\frac{d(a)d(v-a)}{d(x_i)d(x_{i+1})}\right),
$$
where $d$ is the density generated above. One may update many pairs with an untouched site between pairs, randomizing the chosen indices independently of the state. The proposal interval depends only on the fixed neighbours and sum. The ordered product density is invariant, since forward and backward accepted flows both use the smaller of the two product densities times the same proposal density. This argument applies conditionally on the total as well. It gives genuine time variation of the ranked frequencies. Neither a prescribed ranked curve nor a deterministic permutation of an unchanged frequency list is needed.

At every date $x_r$ has the law of $Q(U_{(r)})$ for ascending uniform order statistics. Since the mean of $U_{(r)}$ is $r/(n+1)$ and its relative variance is at most $1/r$, $x_r/Q(r/n)\to1$ in probability for growing $r$. Uniformity on $r\ge m$ as $m\to\infty$ follows by summing the exponential binomial tail bounds for the counts below $(1\pm\epsilon)r/n$. Normalization by the common $S$ preserves slopes. The very first ranks can fluctuate, and the finite vocabulary avoids any infinite-mean normalization issue.

### 2. Directional competition

Partition opportunities into a fixed finite number of classes. Each class has a direction of drift, up or down in rank, and a susceptibility $d_c$ in $(0,1]$. Include both directions, with lower susceptibilities for protected grammatical or basic-vocabulary niches. Assign matching classes to $r$ and $r+N$, $1\le r\le N$. For example, repeat a fixed pattern of classes. A label stays in its class while alive. The two directions idealize rising and waning careers over the observation scale.

At each date let $z_c=d_c(1+\rho_c Z)$, with a bounded shared topic shock $Z$ of mean zero and signed loadings, independent of the demands. Choose uniformly positive multipliers, with constants below chosen so all probabilities lie in $[0,1)$. Different topics may have their own shocks. Given demand and shocks use two sorts of change.

1. **Large moves.** Mark position $r$ with probability
$$
 p_r=a z_{c(r)}x_r^{-\beta},\quad \beta>0.
$$
Use one independent uniform variate per pair $(r,r+N)$, shared within that pair. Whenever the upper position is marked the lower is also marked. If both are marked, move the incumbent in the favoured direction to the other position, retire the displaced word and introduce a fresh word at the vacated position. If only the lower position is marked, replace its word by a fresh one. Thus rare words have more opportunities for replacement, and many crossings involve surviving words.

2. **Smaller shifts.** Among unmarked positions activate independently with probabilities
$$
 h_r=h_0 z_{c(r)}\Phi((\log r-\mu)/\sigma),
$$
where $\Phi$ is the standard normal CDF. For example a fractional competitive disturbance has lognormal magnitude, and matters once it exceeds the relative spacing scale $1/r$ of a power curve. This gives the indicated activation law with a separate probability of exposure. In each class order its activated positions in the drift direction. Shift each incumbent to the next position on this list, retire the last one and fill the first with an innovation. An empty list does nothing. A singleton receives a replacement.

Use independent diffuse identifiers for new words, so no identifier is born twice. Conditional on the ranks and the update choices, the new identifiers and all surviving ones occupy distinct slots. Consequently a product of uniform identifiers is stationary under this update, with the class mark determined by the slot. This is the stationary *labelled* process, even though transitions are directed. Topic-dependent drift, protection and frequency-dependent replacement are non-neutral. A larger susceptibility raises changes at matched demand and rank. The frequency spectrum remains stationary regardless of their strength because competition reallocates the use available in each niche. Every label disappears eventually for finite $n$ and bounded multipliers bounded away from zero. Indeed $S$ is fixed on a path, so the chance of a change at its current slot has a positive lower bound. A surviving label moves strictly in its direction at every change and can do so at most $n-1$ times.

### 3. Exact observables and scaling

**Threshold flux.** Fix a frequency threshold and let $K\le N$ slots initially exceed it. First hold the cut at rank $K$. Each marked rank up to $K$ contributes one exit from the top set and one entry. Each class with at least one smaller shift in the prefix contributes exactly one of each, by telescoping along its ordered list. Count absent words as having zero frequency. The conditional expected one-way flux is therefore
$$
 L_K=\sum_{r\le K}p_r+\sum_c\left[1-\prod_{\substack{r\le K\\c(r)=c}}(1-(1-p_r)h_r)\right]. \tag{1}
$$
Pair sharing introduces no dependence between different ranks in this prefix. Redistribution can change the number above the frequency threshold by at most one, since only one ordered pair can straddle it. Thus each directional count has error at most one relative to the fixed cut. The distinction between many rank changes and a smaller number of threshold crossings is essential.

Within a single power regime $x_r\simeq C r^{-s}$, for a periodic class composition the first sum scales as
$$
 \frac{a\bar z}{1+s\beta}\, C^{-\beta}K^{1+s\beta},
 \qquad \nu_{\rm flux}=1+s\beta .
$$
Here $\bar z$ is the pattern average. This follows by summing powers and the order-statistic concentration above. The first $o(K)$ terms are negligible by monotonicity of $x_r^{-\beta}$ and bounded factors. For the second regime take $K$ well beyond the break, or keep the earlier sum explicitly in (1). For a moving threshold use the same uniform estimate at the realized $K$. A scaling range requires the leading sum to exceed the bounded class correction. Conditional fluctuations from marked positions have variance at most their expected count. Thus the superlinear law persists with stationary competition at every date, with scatter and possible amplitude modulation by topics. It cannot extend past vocabulary saturation. At any fixed lag of $j$ periods the expected loss across a fixed rank cut is between the one-step value and $j$ times that value, since an exiting label cannot return and the total losses are bounded by the sum over steps. At a frequency cut the moving boundary adds at most $j$ positions relative to a fixed initial cut.

Pechenick et al. report frequency slopes of about 1.14 and 1.95 and rank-flux slopes of 1.23 and 1.47. A common illustrative $\beta=0.23$ predicts 1.2622 and 1.4485. The two independently inferred responses are about 0.202 and 0.241. This is approximate agreement, with a discrepancy that could test the single-response assumption. A piecewise elasticity of the hazard with respect to demand, continuous at the demand break, fits both slopes exactly at the cost of another parameter. These comparisons use published slopes, not a new corpus fit.

**Rank diversity.** No label can return to a rank once displaced. Therefore the number of distinct labels observed at rank $r$ in $T$ consecutive snapshots is exactly one plus its number of changes. Its expected fraction is
$$
 \mathbb E D_r(T)=\frac1T+\frac{T-1}{T}\mathbb E[p_r+(1-p_r)h_r]. \tag{2}
$$
Small exposure and large demand give a stable head, threshold activation gives a transition broad in log rank, and exposed rare words give a diverse tail. When the large-move rate is small in the transition zone the leading variable term is a normal CDF in log rank. Protected classes have a lower change probability at matched rank under a common shock law. The quantitative prediction relates diversity to the one-step retention probability without an additional time-scale parameter. Returns and reversals of real word careers would reduce diversity relative to this prediction.

Equations (1) and (2) coexist because coordinated shifts alter many ranks for each net crossing. A simulation in the accompanying files checks the exact counting identities and forecast averages. The construction addresses existence of compatible dynamics. The growth rates, exposure distribution and protection of certain classes are model inputs with explicit consequences. Unique inference of these inputs, historical reversals of careers and corpus sampling errors lie outside the existence result.
