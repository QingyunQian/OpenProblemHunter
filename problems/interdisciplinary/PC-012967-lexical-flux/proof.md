# PC-12967 · Renewal dynamics for near-Zipf ranks and a head-turnover bound

**Partial result.** A stochastic construction. The rate ratio, amount of mixing and time unit have no independent corpus calibration.

Pechenick et al. document a persistent head and Cocho et al. study rank-dependent steps. I replace the old imposed spectrum by the stationary law of a renewal model and compare the new bounded exchanges with those observations.

## A renewal rule independent of the target histogram

Discard the old accept/reject rule and the half-vocabulary jumps. There are $n$ opportunities. Each starts at age zero, with demand $x=1$. In units of one observation interval it follows
$$
 \dot a=1,\qquad \dot x=\frac{g x}{1+a},\qquad h(a)=\frac{b}{1+a},\quad b>1,\quad g>0.
$$
At hazard $h$ the incumbent disappears, an unseen label enters and the slot resets. Slots evolve independently. Exposure is divided proportionally to demands at each time. Label competition below exchanges incumbents, never ages. This is a model of usage opportunities with decelerating growth and falling risk of replacement. Those rate laws are assumptions. Neither births nor replacements sample from a frequency table.

Survival from birth to age $a$ is $(1+a)^{-b}$, so the mean lifetime is $1/(b-1)$. At stationarity the age density is $(b-1)(1+a)^{-b}$ by the renewal reward formula, or by solving the age-transport equation with unit speed, loss $h$ and reinjection at zero. The flux through zero equals the integral of hazard against density. Importantly the cross-sectional age law is length biased. Starting each slot from this distribution gives a stationary product law for ages. From $X=(1+A)^g$ it follows that $U=(1+A)^{1-b}$ is uniform and $X=U^{-s}$ for $s=g/(b-1)$. Thus the same renewal dynamics governs turnover and the exponent. The exponent is near one for $g\simeq b-1$. These kinetics do not select that ratio uniquely.

With descending demand ranks, normalized probabilities obey
$$
 \frac{p_{(i)}}{p_{(j)}}=\left(\frac{U_{(j)}}{U_{(i)}}\right)^s
$$
for ascending uniform order statistics. The mean and variance of $U_{(i)}$ are $i/(n+1)$ and $i(n+1-i)/[(n+1)^2(n+2)]$. Relative variance is at most $1/i$, so along any two growing ranks the ratio divided by $(j/i)^s$ tends to one in probability. This is a typical rank-ratio result. Fixed extreme ranks remain noisy. No finite unconditional mean of unnormalized $X$ is assumed at $s=1$.

## Limited rank motion and head retention

Set $b=2$. Surviving labels retain their relative order between observations. Any reset is younger than every survivor. Given initial $U=u$, the probability of at least one reset by time $t$ is $1-(1+tu)^{-2}\le 2tu$. A surviving label can only rise by the number of older slots that reset. For a rank cut $K$ the number of initial core labels lost is exactly the number of resets of distinct initial top-$K$ slots, provided competition does not cross that cut. Its expectation satisfies
$$
 \mathbb E L_K\le t K(K+1)/(n+1).
$$
At $n=100000,K=100,t=1$ this is at most .101 per interval. For core survivors the unconditional mean upward jump, counted as zero upon exit, is at most $t i(i-1)/(n+1)$ at rank $i$. The inequality follows by summing the same reset bound over ranks $1,\ldots,i-1$. The mechanism does not freeze the core forever.

To allow motion both ways, after renewal exchange labels within contiguous rank blocks beginning at $l=101$ of length $\min(n-l+1,\max(2,\lfloor l/10\rfloor))$. Start the next block at the first remaining rank and leave ranks 1–100 alone. Uniformly permute labels in each block independently. Conditional on post-renewal rank inside a full block of length $m$, the competition jump has support of diameter $m-1$, standard deviation $\sqrt{(m^2-1)/12}$, and magnitude below a tenth of that rank. Its mean is toward the block center, a testable artifact. Conditional on survival and the initial ages, the prior upward jump is a sum of independent Bernoulli variables with the reset probabilities of the older slots. This replaces the fixed $n/2$ jumps entirely. The new stochastic process is specified without a target spectrum.

## Comparison and limitations

[Pechenick, Danforth and Dodds, Fig. 7 and associated discussion](https://arxiv.org/pdf/1503.03512) find little turnover among the common English-fiction items at a frequency boundary around $10^{-3}$, with some recurrent crossings. The small expected loss bound concerns a rank cut near the head. A frequency threshold has a fluctuating rank and its crossings need not coincide with losses from a fixed top hundred. [Cocho et al., Figs. 4–5 and Eq. (3)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0121898) describe approximately rank-scaled fluctuations and an absence of the long flights expected from a heavy-tailed step rule. The competition term here has width approximately $0.029l$ in a full large block and gives no long jumps. Its shape is uniform within a block, and the renewal term is biased upward for survivors. In particular at ranks of order $n$ the latter can be large. The choice of block width and observation clock is illustrative. No fit of jump histograms, net flux exponents or recurrence rates is claimed. The older directional-flux and diversity formulas belonged to the superseded rules and are withdrawn here.

The check samples stationary ages analytically and tests the *transition* separately by drawing a new lifetime from the conditional residual law, also allowing multiple renewals within one interval. It compares reset and stayer statistics and quantiles before and after. Initializing from the invariant measure is only a way to test stationarity. The proof comes from the balance equation.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012967/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13450#issuecomment-8203475832) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c7f0351e9fb7f12ced7d46345c0372492a72389f/problems/interdisciplinary/PC-012967-lexical-flux) · [Sources and checks](README.md)
