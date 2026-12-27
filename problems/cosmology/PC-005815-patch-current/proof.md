# Which upward events count in a local Wheeler–DeWitt rate equation?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The two quantities to distinguish are the inclusive production rate and the rate at which the **selected patch** acquires a daughter record. I give a non-identifiability result at the level of decohered local rate equations, the exact rule under a geometric patch prescription, and sharp odds when the prescription at a tunneling surface is unspecified. Even the complete distribution of records in an inaccessible exterior need not fix an interior continuation. No semiclassical black-hole tunneling amplitude is computed here.

## 1. Local current

Use the current convention of Hassfeld et al., Eq. (6). With nonterminal states as columns, source $J$, occupations $p$, ordinary transition rates $\Gamma_{i\to j}$ and terminal loss $t_i$,
$$
 Lp=J,\qquad L_{ii}=t_i+\sum_{j\ne i}\Gamma_{i\to j},\qquad L_{ji}=-\Gamma_{i\to j}.
$$
Occupations are unnormalized. Take a finite transient landscape so $L^{-1}$ exists and is nonnegative, as follows by integrating the killed Markov semigroup. Count observers at successful reheating by $w_i h_i p_i$, where $h_i$ is the rate of this exit and $w_i$ the number weight per successful exit. This avoids counting long residence as additional starts.

Consider events at parent $k$ with hazard $\mu$ per unit parent patch time. If input data are per four-volume the conversion to a per-patch hazard is required first. Follow the marked local history through one event until the next ordinary patch label. Let $b_j$ be its probability of exiting to $j$, including a possible return to $k$; the missing probability is terminal. If no observations of interest occur in the excursion, exactly
$$
 L' = L+\mu (e_k-b)e_k^T,\qquad
 p'=p-\frac{\mu p_k L^{-1}(e_k-b)}{1+\mu e_k^TL^{-1}(e_k-b)}. \tag{1}
$$
Indeed remove one unit of current per encounter and return the exit distribution. Substitution gives the second formula. We assume the modified chain is transient. The denominator is then positive, e.g. by the ratio of the two transient determinants. For a transient hidden chain with subgenerator $-H$, entrance distribution $v$ and matrix of visible exit rates $F$, $b=FH^{-1}v$ by integration. Equivalently eliminate the hidden populations from the stationary equations. This also shows why waiting times do not rescale the returning **flux**. They affect hidden occupations.

For one retained endpoint there is at most one next label. An inaccessible daughter with an undisturbed parent has $b=e_k$, and cancels identically, even with a large inclusive rate. Capture and termination give $b=0$ and a pure sink. A mixture contributes a daughter rate $\mu b_j$ **and** the specified depletion of the parent. Feeding a daughter while retaining every parent would require a branching or additional source prescription. Applying ordinary detailed balance to this added rate is a further independent dynamical assumption.

With a causal patch defined by the past of a marked endpoint, an inflating region disjoint from that past supplies no reheating record there. In particular, a classically inaccessible child behind a nontraversable throat has zero weight for every marked continuation confined to the exterior. A horizon in the diagram of a distant observer alone does not say which endpoints were marked. For histories whose future endpoint is not specified across a nonclassical matching, one must supply that matching. Counting an independently created daughter patch in $J$ and also treating the same creation as a unit local transition double counts it.

## 2. What the inclusive data cannot determine

For a decohered step, let $V$ be the isometric event update including an environment, $\rho_k$ a normalized incoming patch, and $\Pi_j$ mutually orthogonal projectors onto the next local records. Then
$$
 b_j=\mathrm{Tr}(\Pi_j V\rho_k V^\dagger).
$$
For example the event amplitude can append the same exterior black-hole record $|E\rangle$ in each branch, tensor a labeled hidden register with amplitudes $\sqrt{b_j}$ and $\sqrt{1-\sum b_j}$ for termination, and copy the labels to an unobserved environment. Carry the original input in another unobserved register to preserve inner products. A no-event branch with a distinct flag gives event probability $\mu\,dt$ at a small step. Every such dilation has the **same** reduced state on the common exterior records, for all incoming states. If a continuation later exposes a distinguishable record there, that record is extra data and the indistinguishability premise no longer applies.

This construction proves sharp non-identifiability from the inclusive event data alone in the rate model. It does not establish that every dilation is a semiclassical geometry. For prescribed allowed local continuations one simply deletes prohibited labels. For example fixing a terminal fraction $q$ and allowing either parent return or selected daughter $B$ gives the entire interval $0\le b_B\le1-q$ at this level. From (1), along a line of such probabilities any ratio of two positive linear currents is fractional linear. Its extrema occur at the endpoints. More generally, over a convex polytope of exit rules the extrema are attained at vertices, since after clearing the positive common denominator a ratio at a mixture is a denominator-weighted mean of the ratios. This gives bounds even without a unique continuation law.

## 3. A landscape with two viable slow-roll exits

In reduced Planck units take effective de Sitter entropies $(3S,2S,S)$ for a parent $P$ and plateaus $A,B$, with $S=10^{13}$. For specificity use the leading slow-roll screen $A_s=2.1\,10^{-9}$, $n_s=0.965$, $r<0.01$. With $V_i=24\pi^2/S_i$ take potential parameters $\epsilon_i=1/(S_i A_s)$ and $\eta_i=(n_s-1+6\epsilon_i)/2$. Then $V_i/(24\pi^2\epsilon_i)=A_s$, $1-6\epsilon_i+2\eta_i=n_s$ and $16\epsilon_i<0.001$ on both plateaus. These define viable candidates under a specified pivot screen, without claiming a likelihood fit. For example take $V_i(1-\sqrt{2\epsilon_i}\phi+\eta_i\phi^2/2)$ starting at $\phi=0$, with a hybrid exit at 55 slow-roll e-folds. Such an exit exists since $V/|V'|$ integrates to more than 55 already on $[0,2]$: the numerator in units of $V_i$ exceeds 0.94, the slope magnitude is at most $0.01+0.0175\phi$, and $0.94\log(4.5)/0.0175>55$. The pivot entropy represents the coarse plateau. The post-reheating histories are terminal to this calculation with equal positive observer weights.

Set $x=e^{-S}$. Hartle–Hawking creation sources proportional to $e^{S_i}$ give $J=(1,x,x^2)$ after a common normalization. Use a common time unit, successful reheating rates one, and
$$
 A,B\to P:\ d=1/100,\qquad P\to A:\ dx,\quad P\to B:\ dx^2,\qquad
 P\to\text{terminal}:\ t=1/100.
$$
The ordinary rates have the entropy detailed-balance ratios. Add an inclusive black-hole event hazard $\mu=10^{-12}$ in $P$, a terminal fraction $q=1/4$, a fraction $\alpha$ selected into $B$, and return the remainder to $P$. These are specified model parameters. Write $z=\mu\alpha$, $D=1+d$, $C=D+d(x+x^2)$ and $H=D(t+\mu q)+d(x+x^2)$. Solving **with recycling** gives
$$
 p_P=\frac{C}{H+z},\quad
 Dp_A=x+dx p_P,\quad Dp_B=x^2+(dx^2+z)p_P .
$$
The independent parent equation is $(t+\mu q+z+d(x+x^2))p_P-d(p_A+p_B)=1$. Thus
$$
 \frac{W_B}{W_A}=x+\frac{z C}{x(H+z+d C)},\qquad
 W_B> W_A\quad\Longleftrightarrow\quad
 z>\frac{x(1-x)(H+dC)}{C-x(1-x)}. \tag{2}
$$
The ratio increases strictly. With exterior-only survival $\alpha=0$ the low plateau wins by $e^S$, unchanged even by the sink in this symmetric branching example. With $\alpha=1/2$ the ranking reverses. Indeed $x<10^{-20}$, $C>1$, $H+dC<0.03$, and the threshold is less than $0.04x$ while $z=5\cdot10^{-13}$. At fixed $q$ the sharp allowed odds run from $x$ to (2) evaluated at $z=3\mu/4$. This comparison uses no subtraction of nearly equal huge exponentials.

The exterior rule therefore has a definite zero daughter current. An alternative matching allowing the marked patch to emerge on the daughter branch can be overwhelmingly important at the same inclusive hazard. Deciding which matching a particular quantum-gravitational transition realizes requires extra physical input on that branch. In particular the reversal is conditional and is not a prediction of Farhi–Guth–Guven tunneling.
