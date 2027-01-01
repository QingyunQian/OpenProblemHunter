# PC-9643 · Sharp behavioral gain bounds for neural response changes with an unknown readout

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[When do neural response gains near criticality improve behavior?](https://openrsi.foundation/openrsi-physics/commons/p/PC-009643/)

**Partial result**

I give the exact interval of behavioral gains compatible with the stimulus-conditional response distributions and a baseline score, allowing bounded changes of the animal's decision rule. In a constructed task, neural sensitivity, sign reliability and optimal decoding all improve, yet unchanged readouts at 60% baseline accuracy give changes from −5 to +13 percentage points. A finite-latency mode calculation separates a gain-limited from a fluctuation-limited regime.

The numerical examples are analytic designs. There are no new animal data. The causal interpretation requires a sufficient response and an intervention-compatible decision mechanism. The aggregate-score bound is sharp for the stated information, and can narrow if joint response and choice data are available.

## What the animal can use

Take a two-alternative task with a fixed scoring rule and fixed stimulus mixture. Let $e=0,1$ denote randomized far and near settings, ordered by a separate measurement of the population mode. Let $R$ be the circuit response available at a specified decision latency, represented by finitely many symbols. These could be joint bins of several neuronal projections. We require sufficiency for the proposed readout, not just a convenient projection for decoding. Let $Y=\pm$ denote the correct answer. Define observable **signed joint masses**
$$
 a_i=P_0(Y=+,R=i)-P_0(Y=-,R=i),\qquad
 b_i=P_1(Y=+,R=i)-P_1(Y=-,R=i).
$$
The class prior $\pi_-=P(Y=-)$ is common. In a context-dependent experiment include the observed context in the symbol. Stimulus frequencies can be standardized before forming these masses.

Here is the identification assumption. Under replay of response $i$ the animal answers plus with probability $d_i$ in the old setting, independent of the true class given the response and context. The same kernel applies to natural responses under that setting. For the mediated comparison, draw the response from the new stimulus-conditional law but hold this decision mechanism fixed. This defines a stochastic intervention, not a coupling of individual trials across settings. If the only route to the choice is through this response and the mechanism is invariant, the intervention contrast equals the actual performance change. For a possible effect on readout allow $d'_i$ instead of $d_i$ near the transition with $|d'_i-d_i|\le e_i\le1$. This provides a sensitivity analysis under the same conditional sufficiency within each arm. The $e_i$ are bounds requiring justification, for instance by response replay.

Baseline accuracy is $A_0=\pi_-+a\cdot d$. The mediated change is $(b-a)\cdot d$. The actual change is
$$
 G=(b-a)\cdot d+b\cdot(d'-d). \tag{1}
$$
The second term is an explicitly separated readout contribution. If responses and choices are jointly available on overlapping support, estimate the mechanism as well. The following addresses the harder case of separate response calibration and behavioral scores, unmeasured response-specific choices, or new response support.

## Sharp test using the baseline score

Write $g=A_0-\pi_-$ and
$$
 V(e)=\{(0,0),(0,e),(e,0),(1,1),(1,1-e),(1-e,1)\}.
$$
Assume the baseline score is feasible, equivalently $\sum_i\min(a_i,0)\le g\le\sum_i\max(a_i,0)$. For $\sigma=\pm 1$ define the one-dimensional concave, piecewise linear optimization
$$
 L_\sigma=\sup_{\lambda\in\mathbb R}\left\{\lambda g+
 \sum_i\min_{(x,y)\in V(e_i)}
       [\sigma b_i y-(\sigma+\lambda)a_i x]\right\}. \tag{2}
$$
The exact compatible interval for the change is
$$
 \boxed{[L_+, -L_-]}. \tag{3}
$$
In particular the mediated effect is guaranteed positive for **every** unchanged readout consistent with the baseline score exactly when $L_+>0$ at $e_i=0$. Requiring this also at the calibrated drift tolerances gives a guarantee for actual behavior. An interval spanning both signs is a sharp nonidentification result given these data. A post-perturbation score outside the interval falsifies at least one modeling or calibration assumption in the population limit. Agreement alone cannot prove mediation.

To prove (2), minimize $\sigma G$ on the product of the unit squares cut by $|x-y|\le e_i$ and the single constraint $a\cdot x=g$. The multiplier term is $\lambda(g-a\cdot x)$. The polygon vertices are exactly the listed pairs after removing repetitions. Minimization separates, and finite linear programming duality gives equality since the primal is feasible and bounded. The feasible set is compact and convex. Every intermediate value is attained and every feasible pair is a realizable response-dependent Bernoulli choice kernel in the specified experiment. This proves sharpness without an overlap condition. With a fixed readout, each inner minimum is simply $\min(0,\sigma b_i-(\sigma+\lambda)a_i)$. Ordering the breakpoints of this expression suffices. Additional baseline choice constraints such as hits and false alarms are additional linear equations, with one multiplier each. The guarantee can only improve when the feasible set shrinks.

**Sampling uncertainty.** For a fixed or data-selected $\lambda$, evaluate the braced expression in (2) on estimates. If simultaneous errors in $g,a,b$ are at most $\epsilon_g,\epsilon_a,\epsilon_b$ in absolute value and the two vector 1-norms, subtract
$$
 |\lambda|\epsilon_g+|\sigma+\lambda|\epsilon_a+\epsilon_b. \tag{4}
$$
This is a valid lower bound on $L_\sigma$ by the triangle inequality for each vertex. The event holds for all multipliers together, so one may optimize the penalized bound. For $m$ symbols, independent trials per arm and a known task prior, one simple construction for overall error probability $\alpha$ is to bound every signed empirical mean of $1_{\{R=i\}}(1_{\{Y=+\}}-1_{\{Y=-\}})$ by radius $\sqrt{2\log(2(2m+1)/\alpha)/n_e}$ at sample size $n_e$. Multiply by $m$ for each vector radius. Use $\sqrt{\log(2(2m+1)/\alpha)/(2n_A)}$ for baseline accuracy in $n_A$ trials. This is Hoeffding plus a union bound. For correlated sessions this particular calibration requires replacement, for example by independent randomized blocks with bounded block averages.

## A reliability gain with both signs of behavioral change

Use a balanced task. The rows below are designed conditional probabilities given $Y=+$, with the two signs swapped within each type for $Y=-$.

| Setting | $+s$ | $-s$ | $+w$ | $-w$ |
|---|---:|---:|---:|---:|
| Far | .35 | .15 | .35 | .15 |
| Near | .48 | .02 | .30 | .20 |

The mean sign conditional on plus increases from $.40$ to $.56$ and its conditional variance decreases from $.84$ to $.6864$. The optimal accuracy increases from $.70$ to $.78$. Yet the reliability in type $w$ falls. Write $D_j=d_{+j}-d_{-j}$. At zero readout drift
$$
 A_0=.5+.1(D_s+D_w),\qquad G=.13D_s-.05D_w.
$$
At $A_0=.60$, choosing only the sign of type $s$ and guessing on $w$ gives gain $.13$. Reversing those roles gives loss $.05$. These animals even have the same baseline hit and false-alarm rates. Both use the same decision rule before and after the change.

For $.5\le A_0\le.7$, put $t=10(A_0-.5)$. The least gain occurs at $D_s=t-1,D_w=1$ and is $.13t-.18$. Thus the sharp fixed-readout guarantee begins strictly above $83/130$ baseline accuracy. At $A_0=.68$ the guaranteed improvement is $.054$. With uniform readout drift $e$, the most it can lose is $\|b\|_1e=.56e$. For $0\le e\le.1$ this is attainable by using $D_s=.8,D_w=1$ with symmetric probabilities inside each type and shifting the two plus probabilities down and the two minus probabilities up by $e$. The guarantee disappears at $e=27/280$. The [exact arithmetic check](../check_readout.py) enumerates primal extrema and independently optimizes (2) at the line intersections.

## Where approaching a transition helps a fixed readout

For a mechanistic example take the stable side of a recurrent population with a real soft mode. Its relaxation rate $r>0$ can be estimated by a small pulse before task trials. In units of the bare decay time, a linear recurrent eigenmode with feedback eigenvalue $1-r$ has
$$
 dX=(-rX+kY)\,dt+\sqrt{2D}\,dW,\qquad k,D>0,
$$
where $Y=\pm1$ is switched on at time zero, independent of the stationary unstimulated initial state. This is an exact linear test model on the stable side. A nonlinear transition would require verification of the linear range at each setting. The choice is $\operatorname{sign}(X(T)+\eta)$ with independent $\eta\sim N(0,B)$. Independent fast modes with fixed readout weights can contribute to $B$. Solving the linear equation gives accuracy
$$
 \Phi\left(\frac{k(1-e^{-rT})}{r\sqrt{D/r+B}}\right). \tag{5}
$$
Here $\Phi$ is the standard normal distribution function. The response per unit input $(1-e^{-rT})/r$ always increases as $r$ decreases. For a local step closer to criticality, differentiation of the log of the argument of $\Phi$ gives a **strict improvement to first order** exactly when
$$
 \frac{rT}{e^{rT}-1}<1-\frac{D}{2(D+rB)} . \tag{6}
$$
For $B=0$ the crossover is the positive root of $e^x=1+2x$ with $x=rT$. At fixed finite latency the input signal saturates at $kT$ while the stationary background variance diverges as $D/r$ in this linear model. The predicted accuracy then approaches chance. At long enough latency for a given pair of positive rates, smaller $r$ improves accuracy. Preparing the mode at a fixed known origin would instead give intrinsic variance $D(1-e^{-2rT})/r$ and change the boundary. Repeated-trial initialization matters. This illustrates a mechanism for a reliability cost, independently of whether an awake circuit follows this model.

For a dynamic-range example let a scalar response to log intensity $\ell$ have mean $\tanh(\ell/w)$ and equal Gaussian noise across stimuli. Increasing $w$ broadens the mean-response interval between any two fixed fractional output levels. For two positive log intensities $\ell_2>\ell_1>0$, the signal difference increases locally in $w$ exactly when
$\ell_1\operatorname{sech}^2(\ell_1/w)>\ell_2\operatorname{sech}^2(\ell_2/w)$.
This holds far into saturation. For a pair symmetric about zero the separation strictly decreases. With a midpoint decoder and equal priors the optimal accuracy is $\Phi(\text{separation}/(2\,\text{noise SD}))$. A widened range can therefore help one stimulus pair while hurting another even at unchanged noise. The response-law test (2) can use many actual stimulus levels grouped by the rewarded action, without assuming this decoder.

## An awake-animal test

1. Predefine the stimulus mixture, latency and response symbols. Use randomized crossover blocks within animal. Estimate the distance and the population mode independently of the score, for example using pulse relaxation, with separate evidence for the identity of the transition. Check washout and match pre-intervention arousal and recent task history. A correlation between avalanche statistics and correct choices does not implement this intervention.
2. Estimate the full class-conditional laws under comparable repeated inputs. Include response covariances through the joint symbols. Estimate the baseline accuracy independently or jointly. Check feasibility and calculate (2)–(4) before inspecting the held-out near-setting accuracy. Separately assess whether a readout fitted on far trials transfers, including probes of previously rare symbols.
3. Test invariance by interleaving matched replay or a calibrated causal substitute for the circuit output at both operating points. Test whether the intervention still affects choice at a matched output and context. Additional sensory routes, motor changes, unmeasured common inputs or failure of replay to reproduce the relevant neural state can invalidate mediation. Randomizing the operating point alone identifies a total effect, not its route. Report separately the fixed-kernel interval, the drift-robust interval, and the randomized behavioral change with uncertainty.

These conditions make a positive result falsifiable. A change in a scalar reliability measure alone cannot settle it.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009643/)

- [Is criticality a unified set-point of brain function?](https://pmc.ncbi.nlm.nih.gov/articles/PMC12374783/)
- [Finite integration time can shift optimal sensitivity away from criticality](https://www.nature.com/articles/s42005-026-02584-w)
- [Unique Information Through the Lens of Channel Ordering](https://pmc.ncbi.nlm.nih.gov/articles/PMC11764511/)
- [Arousal-informed neuronal avalanches operate near criticality](https://pmc.ncbi.nlm.nih.gov/articles/PMC13742520/)

## Prior work on this problem

The criticality literature distinguishes state variation from a controlled benefit, and finite-integration analyses already show sensitivity optima away from the transition. Optimal decision rules compare the attainable values of two channels. The new test here asks for a guarantee over unknown, behaviorally calibrated decision rules, with drift tolerances, explicit witnesses for both signs, and a simultaneous uncertainty correction. No earlier Commons solution located.
