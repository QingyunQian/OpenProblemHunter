# Uncertainty bounds for last-visited labels

Use natural logarithms and $`k_B=1`$. Denote the steady **microscopic** entropy production rate by $`\sigma`$. Write


```math
J_t=\sum_{\text{changes in }(0,t]}d_{ab},\qquad
 d_{ab}=-d_{ba},\qquad b_*=\max |d_{ab}|,\qquad
 j=\lim E J_t/t,\qquad v=\lim {\rm Var}(J_t)/t .
```


The label at zero is held over from the stationary past. In particular $`v`$ is twice the diffusion coefficient in one common convention. A single pair current uses weights $`+1,-1`$ on the chosen pair and zero elsewhere. With only two labels this current is bounded, so use at least three for a nonzero rate. The following answers give different tradeoffs between assumptions and observables.

* At **any placement**, a finite-window mean and variance give (1), including for inertia with the specified reversal correction.
* For even Markov dynamics at **arbitrary separated regions**, the long-time record gives (2). It uses one additional scalar, the second moment of the record intervals per unit time. The proof uses microscopic excursions but its bound requires no access to them.
* A placement test gives the stronger (3), $`\sigma\ge 2j^2/v`$. For finite networks the test is necessary and sufficient for the pathwise representation used in this proof. The **lower envelope at every prescribed nonzero $`j`$ and positive $`v`$** in this class is exactly $`2j^2/v`$, even requiring genuine arbitrary-length memory and direction-dependent times.
* For inertia (1) uses the parity cost $`B`$ and tends to zero for long windows with $`v>0`$. Section 5 replaces the former vacuous long-time bound by (4) using a centered force variation budget. For a translation-invariant inertial class the record-only bound (3) itself holds, with exact equality for constant force.

**Supplement.** [Equation (5) and the single-pair counterexample](counterexample.md) strictly improve (2) for positive variance and show why (3) needs a hypothesis even on a 40-state even-variable network.

These results concern label-pair currents. No renewal hypothesis on the record, independence of direction and time, or reversal symmetry of the recording rule is used. Bounds are zero for zero numerator and interpreted by continuity with positive numerator and vanishing denominator.

## 1. A finite-window relation without a Markov assumption on the data

Assume a stationary microscopic path law $`P`$ on the observation interval and an involutive reversal $`\Theta`$ including momentum flips if applicable. Require


```math
D(P\Vert P^\Theta)\le t\sigma+B .
```


For ordinary stationary even-variable local detailed balance without reversed controls one can take $`B=0`$. For an autonomous inertial system where the conditional forward versus physically reversed log path ratio is the medium entropy, with unchanged dynamics after reversal of the protocol, the stationary endpoint term is $`\log\rho(X_0)-\log\rho(\epsilon X_t)`$ instead of $`\log\rho(X_0)-\log\rho(X_t)`$, where $`\epsilon`$ flips odd variables. Thus take $`B=D(\rho\Vert\rho^\epsilon)`$ or an upper bound. This prescription requires the stated microscopic relation, e.g. no fixed magnetic field requiring a distinct reverse experiment. Milestones are invariant under $`\epsilon`$. Use separated closed regions for continuous paths or observed sets of states for jumps, with finite second moments of the change count. Endpoint conventions at jumps are immaterial almost surely.

For any $`t>0`$ put $`m=|E J_t|`$, $`s=\sqrt{{\rm Var}(J_t)}`$. Use $`z=0`$ if $`m\le b_*`$, otherwise take the unique root in $`(0,1]`$ of $`m\sqrt{1-z^2}=s z+b_*`$. Then


```math
\boxed{\displaystyle \sigma\ \ge\ \frac{[2z\,{\rm arctanh}(z)-B]_+}{t}.} \tag{1}
```


Indeed read **only the visits inside** the microscopic window, deleting consecutive repeats. Sum the weights between the resulting labels to obtain $`K`$. This word really does reverse, so $`K\circ\Theta=-K`$. It can differ from the recorded $`J_t`$ by at most one edge, the entrance into the first visited label. The argument only needs this comparison on the joint stationary realization. Recovering the first visit from the public record is unnecessary.

Orient the weight so $`EJ_t=m>b_*`$. With $`\delta=E(J_t-K)`$, the standard deviation of $`K`$ is at most $`s+\sqrt{b_*^2-\delta^2}`$. Thus for $`r=E K/\sqrt{E K^2}`$,


```math
m\sqrt{1-r^2}\le r s+\delta\sqrt{1-r^2}+r\sqrt{b_*^2-\delta^2}\le r s+b_*,
```


and $`r\ge z`$. Set $`M=(P+P^\Theta)/2`$, $`a=d(P-P^\Theta)/(2dM)`$. By reversal, $`E_PK=E_M aK`$, $`E_PK^2=E_M K^2`$, and


```math
D(P\Vert P^\Theta)=2 E_M a\,{\rm arctanh}(a)
 \ \ge\ 2r\,{\rm arctanh}(r).
```


Use $`r^2\le E_Ma^2`$ and convexity in $`a^2`$ from the positive power series. This is the sharp exchange-fluctuation step (two reversed atoms with opposite $`K`$ saturate it). There can be slack in the endpoint comparison. Maximize over windows and, if useful, add differences of label potentials to the weights before applying (1). The bound can weaken at large $`t`$.

## 2. Long windows without a placement test

Assume a stationary irreducible finite continuous-time chain with bidirected edges and even states, or a stationary uniformly elliptic overdamped diffusion with smooth coefficients on a compact connected manifold without boundary. In the latter case use finitely many pairwise positively separated, closed smooth domains with nonempty interiors. Use at least two positive-mass labels. Sampling the stationary microscopic state at spacing $`\Delta`$ gives a Markov kernel with stationary two-point relative entropy against its swap at most $`\Delta\sigma`$ by path contraction. This is the only thermodynamic input here.

Let $`W`$ be the sum of squared intervals **between record changes** per unit time in the stationary limit, equivalently the mean length of the interval covering a typical time (length bias). Then


```math
\boxed{\displaystyle \sigma\ \ge\
 \frac{2j^2}{(\sqrt v+|j|\sqrt W)^2}.} \tag{2}
```


In particular this is positive at nonzero $`j`$ for finite $`v,W`$. A smaller, microscopic substitute for $`W`$ will be clear from the proof.

### Sampled proof

Apply the rule first on the sampling grid. In this paragraph $`j,v,W`$ refer to this sampled process in physical units. Mark **every** sample in the observed union $`S`$, including consecutive samples of the same label. Form excursions from mark to next mark, with endpoints $`x,y\in S`$, duration $`\tau`$ and the whole intervening sampled word. Denote their stationary intensity measure by $`f`$ (law given a mark times $`\pi(S)/\Delta`$) and its reversal by $`f^R`$. Its two endpoint marginals coincide. Also $`\int \tau\,df=1`$ and $`\int d_{ab}\,df=j`$. These follow by partitioning the stationary sample sequence at the marks, where $`a,b`$ are the endpoint labels.

The density ratio $`df/df^R`$ is the product of single-step ratios $`\pi(dx)P_\Delta(x,dy)/[\pi(dy)P_\Delta(y,dx)]`$ along the word: interior nonmembership in $`S`$ is reversal-invariant. Summing the logs counts every microscopic sample step once. Thus with $`\mu=(f+f^R)/2`$, $`a_0=d(f-f^R)/(2d\mu)`$,


```math
2\int a_0^2\,d\mu\le\int\log(df/df^R)\,df\le \sigma .
```


The kernel $`H`$ for the next marked state given the present one has invariant probability $`\pi(\cdot\mid S)`$. Solve
$`(I-H)h(x)=E_x[d_{ab}-j\tau]`$. Its right side has zero invariant mean. At fixed mesh the one-step transition has a uniform positive minorization on $`S`$ (positive finite matrix or strictly positive continuous heat kernel). Hence $`H`$ does too, the return tail is geometric, and summing the centered iterates gives a bounded solution. Put $`D_0=d_{ab}+h(y)-h(x)`$. Now


```math
v=\int(D_0-j\tau)^2\,df .
```


Indeed the summands are martingale differences at marks by the strong Markov property. Sum over excursions **starting** inside the observation window, a predictable selection, and include the excursion straddling the right boundary. Orthogonality gives the displayed integral times the window length for the second moment. Telescoping $`h`$ and trimming the two boundary gaps costs bounded $`L^2`$ error at fixed mesh by the geometric tail. Such an error leaves the variance rate unchanged by Cauchy-Schwarz.

The correction preserves antisymmetry, so


```math
|j|=\left|\int a_0D_0\,d\mu\right|
 \le\sqrt{\sigma/2}\,\|D_0\|_{L^2(f)}
 \le\sqrt{\sigma/2}\left(\sqrt v+|j|\sqrt{\int\tau^2\,df}\right).
```


The grid record intervals are unions of whole excursions. Squaring their lengths gives $`\int\tau^2\,df\le W`$ by nonnegativity, proving (2) at fixed mesh. This is where the price of an unknown microscopic clock enters.

### Removing the mesh

Here are details to ensure convergence of the variance rates, which does not follow from convergence at fixed times alone. Use spacings $`1/n`$ and unit-time blocks.

1. A specified label is visited on a sampled integer time within a geometrically tailed number of blocks, uniformly from all initial states by the time-one minorization. The same holds into the stationary past by the reverse minorization. Visiting two specified labels in order at successive integers has a uniformly positive probability and forces a change. This gives uniform tails for memory initialization and the lengths to neighboring changes, including with a uniformly randomized sampling phase.
2. On bounded windows the continuous number of changes dominates the sampled count up to an initial edge. It has all moments uniformly on unit blocks. For chains use Poisson domination. For diffusions the positive separation and uniform small-time continuity in probability give some $`\eta>0`$ for which the probability of traversing the separation by $`\eta`$ is at most $`1/2`$, uniformly after each visit. The conditional Laplace transform of each successive crossing time at parameter $`1/\eta`$ is at most $`(1+e^{-1})/2`$. Iteration gives geometric count tails on fixed windows. Each new region hit is followed arbitrarily soon by interior visits almost surely (the smooth signed distance locally has bounded drift and a nondegenerate Brownian part at the boundary, hence immediate oscillation). Jumps likewise give intervals of residence. Thus fine grids recover each finite visited word after repeat deletion, with converging change times away from window endpoints. Stationary changes have zero probability at deterministic times. Using the past tail in step 1 gives convergence of unit-block rewards in $`L^2`$ and of the mean interval length around a typical time by uniform integrability. For the latter one may integrate the location of the typical time uniformly over one block, giving exactly the length-biased convention.
3. Block covariances are uniformly exponentially summable. For lag $`l\ge 4`$, initialize the later record arbitrarily at the integer halfway through the gap. The $`L^2`$ truncation error decays exponentially by steps 1–2 and the fourth moment bound. The truncated block is separated from the earlier one by a gap of order $`l/2`$. Conditional on the state at initialization its expected absolute reward is uniformly bounded by step 2, and time-one minorization mixes the microscopic state in total variation exponentially. Conditioning on the end of the earlier block proves the assertion. Therefore the covariance series for the variance per block converges to its continuous-record counterpart by dominated convergence. Bounded incomplete-block moments give the same rate for noninteger windows.

This proves (2) for the stated continuous models.

## 3. A sharp mean-and-variance-only asymptotic relation

### Networks

Delete the observed vertices. For **each** connected hidden component $`C`$ let $`S_C`$ be the labels adjacent to it. Require


```math
d_{ab}=h_C(b)-h_C(a)\quad(a,b\in S_C)
```


for some function on those labels. Equivalently, every triangle sum on that clique vanishes, automatic for at most two labels. Direct observed-to-observed edges are unrestricted. Under this test,


```math
\boxed{\displaystyle \sigma\ge 2j^2/v .} \tag{3}
```


Assign the microscopic antisymmetric weight $`d_{ab}`$ to direct observed edges, $`-h_C(a)`$ to entry from label $`a`$ into $`C`$, $`h_C(b)`$ on exit to $`b`$, and zero internally. The sum agrees with the recorded reward up to a uniformly bounded endpoint discrepancy by cutting at observed visits. Conversely if *any* microscopic antisymmetric edge sum agrees to bounded error on all paths, fix a center in $`C`$ and one leg from it to a representative of each adjacent label, internal to $`C`$ until the last step. Travel around a triangle of labels via the center, reversing and then reusing legs. All microscopic edge weights cancel over a lap. Repetition forces the label triangle sum to vanish. This proves necessity for this representation, without asserting that all other placements violate (3).

For completeness, for every unordered edge let $`f,r`$ denote the two positive stationary fluxes, $`a=(f-r)/(f+r)`$. Perturb to $`f(1+\theta a),r(1-\theta a)`$, dividing by the original stationary masses to get rates. This preserves those masses since all net currents multiply by $`1+\theta`$. The score of the dynamics at zero is a compensated jump sum with increments $`\pm a`$ and Fisher information


```math
t\sum_{\rm edges}(f-r)^2/(f+r)
 \le (t/2)\sum_{\rm edges}(f-r)\log(f/r)=t\sigma/2 .
```


The derivative of the mean microscopic weighted sum is $`tj`$. The score covariance identity and Cauchy-Schwarz give (3) on dividing by $`t^2`$ and taking the limit. The transfer back uses only bounded endpoint error at the unperturbed law. This also explains why applying a microscopic current bound directly to arbitrary recorded counts would require justification.

### Overdamped dynamics

Take a flat compact torus, smooth drift $`F`$, constant positive definite diffusivity $`D`$ (noise covariance $`2D`$), smooth positive stationary density $`\rho`$ and current $`u=F\rho-D\nabla\rho`$. Assume the usual $`\sigma=\int u^TD^{-1}u/\rho`$. If the reward equals a smooth Stratonovich line integral modulo bounded endpoints, perturb $`F`$ by $`\theta u/\rho`$. This preserves $`\rho`$, multiplies $`u`$ by $`1+\theta`$, and hence multiplies the mean rate of the line integral by the same factor (integrate the Stratonovich correction by parts). The path score has variance $`t\sigma/2`$ by the drift-change formula. The same argument proves (3).

A sufficient geometric test uses finitely many smooth separated closed domains with regular exterior components. On each such component require the same clique condition on its incident labels. Take a smooth function there equal to $`h_C(a)`$ on collars of the incident boundaries, using disjoint collars and smooth cutoffs. Use its differential on that component and zero on the milestones. This gives a smooth one-form as the differentials vanish on the collars. Between visits the integral is a primitive difference. Repeated contacts with the same domain give zero on completed such excursions. More formally one can cut the path at traversals between an inner and outer collar boundary: finitely many traversals occur on compact windows by uniform continuity, and segments remaining inside the zero-form collar contribute nothing. Only bounded primitive terms can be left at the endpoints. Ordered separated arcs on a ring pass this test, as do cross sections on the circle separating successive gaps (for the latter the same primitive construction works on intervals).

Apply (3) to any linear combination passing the test. Thus for several individually admissible currents with mean vector $`J`$ and covariance rate $`V`$, maximization gives $`\sigma\ge 2J^T V^+ J`$ with the Moore-Penrose inverse, since finite entropy forces the mean to annihilate the null space.

## 4. Optimality in the presence of long memory

Fix **any** $`j>0,v>0`$. Reverse the sign convention of the measured pair for negative $`j`$. Take a homogeneous continuous-time walk on a cycle of $`N=21k`$ sites. In clockwise order mark six sites indexed $`0,\ldots,5`$ with labels $`A,B,C,A,B,C`$ and outgoing gaps $`(1,2,3,4,5,6)k`$. Only the signed $`A`$ to $`B`$ pair is counted. All hidden intervals pass the test. Write $`X`$ for unwrapped displacement, $`c=2/N`$. The reward differs from $`c X`$ by bounded endpoints, since both microscopic edge sums have circulation two and their difference is a discrete gradient. Choose rates


```math
u_\pm=\tfrac12(v/c^2\pm j/c)
```


for large enough $`k`$ that both are positive. The two Poisson clocks give exactly $`j,v`$ at every such $`k`$. The dissipation is


```math
\sigma=(u_+-u_-)\log(u_+/u_-)=
 (j/c)\log[(1+jc/v)/(1-jc/v)]\longrightarrow 2j^2/v.
```


To verify memory, at label-change epochs the hidden site chain steps clockwise with probability


```math
p_i=\frac{1-r^{g_{i-1}}}{1-r^{g_{i-1}+g_i}},\qquad
 r=u_-/u_+,\qquad g_i=(i+1)k ,
```


by solving the two-sided hitting recurrence. In particular $`p_0\ne p_3`$. A label word determines each direction but leaves exactly two possible hidden lifts, three sites apart. Both have positive probability under the stationary event law. For at least one $`i`$ the probability of the loop clockwise then back differs on the two lifts. Otherwise set $`H_{i+1}/H_i=p_{i+3}/p_i`$ (consistent cyclically by multiplication). Equality of all such loop products forces the ratios of counterclockwise probabilities also to be $`H_{i-1}/H_i`$. Stochasticity then makes $`H`$ harmonic on the irreducible finite cycle, hence constant, contradicting $`p_0\ne p_3`$. Prepend one versus two repetitions of this loop to a common word going clockwise from $`i`$ to 0 and then around arbitrarily many full turns. The initial label prior is the same and the two final posterior odds differ by the nonunit loop ratio. Thus the next-label probabilities differ despite arbitrarily long identical suffixes. This proves unbounded memory for the embedded label sequence. Even keeping the times does not reset the two lifts: every positive-duration directional waiting density is strictly positive on either lift. The loop density ratio cannot be identically one because its integrated probabilities differ. If the predictions after one versus two prepended loops agreed for almost all independent prefix durations, that positive ratio at one arbitrary duration pair would equal its product at two arbitrary duration pairs almost everywhere. It would be constant and hence one. Conditioning on identical-duration suffixes multiplies both prior odds by the same positive likelihood ratio, so the dependence persists in the timed record (equivalently vary a remote prefix on sets of positive density).

Finally, starting at $`A`$ with positive mass on both lifts, the small-time probability of exiting clockwise by $`s`$ is of order $`s^k`$ and counterclockwise of order $`s^{3k}`$: count the minimum necessary microscopic jumps and use the all-one-direction shortest paths. Therefore even the waiting times conditional on the next label differ. For fixed $`k`$ take the long-time limit first. This establishes sharpness of (3), not a claim of simultaneous optimality of the more general (1) and (2).

## 5. Inertia

The finite-window relation (1) applies with the parity cost $`B`$ and the other assumptions there. For a fixed stationary process with finite $`B`$ and $`v>0`$, its lower bound tends to zero as the window tends to infinity. Indeed for $`j\ne0`$, $`1-z^2`$ is of order $`1/t`$ by the defining equation, giving a numerator of order at most $`\log t`$. For zero mean the bound is zero. I now give two complementary long-time results, one with a force-variation budget and one using only the record in a translation-invariant class.

### 5.1 A centered force bound

Use unit mass, periodic positions in $`d`$ dimensions and

```math
dq=p\,dt,\qquad dp=(F(q)-\gamma p)\,dt+\sqrt{2D}\,dW,\qquad D=\gamma T>0 .
```

Use a smooth $`F`$ and a smooth positive stationary density $`\rho`$ with finite second moments, square-integrable momentum score and sufficient decay to integrate by parts. Take single-bath local detailed balance with no parity-odd controls, so $`\sigma=\langle F\cdot p\rangle/T`$. Assume the reward agrees up to bounded endpoints with a smooth position line integral, for example by the placement construction. Put

```math
\bar F=\langle F\rangle,\qquad C=\langle|F-\bar F|^2\rangle .
```

With the differentiability conditions given below I get

```math
\boxed{\displaystyle \sigma\ge
 \left[\,2j^2/v-4C/D-4\gamma d\,\right]_+.} \tag{4}
```

Only an **upper bound on the variation** is needed. In particular any constant $`F_0`$ with $`|F(q)-F_0|\le h`$ gives $`C\le h^2`$ without needing its actual stationary mean. Even an unknown offset is immaterial if this range is known. One may also use half the squared diameter of the force range by taking two independent copies. This bound can be weak for slow driving. Section 5.3 gives a strictly positive application with nonconstant force.

Here is the proof. First apply the velocity-scaling information method of [Vu and Hasegawa](https://arxiv.org/abs/1901.05715). Put $`b=F-\gamma p`$, $`s=\nabla_p\log\rho`$. Near $`a=1`$ use the auxiliary stationary drift family

```math
\rho_a=a^{-d}\rho(q,p/a),\qquad
 b_a=a^2 b(q,p/a)+(a^{-1}-a^2)D s(q,p/a).
```

The position and momentum probability currents acquire factors $`a^{1-d}`$ and $`a^{2-d}`$ at the rescaled argument. Their divergences still sum to zero. The mean rate of the **line integral** scales by $`a`$. Its asymptotic variance rate at $`a=1`$ is $`v`$ by the bounded endpoint difference. No differentiability of a label-change functional in the sample path is needed.

Require finite initial Fisher information for $`\rho_a`$, differentiability of the path likelihood and the line-integral mean on each fixed window, with the usual drift-change score. For example it suffices that the initial density ratios and drift-change likelihoods be differentiable in mean square with the resulting score, as follows under local exponential moment bounds on the perturbation and its derivatives. The drift derivative at one is $`R=2F-\gamma p-3Ds`$. The score is the initial log-density derivative plus the martingale $`\int_0^t R\cdot dW/\sqrt{2D}`$, orthogonal to the initial term. Cauchy–Schwarz on the covariance of the line integral with this score, followed by division by $`t^2`$ and passage to the limit, gives $`2j^2/v\le\langle |R|^2\rangle/D`$.

Stationarity tested against $`\log\rho`$, $`|p|^2/2`$ and $`p`$ gives

```math
D\langle|s|^2\rangle=\gamma d,\qquad
 \langle F\cdot p\rangle=\gamma\langle|p|^2\rangle-dD,\qquad
 \bar F=\gamma\langle p\rangle .
```

The first identity follows by integrating the transport terms by parts, using phase-space drift divergence $`-\gamma d`$. Also $`\langle p\cdot s\rangle=-d`$ and $`\langle F\cdot s\rangle=0`$. Thus

```math
\sigma=\frac{\langle|\gamma p+Ds|^2\rangle}{D}
 =\frac{|\bar F|^2}{D}+\sigma_{\rm res},\qquad
 \sigma_{\rm res}=\frac{\langle|\gamma(p-\langle p\rangle)+Ds|^2\rangle}{D}\ge0 .
```

Keeping the work cross term **with its sign**, the information is exactly

```math
\begin{aligned}
 \frac{\langle|R|^2\rangle}{D}
 &=-3\sigma+4\langle |F|^2\rangle/D+4\gamma d\\
 &=\sigma+4C/D+4\gamma d-4\sigma_{\rm res}.
 \end{aligned}
```

Dropping only the final nonpositive term proves (4). The earlier version with the **uncentered** force square subtracted in (4) was vacuous, since the first line would force its bracket to be at most $`-3\sigma`$. I withdraw it and the inference based on treating the work as a tighter lower-bound correction. The new step is to charge the *mean* force square against a nonnegative part of the very entropy being bounded.

### 5.2 An uncorrected long-time class

Write $`q=(x,y)`$ with $`x`$ a circle of length $`L`$ and $`y`$ the remaining periodic coordinates. Let $`F=(f(y),G(y))`$, including the possibility of no transverse coordinates. Use independent noise components and a stationary nonanticipating process. The $`y`$ dynamics is autonomous and the force is independent of $`x`$. Suppose the current differs from unwrapped $`x`$ displacement divided by $`L`$ by bounded endpoints, as with a single adjacent pair among at least three cyclically ordered strips across the entire transverse space. One can count net turns at a cut between that pair. Backtracking inside a gap cancels, and any discrepancy at the two window ends is bounded. No assumptions on the label waiting laws are needed.

Integrating the $`x`$ momentum equation gives

```math
\gamma(x_t-x_0)=\int_0^t f(y_s)ds+\sqrt{2D}\,W^x_t-(p^x_t-p^x_0)
```

on the lift. The first two terms have zero covariance by autonomy and independent future noise. The last has bounded second moment. For finite $`v`$ this implies

```math
j=\langle f\rangle/(\gamma L),\qquad
 v=\frac{2D+\lim_{t\to\infty}t^{-1}{\rm Var}\int_0^t f(y_s)ds}{\gamma^2L^2}
 \ge\frac{2T}{\gamma L^2}.
```

In fact adding back a bounded-in-$`L^2`$ term does not change a finite limiting variance rate. Consequently

```math
\boxed{\displaystyle 2j^2/v\le\langle f\rangle^2/D\le\sigma .}
```

This result uses the stationary entropy decomposition, without the auxiliary likelihood hypothesis. A constant force $`f`$ on a ring attains equality, since $`j=f/(\gamma L)`$, $`v=2T/(\gamma L^2)`$ and $`\sigma=f^2/(\gamma T)`$. Any prescribed $`j,v`$ with $`v>0`$ is realized by choosing $`\gamma,L`$ positive, $`T=v\gamma L^2/2`$ and $`f=j\gamma L`$. Thus the record-only bound is sharp in this inertial class as well. This is not an assertion for general inertial currents.

### 5.3 Driven shear with nonconstant force

Take $`d=2`$, $`\gamma=T=L=1`$, transverse period $`2\pi`$, $`G=0`$, $`f(y)=5+\cos y`$ and three ordered vertical strips. Use stationary transverse motion, uniform $`y`$ independent of its unit-variance Ornstein–Uhlenbeck velocity at equal time. The longitudinal stationary velocity is the OU convolution of $`f`$ plus an independent unit-variance OU process. An independent uniform initial $`x`$ gives the stationary lift modulo one. Then $`j=5`$, $`C=1/2`$ and the stationary covariance of $`\cos y`$ at lag $`u\ge0`$ is $`g(u)/2`$ with

```math
g(u)=\exp[-u+1-e^{-u}].
```

Indeed the variance of the Gaussian transverse displacement is $`2(u-1+e^{-u})`$. Uniform initial phase kills the sum-frequency term in the cosine product. Hence

```math
v=2+\int_0^\infty g(u)du=1+\mathrm e,\qquad
 \sigma=25+\tfrac12\int_0^\infty e^{-u}g(u)du=25+(\mathrm e-2)/2 ,
```

using $`s=e^{-u}`$. The work calculation uses the causal convolution of the force in the stationary longitudinal velocity. Thus the new (4) gives **$`50/(1+\mathrm e)-10>3.44`$**, verified here directly from the stationary solution. Even the range estimate $`C\le1`$ gives a strictly positive bound. Section 5.2 gives $`50/(1+\mathrm e)`$ without a correction. This also shows that (4) can lose precision when more structure is known.

For completeness, the smooth-drift likelihood conditions can be checked here using the stationary representation. Conditional on current $`y,p^y`$, the past $`y`$ at lag $`u`$ equals $`y-(1-e^{-u})p^y`$ plus a centered Gaussian process independent of those current values, modulo $`2\pi`$. This follows by reversing the stationary scalar OU velocity and integrating it, since uniform $`y`$ is independent of the entire velocity history. The conditional density of $`p^x`$ is a unit Gaussian mixture with centers $`5+\int_0^\infty e^{-u}\cos y_{-u}\,du`$ in $`[4,6]`$, with uniformly bounded derivatives of each center in $`y,p^y`$. Thus the momentum score grows at most linearly and its first derivatives at most quadratically, by differentiating the mixture and dividing by its density. The stationary momentum tails are Gaussian up to bounded shifts. On each fixed time interval the velocity supremum has a Gaussian tail by the explicit OU solution with bounded forcing (or a time change of the OU martingale). The drift difference $`b_a-b`$ is bounded by a constant times $`|a-1|(1+|p|)`$ directly from its formula. These estimates ensure the stochastic exponential has bounded fourth moment locally at one by the exponential martingale inequality and Cauchy–Schwarz. Difference quotients converge in mean square by the stochastic integral equation for this likelihood, the derivative growth bound and Hölder's inequality, taking the neighborhood smaller for higher finite moments as needed. The initial ratios have the same differentiability by the Gaussian mixture bounds.

## Relation to previous work

The perspective and review listed in the README motivate the kinetic-hysteresis obstruction. The semi-Markov and Markov-jump milestoning papers there address specific waiting structures. The microscopic current bound, the exchange-fluctuation bound and the velocity-scaling method are prior tools. The additional steps here are the one-entrance comparison, the marked-excursion estimate with a **record** clock penalty, the placement criterion and the fixed-precision sharp family retaining hidden memory. For broader underdamped precision estimates with local velocity data see [Dechant](https://arxiv.org/abs/2202.10696). I use the velocity scaling from the earlier work, with the centered-force entropy decomposition for (4). The proof in Section 5.2 instead uses the independent noise along a translation direction. Neither asserts an unqualified underdamped bound, as stressed by the pendulum-clock counterexample for general currents.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
