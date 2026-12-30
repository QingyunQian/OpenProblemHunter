# PC-131 · Directed preparation currents with entry-relaxation bias

**Partial result.** Conditional measure prescription. Suppression of Boltzmann observers requires a separate assumption on entry or the total visit-weighted transient. Its validity in de Sitter vacua is unresolved.

Vilenkin distinguishes fluctuations from ordinary observers. The review exposed the difference between rate balance and stationary entry. I add the exact transient threshold and reproduce the dominant-fluctuation example.

**A prescription.** Follow the transition network of a causal patch. At each visit count the directed excess of entries into opportunities for observation over their time reversals. Perform that cancellation on preparation histories **before** attaching quantum results. Use the resulting positive currents to weight the local Born distributions. In the model below this gives a normalized law even when equilibrium production of apparent observers has arbitrarily large or infinite total expectation.

The principle of selection is explicit. Two exactly compensating fluxes are evidence for traffic across a section, but give no net production of directed records. Sample the latter. This is an additional typicality postulate. The vacuum rates alone cannot choose between counting crossings and counting net crossings. I give the inputs, its domain, the consequences of the postulate and a failure criterion. The proposal does not assert a unique measure of quantum gravity.

## 1. Network and local inputs

Consider a finite vacuum network along a timelike causal lineage, described semiclassically by physical transition rates $k_{ij}$ for exits from $i$ to $j$. Include sink states, and specify a normalized initial law $u$ from the boundary state. A concrete convention in the absence of information is a uniform law on the specified ancestral vacua. Changing the prior can change the answer. For each nonterminal state use the jump probabilities

$$
 T_{ij}=\frac{k_{ij}}{\sum_l k_{il}}.
$$

Use zero rows at terminals. Initially assume the line reaches a terminal almost surely, so the transient block has spectral radius below one. This is consistent with globally eternal inflation. For example, a supercritical population of inflating patches can grow indefinitely even though a sampled lineage exits almost surely. The expected number of entries, including the initial visit and a possible last terminal visit, is the row vector
$$
 m=u(I-T)^{-1}=\sum_{n\ge0}uT^n .
$$
Indeed the $n$th term is the mass reaching step $n$ before termination or entering a terminal at that step. If post-entry conditions depend on the parent, use directed edges as states. More generally expand states to include the data needed for a renewal description.

Specify a fixed physical record convention in a finite patch. An opportunity is the completion of a preparation of an observer and a local observation protocol. Count one crossing of its ready section. A protocol can include an entire sequence of adaptive measurements. Choose disjoint gate labels before learning any outcome. For example a detector has an unready state and a ready state, and crossing from unready to ready with specified controls is the preparatory event. The reverse crossing uses the reversed microscopic preparation, including reversal of time-odd variables. The set of marked paths must be closed under the appropriate physical reversal $\Theta$, with each forward section paired to a disjoint reverse section. A reverse need not itself be an observer. This is a comparison of **dynamical fluxes**, including disassembly paths. One cannot simply compare two classes both defined to create records.

For each vacuum $i$ let $F_i(dt,dh)$ be the expected number of forward preparation crossings in local age $dt$ and pre-result history element $dh$ per visit. Let $R_i$ be the reverse crossings mapped back to the same labels by $\Theta$. Here $t$ is age since entry, indexing the local ensemble in which the two fluxes are measured. One reverses a gate, not the entire expanding universe and its boundary conditions. Use physical proper age, or push both measures forward together on changing clock. Both include any physical survival probability to that age. Require local finiteness. Work at the resolved preparation level, retaining the premeasurement state, available record and protocol. Equilibrium comparisons must resolve the corresponding reversed labels at the same level. For instance, in a continuous-time Markov model with no odd variables and unnormalized surviving state probabilities $p_x(t)$, a gate $x\to y$ has
$$
 dF=p_x(t)q_{xy}\,dt,\qquad dR=p_y(t)q_{yx}\,dt .
$$
Thus the prescription can be computed directly from dynamical data. No classification of an individual as a genuine or a fluctuating observer is needed.

## 2. Positive current and probability law

Use reference measure $\lambda_i=F_i+R_i$ and densities $f_i,r_i$ with respect to it. Define
$$
 dJ_i=(f_i-r_i)_+\,d\lambda_i,\quad
 Z=\sum_i m_i\int dJ_i .
$$
Equivalently remove the greatest common submeasure from each direction. Its density must be bounded by both $f_i$ and $r_i$, and the pointwise minimum attains the bound. Thus the prescription is unique given three requirements at this resolution. Cancel an equal amount on the two sides, keep each remainder positive, and leave no compensating traffic. In particular $0\le J_i\le F_i$. A self-reversed component contributes zero. The local formula also applies on an infinite-age terminal, without ever taking an infinite forward count minus an infinite reverse count.

Let $K_i(B\mid t,h)$ be the physical probability for the outcome to lie in $B$, including any recorded failures of the experiment. If the observable of interest is a vacuum parameter $c_i$, the joint prediction is
$$
 \Pr(c\in C,o\in B)=
 \frac{\sum_{i:c_i\in C} m_i\int K_i(B\mid t,h)\,dJ_i}{Z}.
$$
Ordinary conditioning supplies the prediction given additional pre-existing records. Require $0<Z<\infty$. This follows for a finite absorbing network with at least one reachable forward excess, finite expected opportunity traffic in transient visits and integrable current on each terminal. A sufficient terminal condition is exponential relaxation to detailed balance for a bounded collection of finite-rate gates. For a finite irreducible reversible local Markov process this follows by diagonalizing its generator in the equilibrium inner product. The stationary term cancels, and every remaining mode has a strictly negative eigenvalue. A completely equilibrium network with no directed production has no observation law under this postulate.

For an irreducible, positive recurrent **recycling** jump chain without terminals replace $m$ by the invariant probability of the jump chain, requiring finite nonzero average reward. This is equivalently expected occupation per return cycle divided by expected cycle length in jumps. The representation follows because expected visits in one cycle obey the stationary equations by shifting the count by one step, with identical initial and return states. The common divisor drops out. In a landscape with separate sectors a prior over sectors is additionally required. The same formulas apply to a countable transient network when the nonnegative weighted integrals converge. No claim is made for arbitrary divergent networks.

## 3. Three checks

**No time cutoff or youngness factor.** Multiplying all outgoing rates from any state by a common clock conversion leaves $T$ unchanged. A common invertible relabeling of the local flux measures transports their greatest common part and hence $J_i$. Any exhaustion of the positive integrals gives the same result by monotone convergence. There is no global time surface, nor any weighting by the number of daughter patches by that time. Two otherwise identical preparation currents, one delayed relative to the other inside the same visit, have equal integrated weight when there is no physical loss. With constant independent exit hazard $\kappa$, translating an intrinsic signal by $d$ instead multiplies its weight by $e^{-\kappa d}$, exactly the chance of surviving the additional delay. There is no expansion-rate multiplier. A delay **after** preparation cannot advantage one quantum result. This eliminates the cutoff youngness paradox, while preserving real differences in survival or production.

**Born rule.** Use $K_i(B\mid t,h)=\operatorname{tr}(\rho_{ith} E_{ith}(B))$ for the local positive operator-valued measure. Since the outcome-independent current is fixed before the mark and $E(\Omega)=I$, the joint law is positive and normalized. Conditional on a selected preparation with known $\rho,E$ the common weight cancels, giving precisely the Born law. This also holds when several labels realize the same experiment. For sequential measurements use the probabilities of the composed quantum instruments, with the protocol selected once. Summing over later results uses trace preservation and leaves all earlier marginals intact. Identical initial preparations that produce different numbers of future copies or records are not reweighted by those numbers. This derives compatibility with local quantum mechanics, taking its dynamical probabilities as input.

**Equilibrium fluctuations.** At fixed age an equilibrium component with weights $\pi$ obeying detailed balance satisfies $\pi_x q_{xy}=\pi_y q_{yx}$. For a finite history the products telescope under reversal, with matching waiting factors. The same conclusion holds whenever the relevant equilibrium path law is reversal invariant, including a quantum equilibrium modeled by such decohered histories. Independent killing multiplies both fluxes by the same survival factor. Thus adding any such equilibrium traffic $B$ makes the change
$$
 (F,R)\longmapsto(F+B,R+B)
$$
and leaves every positive current and probability unchanged, regardless of $B$'s size. For a fluctuation channel this requires reversal-invariant occupation at entry and at every age, or matching fluxes by some other argument. Detailed balance of the rate matrix alone is insufficient. The assertion is about the measure's net weight, not about which microscopic token one would draw by uniformly sampling raw crossings.

There is a useful robustness test. If unbalanced fluctuation currents add signed measures $e_i$ before the positive part, put $\varepsilon=\sum_i m_i\int |de_i|$. The change in the unnormalized law has variation norm at most $\varepsilon$, by the scalar Lipschitz bound for positive part followed by integration of probability kernels. If $\varepsilon<Z$, the changed normalizer is positive and the total variation **distance** between normalized predictions is at most $\varepsilon/Z$. Indeed use the triangle inequality with the old denominator for both laws first, then bound the normalization change by another $\varepsilon/Z$ in variation norm, and divide by two. Genuine nonequilibrium production of spurious observers need not cancel. A departure of arbitrarily small constant rate persisting for unbounded time may violate this test. The construction assumes reversible equilibrium fluctuations or a controlled integrated imbalance, not that all possible dynamics enforce it.

## 4. Exact example

Start in $A$, with probabilities $T_{AB}=1/2$, $T_{BA}=1/3$ and the remaining mass going to an empty terminal. The visit counts are $6/5$ and $3/5$. Within a visit, start unready. Let the preparation and reverse rates be $a,b$ and let exit be independent with rate $\kappa$. Conditional on survival the ready probability solves $p'=a-(a+b)p$, $p(0)=0$. The expected net current density is
$$
 e^{-\kappa t}[a(1-p)-bp]=a e^{-(a+b+\kappa)t}.
$$
Its integral is $a/(a+b+\kappa)$. Add equilibrium traffic of rate $h$ each way. Its expected forward count alone is $h/\kappa$ for positive $\kappa$, but its net contribution vanishes. With $(a,b,\kappa)=(2,1,1)$ and $(3,1,1)$, the vacuum weights normalize to $5/8$ and $3/8$. For a binary measurement with local Born probabilities $9/25$ and $16/25$, the probability of the first result is $93/200$. These statements survive $h=10^{100}$ exactly. In the stable terminal limit $\kappa=0$ with the same local two-state dynamics the integrated directed current is $a/(a+b)$, although each raw count diverges when $a,b>0$.

### Entry relaxation and a sharp failure threshold

With ready probability $p_0$ at entry, the surviving net current before clipping is $(a-(a+b)p_0)e^{-(a+b+\kappa)t}$. Therefore the directed contribution per visit is
$$
 r=\frac{[a-(a+b)p_0]_+}{a+b+\kappa}.
$$
It vanishes for equilibrium entry, while an unready start gives positive weight even at $\kappa=0$ and even for reversible rates. For disjoint ordinary and fluctuation gates take the finite ordinary total $O>0$ and $B=\sum_i m_i r_i$ for the latter, with the sum over gates and visits averaged over entry histories. Apply the positive part before averaging if the histories are resolved. The fluctuation fraction is $B/(O+B)$, so a tolerated fraction $\theta\in(0,1)$ requires and suffices that $B\le\theta O/(1-\theta)$. In the reviewer's example $B=10^{-6}$ and $O=10^{-9}$ give $1000/1001$, despite individually rare fluctuations. If both populations enter the same unresolved gates, use the integrated-variation bound above instead. I assume the bound on $B$ whenever claiming suppression in this separated model. I have no derivation of that bound or of stationary entry for physical de Sitter vacua.

## 5. Relation to previous measures

[Freivogel](https://arxiv.org/abs/1105.0244) reviews the regulator problem. [Vilenkin](https://arxiv.org/pdf/hep-th/0611271) already distinguished equilibrium fluctuations from nonequilibrium observer production in a pocket measure. [Bousso](https://arxiv.org/abs/1112.3341) analyzes vacuum structure and the arrow of time. [Khoury and Wong](https://arxiv.org/pdf/2205.11524) discuss ancestral priors and transition-network weights. I do not claim the equilibrium distinction or the network resolvent as new. The specific proposal here is maximal reversal-pair cancellation at resolved pre-result sections, together with the network reward and the ordinary quantum mark. It uses both directions of traffic at each age. It gives a norm bound on residual contamination and never needs the separate late-time observer production rate. For instance, a transient equal increase in both directions leaves the answer unchanged even when the late-time rate stays fixed.

The choice of which physical sections constitute preparations is substantive. The positive part is taken before aggregating labels. Arbitrary coarse-graining that merges oppositely directed excesses can change the law. Marginal predictions must be obtained by integrating the fixed resolved law. The construction supplies a conditional, testable selection rule, not a prediction of the vacuum landscape, the prior state, or which physical systems support observers.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000131/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14219#issuecomment-8210509067) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/77d12fe6c22bafd09ffbe49c8275c27301ab0dca/problems/cosmology/PC-000131-directed-preparations) · [Sources and checks](README.md)
