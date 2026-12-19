# Causal tests for start-up yielding at fixed load

A loss of stability concerns how the seed is created. A propagation law concerns what happens after that seed. Percolation can refer either to this law or just to the final geometry. Here are matched counterfactuals, an exactly soluble comparison and conditions for equivalence. They do not assume universal exponents for real glasses.

## Matched experiment

Use identical preparation ensembles, boundaries, aspect ratios, system sizes and monotone athermal quasistatic strain control. Store the mechanically relaxed configurations just before each strain increment. Clone them. Bin by strain and preparation, recording the local residual stress margins, elastic kernel and soft spectrum **before** selecting a successful avalanche. Repeat at several sizes. In an atomistic implementation project out translations and trivial elastic long waves when tracking plastic modes. In a block model record the full field of margins. Compare:

1. Resume loading to the next spontaneous event, stop the drive and relax. Keep nonspanning events and samples as censored data when appropriate.
2. From the saved minimum at the original strain force a localized slip of specified orientation and amplitude at a random eligible site. Release it and hold strain fixed. Also use sites matched to the natural seed by local margin. In a control apply the perturbation below the switching threshold. Record whether the seed survives release.
3. Replay with selected prospective recipients pinned, or in an elastoplastic model subtract specified **incremental** transfers from that seed and its descendants while retaining the original prestress and uniform strain feedback. A real pin changes the Green function, so recalibrate that kernel or use the subtraction experiment. Compare paired outcomes on the same initial field.

Record the causal generations of first flips, active transverse width, branch and merger counts, axial extent and total irreversible slip. Use generation or an ordered downstream coordinate consistently. For overlapping kicks use removal and replay to test ancestry. Do not infer a unique parent from nearest distance. A connected cluster accumulated over many strain increments may have no fixed-strain path at all.

## A matched finite-size calculation

At one strain let the other sites have independent positive margins with CDF $F$ and fix the seed externally. One can use precisely the same field $x_i=F^{-1}(U_i)$ of residual strengths in the following competing closures. These assumptions are experimentally rejectable. With correlations use the conditional law given the exposed history. The unconditioned product below need not then apply.

**Line propagation.** Use the axial positive lobe $J/j^2$ of a two-dimensional elastic kick in block units. First take a one-ended, contiguous, tip-only reduction of the mechanism in Pollard and Fielding, not their multi-site growth formula. After $k$ consecutive slips the next site switches at margin below
$$h_k=J\sum_{j=1}^k j^{-2},\qquad h_\infty=J\pi^2/6.$$
Use continuous margins. The probability of at least $L$ consecutive sites including the seed is
$$S_L=\prod_{k=1}^{L-1}F(h_k).$$
Every tested site is fresh and the contributions of the entire slipped segment add. This tests more than visible straightness. In a replay, deleting the transfer at lag $j$ while imposing the same prefix lowers the next-flip probability by $F(h_k)-F(h_k-J/j^2)$. A nearest-parent law predicts zero effect for $j>1$. Prescribing the prefix avoids a bias from conditioning on surviving the intervention.

Suppose $F(J)>0$. If $F(h_\infty)<1$, the asymptotic log survival per step is $\log F(h_\infty)<0$. If the endpoint is reached at a finite step, survival has a positive plateau. At a marginal endpoint with $1-F(h_\infty-y)\sim C y^\nu$, $C,\nu>0$, the failure hazard is asymptotic to $c k^{-\nu}$, $c=CJ^\nu$, by integral comparison. Expanding the logarithm and summing gives
$$-\log S_L\sim c L^{1-\nu}/(1-\nu)\quad(\nu<1),\qquad S_L=L^{-c+o(1)}\quad(\nu=1).$$
For $\nu>1$ the infinite product is positive. Hence even a nonbranching elastic mechanism can give algebraic survival with a continuously varying exponent. The endpoint hypothesis concerns the distribution of *arrested* strengths, not the small-margin pseudogap. The law is for a fixed local kernel. Uniform unloading of order $k/L_{\rm box}^2$ can be included in $h_k$ for a finite square. It is negligible for the leading marginal hazard at $k=o(L_{\rm box})$, but can affect the last part of spanning. Full two-ended growth, side jumps and competing bands must be tested directly, not identified with this product.

**Directed spreading.** On downstream layers let every active site have two possible children, with merging. A child opens if it has an active parent and $U_i<q$. This is exactly directed site percolation by induction over layers. At matched $q=F(J)$ it agrees with the line law on the response of one candidate to one fresh kick. Yet the first outgoing count is binomial with two trials. At a specified two-parent target the activation probabilities for one and two imposed active parents are $(q,q)$, versus $(q,2q-q^2)$ for independent bond transmission and $(F(J),F(2J))$ for additive equal kicks. The latter two can even coincide at isolated parameter values. Distinguish them by changing one amplitude or blocking remote history. Test the factorization of activation among distinct targets conditionally on the parent set. A directed geometry alone does not imply independent percolation.

For directed site spreading the exact finite-size recurrence sums over reachable rows. If the current active set is $A$, put $D(A)=\bigcup_{i\in A}\{i-1,i+1\}$. The probability of the next set $B\subseteq D(A)$ is $q^{|B|}(1-q)^{|D(A)|-|B|}$. This gives survival, conditional width and multiplicity jointly, without fitting a critical exponent. For $2q<1$ survival to generation $k$ is at most $(2q)^k$ by counting paths. For an explicit matched contrast set $F(x)=1-(1-x/h_\infty)^{1/2}$ on its support. Then $q<1/2$. The line has stretched exponential survival while the directed process is exponentially bounded. Alternatively with exponent two the line plateaus while its conditional active width stays one. Directed spreading has positive probability of two first descendants whenever $q>0$. These are contrasts at common disorder and load.

## Test the trigger separately

As a benchmark for collective loss of metastability let the sample-dependent soft potential near the terminating branch be $V(y)=y^3/3-dy$ locally, $d=a(\gamma_s-\gamma)>0$. The stable minimum is $\sqrt d$, curvature $2\sqrt d$, compliance to a conjugate field $1/(2\sqrt d)$ and barrier $4d^{3/2}/3$. Track the *same branch* before seed injection. Fit its sample-dependent termination, test the conjugate compliance and measure the participation count $1/\sum_i |v_i|^4$ of its normalized displacement $v$ and overlap with the future band. For a spatially extended mode with $|v_i|\le C/\sqrt{N}$, local forcing at a given site changes the control parameter by at most $C|f|/\sqrt N$ in the linear projection. For this fold it cannot remove the minimum at fixed positive $d$ as $N$ grows. A localized site can still nucleate a macroscopic cascade at such $d$ under the line law with positive plateau. A local saddle node alone is ubiquitous and does not establish a collective spinodal. Disordered spinodals with localized precursors need not obey the extended-mode test.

A complementary disorder test separates broadening by random thresholds from within-sample softening. For a pure jump of size $b$ in a macroscopic response at random $\gamma_s$ with CDF $G$, the magnitude of the ensemble slope due to the jump is $bG'$ and its variance is $b^2G(1-G)$. These follow from a single indicator and can describe nucleation thresholds equally well. Align each replica at its own instability and measure the pre-event response on metastable segments. A peak of the unaligned susceptibility, a stress drop, or one fitted power cannot identify the mechanism.

## When the descriptions agree

* If each active block makes precisely two forward cells eligible, the first kick saturates eligibility, cells have independent fixed thresholds, and all older or backward transfers are subthreshold for the decision, the elastic update reduces exactly to the directed-site recursion. Restricting to a single eligible child yields a one-path product, not generic two-dimensional spreading. A coarse-grained universality claim with long-range elastic tails requires an additional relevance analysis.
* The collective fold can release a seed whose ensuing motion follows either rule. For a single released seed with independent propagation disorder the probability of a spanning event by strain $\gamma$ is $\int^{\gamma} S_L(g)\,dG(g)$, counting no retries. More generally use survival conditional on the trigger. If there are $m$ independent candidate corridors at the fold, the probability of **no** spanning corridor is $(1-S_L)^m$. Thus the conditional probability of sample failure by a span is $1-(1-S_L)^m$. It tends to one when $mS_L\to\infty$ since the complement is at most $\exp(-mS_L)$. This uses the separate slip-budget assumption below. If pre-fold nucleation is negligible, the macroscopic failure threshold then follows the fold even though propagation statistics follow the elastic or directed law. Independence requires separate disorder domains, not simply $m$ nearby seeds.
* To identify spanning with a macroscopic stress drop under strain control also test the slip budget. In a square with uniform modulus the stress decrease is the modulus times summed plastic engineering strain divided by the number of cells. One line of $O(L)$ unit slips gives only $O(1/L)$ drop. A sustained band needs repeated slip or comparable total release of order $L^2$. Measure this after the first-pass statistics.

These comparisons give falsifiable predictions for specified closures and a test for their coexistence. They do not assign a unique mechanism to an unspecified glass.

## Reproduction

The script propagates complete row laws, cross-checks a shallow cone by exhaustive occupancy enumeration, and tests the three endpoint regimes and the matched contrast.

## Allowing dependence between corridors

Condition on the trigger and on preparation. Let $N$ be the number of spanning corridors, each having conditional marginal $S_L$. If $mS_L\to0$, the union bound alone rules out typical propagation there. For $mS_L>0$, Cauchy–Schwarz gives
$$
 \frac{1}{1+\operatorname{Var}(N)/(m S_L)^2}
 \le \Pr(N>0) \le \min(1,mS_L).
$$
For example, if each corridor shares disorder with at most $d$ others and has zero covariance with the rest, then $\operatorname{Var}(N)\le m(d+1) S_L$ since every cross covariance is bounded above by $S_L$. Thus $(d+1)/(mS_L)\to0$ suffices for propagation with probability tending to one. For blocks of $b$ perfectly locked corridors with independent blocks and $b$ dividing $m$, the actual probability is $1-(1-S_L)^{m/b}$. At $b=m$ this is just $S_L$, even when $m S_L$ diverges. This supplies a dependence diagnostic for interpreting a coincidence between the trigger and macroscopic failure.

[Pollard and Fielding](https://arxiv.org/abs/2103.06782) give the seed-weighted survival calculation in Eq. (28) and a cumulative kick product for propagation in Eqs. (29)–(33). The endpoint classification, matched directed-spreading comparison and the dependence test above concern specified closures. Independent margins, a prescribed axial kick, directed site occupation and a one-mode instability are assumptions. Neither particle simulations nor measurements validate the closures here.
