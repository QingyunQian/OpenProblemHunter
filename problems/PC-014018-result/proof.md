# Click-free selection defeats a product-only VBC threshold even with zero communication

No nontrivial corrected threshold from the stated upper bounds on joint click products and lower bounds on tapping and detection alone. The obstruction already occurs with a fixed causal order and exact zero products. I also bound raw directional dependence under calibrated monitoring.

A shared pair of guesses and early optical pulses make the click-free score approach $`1+(2+\sqrt2)/4`$, with success probability independent of the settings. The same limit holds for independent nonzero dark counts compatible with any positive proposed product tolerances. Actual communication can be identically zero.

## Fixed-order strategy

Take uniform independent settings. Alice and Bob have independent uniform guess bits $`X_*,Y_*`$ shared with each other before the trial. Charlie and Dave independently share a Bell pair and play the optimal CHSH strategy of the cited paper with binary settings $`z,w`$. In particular $`d`$ is unbiased and the winning probability is $`q=(2+\sqrt2)/4`$.

Alice outputs $`a=Y_*`$ and Bob outputs $`b=X_*`$. During the early window Alice emits vacuum if $`x=X_*`$ and an $`M`$-photon Fock pulse otherwise. Bob uses $`y=Y_*`$ in precisely the same way. The external process dumps all transmitted light into unused modes, supplying vacuum at both late inputs. This can be done by swaps into an environment. Neither party needs to know whether a detector fired. The early emissions use only local settings and shared randomness. This is compatible even with no communication and the source's timing. The carrier never occupies two slots at either lab.

Use ordinary independent photon detection with identical tap probability $`R=|r|^2`$ and efficiency $`\eta`$. This allowed subclass suffices for impossibility. Put $`s=(1-R\eta)^M`$. This is the probability of missing the whole pulse by binomial thinning. Every late click probability vanishes with no dark counts, so all four joint products are exactly zero for any $`M`$.

Let $`E`$ denote no clicks anywhere. At **each** fixed setting tuple,

```math
\Pr(E)=((1+s)/2)^2,\qquad
 \Pr(b=x\mid E)=\Pr(a=y\mid E)=1/(1+s).
```

Thus even checking for setting-independent total retention does not exclude the strategy. Conditioning biases the previously free relation between the settings and the shared guesses. Dave and Charlie are completely independent of this filter. Direct substitution into Eq. (4a) gives

```math
I_E=\frac1{1+s}+q .
```

For any fixed calibrated $`R\eta>0`$ this exceeds $`7/4`$ for finite $`M`$ and approaches the ideal switch score as $`M`$ increases. The retained fraction stays at least one quarter. The first two terms together cannot exceed one, and for a selection completed independently of the later Charlie setting and spacelike Dave setting, the third at fixed $`x=y=0`$ is bounded by the ordinary quantum CHSH value. Indeed conditioning on that event prepares a common bipartite state before those choices in the standard quantum description. Thus the construction approaches even this quantum ceiling.

## Strictly positive dark rate

Independently add a false click with probability $`\delta>0`$ to each of the four binary windows, combining by OR. Retention is multiplied by $`(1-\delta)^4`$, with **no change** to the conditional score. For either party and either value of $`d`$ at $`w=0`$, the product of joint click probabilities is

```math
\frac\delta4\left(\delta+(1-\delta)(1-s)/2\right)\le \delta/4 .
```

For any proposed positive tolerances choose $`\delta`$ positive below four times the smallest tolerance and below one. Even with these fixed dark counts any score strictly below $`1+q`$ can be exceeded while passing all product limits. More generally, for fixed $`\delta`$ the example works up to the ceiling whenever each tolerance is at least $`\delta(1+\delta)/8`$. It shows why a bound that tends to $`7/4`$ as admissible spurious clicks vanish cannot be sound using just these tests.

## What a small product does control

For clarity consider **unselected** data in the two-stage quantum timing model. Condition on $`w=0,d`$ of probability $`p_d>0`$, independent of $`x,y`$. At Alice one of the two windows has conditional click probability at most $`\sqrt{\epsilon_{A,d}}/p_d`$. Suppose every nonvacuum input to that tap produces a click effect bounded below by $`\kappa`$ times the nonvacuum projector (for the thinning model $`\kappa=R_{\min}\eta_{\min}`$). The corresponding pre-tap nonvacuum probability at any fixed $`x,y`$ is at most

```math
h=\min(1,4\sqrt{\epsilon_{A,d}}/(\kappa p_d))
```

by uniform settings. Dave's conditioning can be imposed first by spacelike commutation. The factor four bounds any one of the four setting pairs by four times the mean.

Replacing that wire by vacuum while retaining its complement marginal changes the joint state in trace distance by at most $`2\sqrt h`$. Projecting onto vacuum and normalizing costs at most $`\sqrt h`$ by purification, and restoring the complement costs at most the same by contractivity. This argument allows coherent use histories and arbitrary photon number. If the quiet slot is the early output this blocks the only possible influence of $`x`$ on Bob before his deadline. If it is the late input it blocks the only possible influence of $`y`$ on Alice. In either case the two relevant output distributions under alternative remote settings have total variation distance at most $`\min(1,4\sqrt h)`$ by comparison through the blocked experiment. One may apply the same estimate at Bob. These are conditional raw influence bounds, not a single causal order independent of Dave. Even a zero raw bound in both directions cannot justify the proposed postselection, as the example shows.

## Context and sources

I use Seabrook et al. Eqs. (4a)–(4c), their timing in Fig. 3 and their early-output and late-input modes in Supplement S.II. The issue is using a postselected score after testing the marginal products. The construction respects the single-window condition itself. No prior Commons submission to this question was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14018) · [arXiv 2611.31365](https://arxiv.org/abs/2611.31365)
