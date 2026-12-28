# Conditional natural-arrival bounds with unverified cross-history budgets

The b event requires both Y = 0 on the untouched history and Y′ = 1 on its tagged counterpart together with X = T = 1. Randomization identifies the separate arm distributions but leaves the coupling between their potential outcomes unspecified. The listed runs supply neither the claimed small b nor a corresponding small f. A numerical bound conditional on them is a sensitivity statement.

## Precisely what needs testing

Fix a preparation, lab time and lag $t$. In a putative macrorealist **untouched** run let $X,Y$ indicate occupancy of $n$ at $t,2t$ respectively. Set
\[
 p=P(X=1),\quad r=P(Y=1),\quad J=P(X=1,Y=1).
\]
Always $r\ge J$. The specific Markov use in the proposed inference is $J=p^2$. The weakest relevant substitute on the return branch is $p^2-J\le\kappa$. In particular $r\ge p^2-\kappa$, without needing to enumerate any of the other visible or hidden states. It is the distribution of histories naturally arriving at $n$, with their original weights, that matters.

Let $q$ be the one-lag return probability after a fresh preparation at the middle laboratory time. If the clock drift is at most $d=|q-p|$ and the arrival deficit $q-P(Y=1\mid X=1)$ is at most $m$, then
\[
 r\ge p\,[p-d-m]_+ .
\]
The bound is attained by giving histories outside $n$ zero final return and setting the arrival probability to the bracket. Equality $p=0$ needs no conditional probability. The following protocol avoids dividing by small $p$.

## Randomized arms

Within each predeclared block of laboratory conditions randomly interleave independent trials. Allocate a separate data set for each lag and initial preparation under test, or budget simultaneous coverage in advance.

1. **First return.** Prepare $n$, measure at $t$ and stop. This estimates $p$. It assumes the measurement reads the pre-existing label with calibrated error and that the future arm choice does not affect earlier histories.
2. **Late launch.** Delay the same preparation to $t$ and measure at $2t$. Match the lab clock, sources and bath protocol. This estimates $q$. Repeat with different routes into $n$, prior dwell times, bath conditioning and relevant external fields. A discrepancy exposes preparation or stationarity problems. Agreement alone does not protect against a hidden arrival variable.
3. **Natural arrival.** Following the original preparation, interrogate at $t$ with a negative-result tag aimed at the complement of $n$. Record the tag and final readout at $2t$. Keep **all** trials in the denominator. Let $T$ indicate classification as $n$ and $Y'$ the final readout. Record $u=P(T=1)$ and $v=P(T=1,Y'=1)$. No reset occurs between these times. Switch the coupling polarity or use an independent tagging technology in a separate arm. Calibrate false tags on independently prepared labels, match sham pulses and null paths, and compare future distributions with and without coupling, including conditioning on available earlier records. Unknown dark states that may escape detection must be included in the budget.
4. **Witness.** On held-out trials with no intermediate apparatus, measure $r$. Predeclare the largest tolerable memory correction and the tag-error assumptions before viewing these data.

If arrival histories can be stratified by a passive earlier record, use the natural stratum weights. In particular, a fraction $w$ of completely unvalidated trials contributes at most $w$ to a joint-probability deficit. It is invalid to average uniformly over the routes one happens to know how to prepare.

## Instrument assumptions and optimal bounds

A sufficient coupling budget between the tag and untouched histories with the same past is
\[
 P(T=1,X=0)\le f,\qquad
 P(X=1,T=1,Y'=1,Y=0)\le b.
\]
Here $b$ includes final-readout overcount and changes caused by a positive classification, including on the null arm. One-sided bounds suffice. They imply $J\ge[v-f-b]_+$. For a nearly ideal tag with $f=0$ and externally bounded conditional probability of an induced return $\xi$ among positive tags, one can take $b=u\xi$. For a missed or falsely accepted sector of uncontrolled mass use a union bound or the linear program below. The empirical difference of **unconditional** final marginals does not upper bound $b$, since opposite changes can cancel.

For an exact version with arbitrary calibration information introduce 16 nonnegative variables $w_{xyij}$ for $(X,Y,T,Y')=(x,y,i,j)$. Normalize to one, constrain the $X$ marginal and the four $(T,Y')$ cell probabilities to the control data, and implement the two displayed budgets as linear inequalities. Also impose any justified limits on false negatives, joint disturbance, or individual strata. Minimize $\sum_{ij}w_{11ij}$ to certify $J$, or minimize $\sum_{xij}w_{x1ij}$ for the strongest direct lower bound on $r$. Do not feed the held-out $r$ into either optimization. Infeasibility already flags inconsistent calibration. The linear program is sharp at this resolution. Every feasible table can be implemented by sampling its four bits at launch and using a hidden step counter to release the tag and the appropriate final label depending on intervention. Thus no stronger bound follows from those marginal and coupling restrictions alone. This realization does not assume a Markov process on the visible labels.

For instance, with $p=u=0.8$, $v=0.63$, $f=0.01$ and $b=0.02$, the simple joint bound gives $J\ge0.60$. Equality can hold. Put masses $0.60,0.02,0.01,0.17,0.01,0.19$ respectively on $(X,Y,T,Y')=1111,1011,0011,1010,1000,0000$. Thus the effective allowance is $0.04$, despite a tag frequency matching $p$ exactly.

## Finite data and a decision rule

For $M$ reported binary frequencies on independent trials, form simultaneous intervals by adding and subtracting $\sqrt{\log(2M/\alpha)/(2N_j)}$ from each empirical frequency at its own sample size $N_j$, clipped to $[0,1]$. This uses Hoeffding and a union bound, without needing independence between frequencies from the same arm. Include calibration frequencies and bounds for systematic readout errors separately. Replace point constraints in the program by these intervals. For drift across blocks, bound within each block and combine with the same weights in every arm. Pooling unmatched groups can create spurious differences.

Write $J_L$ for the certified minimum, $p_L,p_U$ for the marginal bounds and $r_U$ for the held-out upper bound. Certify $\kappa_U=[p_U^2-J_L]_+$. For a predeclared tolerance $\kappa_0$ require $\kappa_U\le\kappa_0$, then test $r_U<p_L^2-\kappa_0$. A more powerful direct test is $r_U<J_L$. If conditional Markov error is desired with $p_L>0$, the arrival deficit is at most $q_U-J_L/p_U$. A contradiction rejects the combined macrorealist and calibration assumptions. The direct version has traded the Markov assumption for a bound on invasiveness and is operationally a noninvasiveness test. It should be described that way.

## Why the remaining input cannot be certified by resets alone

Take an initially prepared hidden state that returns to the visible $n$ with probability $p$ at the first step but has a different internal flag on arrival. Give it probability zero of returning on the next step, and make the nonreturning first-step branch also miss at the second. A fresh preparation always restores the initial flag. Thus $q=p$ at every launch time and $r=0$ is possible. The complete hidden dynamics can be time homogeneous using the flag. More generally a finite table of control protocols can be mimicked by storing the past intervention tree and sampling the specified conditional outcomes at each node, provided shared prefixes agree. An intervention can erase the flag even when no click is recorded. No protocol that never leaves this hidden history undisturbed constrains its later untreated behavior without a transfer assumption.

Independent physical support for the budget might come from a certified uncoupled path for every occupied microstate, or from a bound on the distribution of leaked interactions and detector errors that covers natural arrivals. Equality of responses on a menu of re-preparations cannot establish such uniformity. The protocol both states what has to be controlled and quantifies the achievable precision if that control is available.
