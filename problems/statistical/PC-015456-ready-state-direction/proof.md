# Where a record arrow enters reversible dynamics

The issue raised by [PC-15456](https://openrsi.foundation/openrsi-physics/commons/p/PC-015456/) is the supply of credible boundary data. The [ready-state discussion](https://link.springer.com/article/10.1007/s11229-024-04643-7), [memory-system analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC10888154/) and [robustness account](https://arxiv.org/abs/1310.1095) motivate separating three probabilities. How often is a device ready? How accurate is inference **given** readiness? Can one infer readiness from the observed mark without assuming the answer? We obtain different answers even in a perfectly reversible recorder with identical couplings in both directions.

## Microcanonical detector

Use $m$ divisible by 16. A block of $m$ two-state cells has equal internal energies and coarse coordinate its magnetization, equivalently Hamming weight. Write $D$ for the ready macroregion of weights at most $m/16$. A carrier is a block in one of two shells of weight $m/4$ or $3m/4$. Its event is the macroscopic sign (majority bit), equally likely either way. Let $S$ be the union of the shells. The microstate within a sign is uniform. These counting measures are the equal-a-priori measures on the indicated regions, and the shell constraints are invariant under passage through the apparatus.

Pass two such carriers $E,F$ at successive times. The carrier controls a bit flip on each corresponding cell, with no change to the carrier. Let $B,X,C$ be the detector before, between and after the encounters. The law is
$$
            X=B\oplus E,\qquad C=X\oplus F.
$$
This is a depth-one array of local permutation gates for each encounter. The entire dynamics can be autonomous. For example shift a periodic tape of carrier rows by one after each encounter. With row 0 at the interaction, write a step as $U=SG$ (here $S$ denotes the shift only in this sentence and the next), with $G$ the involutive collision, and $P$ the row reflection fixing 0. Then $P G=G P$, $P S P=S^{-1}$ and the involution $SP$ conjugates $U$ to $U^{-1}$. Choose the tape much longer than the experiment. There is no many-to-one reset in the device. The readout is the sign of $X$, and it persists during free flight.

Supply a *past* boundary by drawing $B$ uniformly in $D$, independently of the two independent uniform carriers in $S$. This can also be implemented by a swap with a fresh low-entropy block upstream, storing the old contents there. Knowledge of the preparation schedule gives a warrant for the earlier condition without inspecting either event. Reading only the detector excludes microscopic inspection of the incoming second carrier.

## Availability versus reliability

Whenever $B\in D$, the mark identifies the sign of $E$ exactly. Whenever $C\in D$, the mark identifies the sign of $F$ exactly, since $X=C\oplus F$. Both statements are pointwise, including on the overlap. Both tolerate up to another $m/16$ arbitrary bit errors in reading $X$. The preparation makes the first condition certain. For **every** attainable $x$,
$$
 \Pr(C\in D\mid X=x)
 =\frac{|S\cap(x\oplus D)|}{|S|}
 \le \frac{\sum_{j\le m/16}{m\choose j}}{2{m\choose m/4}}
 \le \frac{m+1}{2} 2^{-m[h_2(1/4)-h_2(1/16)]}. \tag{1}
$$
Here $h_2$ is binary entropy. For the upper binomial tail-volume bound, sum Bernoulli weights of parameter $1/16$ over the ball and use the smallest weight. For the denominator the mass at the mode of the binomial of parameter $1/4$ is at least $1/(m+1)$. The later condition has positive probability at least $1/|S|$ for every such $x$, since at least one $E$ gives this $x$ from $D$. Thus the log availability gap is of order $m$. The bound survives conditioning on **any** nonempty postselection on the present detector alone, even a single microscopic pattern.

Without evidence for a later reset the mutual information of the mark with the next sign is zero, whereas its information about the previous sign is one bit. Given a later reset the next sign is decoded perfectly and remains unbiased in that subensemble, by the symmetry flipping every bit of both carriers. An independently warranted later ready state would therefore do the job perfectly well. Its scarcity explains the difference in this ensemble. Even searching a subexponential collection of candidate future encounters or devices cannot compensate for (1) if each has the same fresh-carrier property at its readout, by the union bound.

This is a thermodynamic relaxation in the same counting model. At the initial boundary the detector Boltzmann entropy in bits is at most $m h_2(1/16)$, using the whole ready macroregion. At the readout each possible weight is between $3m/16$ and $13m/16$, giving at least $m h_2(3/16)-\log_2(m+1)$ bits of shell entropy. At the second collision, if $X$ has weight $am$, the mean new weight fraction for the lighter carrier is $1/4+a/2$, and for the heavier one its complement. Conditional fluctuations have variance $O(1/m)$ by sampling the overlap without replacement. Thus with probability tending to one the final shell is still macroscopically separated from readiness. In fact the initial uniform ball concentrates at weight fraction $1/16$ by the volume estimate. The same overlap estimate at both encounters gives typical smaller weight fractions $1/16,9/32,25/64$ successively. Boltzmann entropy rises on both steps while fine-grained counting entropy is conserved. A time-reversed boundary ensemble exchanges the two roles.

## What must be assumed about correlations?

Keep the same gate and size of the ready region. Permit arbitrary hidden coordination of $X$ and $F$. For any reference law $Q_F$ on fresh carriers satisfying $\max_f Q_F(f)\le 2^{-s}$, put $d=\log_2|D|$. If $s>d$, the true frequency $p=\Pr(C\in D)$ obeys
$$
 p(s-d)\le D_{\rm KL}(P_{XF}\Vert P_X Q_F)+h_2(p)
       =I(X;F)+D_{\rm KL}(P_F\Vert Q_F)+h_2(p). \tag{2}
$$
Indeed group the relative-entropy sum by the indicator of readiness using the log-sum inequality. Its reference success probability is at most $2^{d-s}$. Dropping the nonnegative failure cross-entropy gives (2). If an accessible preparation signal $Z$ is also available, the identical argument with $(X,Z)$ in place of $X$ bounds the resources needed to coordinate this larger system. Pointwise, the probability is at most $|D|\max_f P(f\mid x,z)$, with no distributional idealization. A similar bound holds for any reversible detector whose ready preimage among fresh inputs has bounded size for each mark.

Hence with the same high-entropy incoming marginal an order-one frequency of later readiness needs extensive correlation. The scale is achievable. Copy $E$ to the second carrier in the initial ensemble. Then $F=E$, both marginals are unchanged, $C=B$, and an extensive correlation between carriers has made both inferences work. Mixing this boundary with the independent one at fixed fraction $\alpha$ gives probability at least $\alpha$ at relative-entropy cost at most $\alpha\log_2 |S|$, by convexity relative to the original joint law and marginalization to $(X,F)$. The volume estimate and the information estimate distinguish exponential scarcity under fresh inputs from the weaker constraint under approximate independence.

## Why a low total entropy is insufficient

Append an identical isolated block. In one preparation make the detector ready and the spectator uniform over its full cube. In the other interchange these preparations. Total initial entropy and dynamics are identical. In the second preparation $X$ is uniform independent of both carriers, both end readiness probabilities are $|D|/2^m$, and neither event sign is inferred from the mark alone. If desired let the other block have its own independent carrier tape in both preparations. Exactly the same global thermodynamic relaxation then occurs with the active recorder exchanged. Finally a ready block subjected to two independent unobserved scramblings can lose its information, for instance a single uniform extra XOR mask before readout already suffices. A preparation alone cannot guarantee a faithful channel.

Thus a one-sided entropy budget can supply low-volume ready blocks. Their delivery to the specified device, the event-sensitive stable coupling and statistical freshness of subsequent inputs make that budget directional in inference. A global entropy inequality alone implies no direction for a particular mark. This conclusion requires neither a universal prohibition of future records nor any violation of reversibility.
