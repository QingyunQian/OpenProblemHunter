# Scale-resolved amorphous multiplicity by retained information

I define an operational multiplicity. It counts distinguishable persistent information at a chosen resolution, without identifying minima one by one. There is a finite-size error bound for its equality to the usual state entropy. This also specifies when calling the measured quantity a configurational entropy is justified.

## Definition and scale ledger

Sample a stationary trajectory of the metastable liquid on the observation window, excluding crystallized samples by a stated ensemble definition. Use finite-valued structural observations in a block $\Lambda$, for example permutation-invariant voxel species counts with cutoffs or binned local distance graphs. Fix or condition on known global labels $C$ such as total particle numbers and imposed pinning. Work in a declared frame to exclude rigid translations. Do not use particle identities as persistent records.

On a fixed sampling grid take two windows $[-T,-t]$ and $[t,T]$, denoting the respective words by $P,F$. Define
$$
 \log N_{\rm eff}(\Lambda;t,T)=I(P;F\mid C),\qquad
 s_{\rm ret}=\log N_{\rm eff}/|\Lambda|.
$$
Use nats and the same volume or particle normalization as for the thermodynamic entropy. This is a predictive-information construction. The use of nested windows is important. A correlation between two snapshots can revive. Here increasing the excluded gap at fixed outer horizon can only decrease the answer. If the removed boundary words are $U,V$ and the retained words $P',F'$, the loss is exactly
$$
 I(U;F',V\mid P',C)+I(P';V\mid F',C).
$$
This follows by the chain rule. Enlarging the time horizon, adding spatial sites or refining a nested quantizer obeys the same gain identity. Thus each change is measurable and bounded by the two added conditional entropies. In particular adding a shell of $k$ sites, with at most $q$ symbols per site per frame and $w$ frames per side, changes the log count by at most $2kw\log q$ at fixed conditioning and sitewise observation rule. This bounds the volume-normalized sensitivity to boundary conventions. A late falloff to zero is allowed.

For two adjacent blocks the deviation from additivity equals
$$
 I(P_1F_1;P_2F_2|C)-I(P_1;P_2|C)-I(F_1;F_2|C).
$$
Its absolute value is at most the first term by data processing. Thus if correlations between a block word and exterior words cost at most $a$ times its surface area, tiling a large box by side-$l$ cubes gives an entropy-density discrepancy at most $2da/l$ plus a vanishing remainder for fixed $l$. This is a testable sufficient spatial control, not an assumption needed to define the observable. At fixed finite horizon a stationary finite-alphabet field also has the ordinary entropy-density limit on cubes by tiling and subadditivity applied to the three separate entropies, with a common conditioning variable.

## Plateau theorem

Let $Z$ be a proposed state label at the middle, taking at most $M\ge2$ values. Suppose past and future structural records can predict it with error probabilities $e_-,e_+$ and write $\Delta=I(P;F|Z,C)$. With $f(e)=h_2(e)+e\log(M-1)$, where $h_2$ is binary entropy in nats,
$$
 H(Z|C)-f(e_-)-f(e_+)
 \ \le\ \log N_{\rm eff}\ \le\ H(Z|C)+\Delta .
$$
Indeed subtract $H(Z|C)$ from the retained information. The result is exactly
$$
 \Delta-H(Z|P,C)-H(Z|F,C)+H(Z|P,F,C).
$$
Apply the decoding entropy bound by conditioning on each error indicator. The correction $\Delta$ is important. Conserved modes or incompletely mixed vibrations can give excess apparent multiplicity. The lower bound alone would miss this.

Here is a sufficient kinetic estimate. For each $(Z,C)$ let the joint word law be within TV $\alpha_{Z,C}$ of a product of two state-specific word laws and let $\alpha$ be their average. With $D_P,D_F$ possible words,
$$
 \Delta\le3h_2(\alpha)+2\alpha\log(D_PD_F).
$$
Apply the finite-alphabet entropy continuity bound to each marginal and the joint law, then Jensen. In a stationary Markov model with state determined at the center, past and future are independent given the full central configuration. If the forward and backward word kernels from that configuration are on average within $b_+,b_-$ of state-specific kernels, the product coupling gives $\alpha\le b_++b_-$ for the actual discrepancy. For example couple to dynamics reflected within the state. The discrepancies are bounded by exit probabilities through the window plus mixing errors at time $t$ for the reflected processes, by coupling up to exit and contraction of the subsequent observation channel. These estimates explain the competing effects of increasing $t$ and $T$.

If $H(Z|C)/|\Lambda|\to s_c$, the two decoding entropies and residual information being subextensive imply $s_{\rm ret}\to s_c$. For the mean-field decomposition with weights $w_z$ this is the Shannon configurational entropy $-\sum w_z\log w_z$ per unit size at fixed controls. It equals the complexity of equally weighted typical states at exponential order when $-\log w_Z/|\Lambda|$ concentrates with convergence of means. It does not count equally every rare state regardless of weight. This limit needs no finite-dimensional claim of infinite lifetimes.

## Calibration and estimation

For an exactly solvable example use $n$ independent domains, each retaining one fair binary structure, independently flipped each sampling step with probability $p\le1/2$. Append arbitrary independently redrawn internal-minimum labels. By the Markov property only the two nearest structure snapshots matter. The result is
$$
 n\left[\log 2-h_2((1-(1-2p)^{2t})/2)\right].
$$
Thus the count approaches $2^n$ in the separated-timescale regime $pt\to0$, independently of how many minima lie inside a structure, but approaches one at long times for fixed $n$ and $p>0$. Extra fast labels with their own flip rates add their corresponding terms. This gives an explicit crossing between an inherent-structure count, a state count and no persistent labels.

For finite experimental error bars at fixed controls use independent paired samples. With $D=D_PD_F$ and $N$ samples the empirical joint law is within TV $\sqrt{(D\log 2+\log(2/\delta))/(2N)}$ except with probability $\delta$, by Hoeffding on every event. Cap the TV bound at one. Apply the same three entropy continuity estimates maximizing the bound over smaller TV distances. Stratify by fixed controls with known weights and split the failure budget across scales. These conservative bounds expose the cost of too fine a resolution. The protected interpretation as a state count requires the plateau conditions, while the observable and its scale increments remain defined even without them.
