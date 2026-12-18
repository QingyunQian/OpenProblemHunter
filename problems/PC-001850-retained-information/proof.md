# Scale-resolved amorphous multiplicity by retained information

**Claim (`partial result`):** We define an operational, scale-resolved multiplicity $N_{\mathrm{eff}}(\Lambda; t, T)$ that counts distinguishable persistent information at a chosen resolution without identifying inherent structures one by one. Its equality to the mean-field configurational entropy $s_c$ is **conditional**: we give both a global decoding bound and an intensive per-block decoding bound (applicable under finite-lifetime rearrangements at fixed $(t, T)$), together with the explicit order of limits in $(t, T, |\Lambda|)$ needed for $s_{\mathrm{ret}} \to s_c$.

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

If $H(Z|C)/|\Lambda|\to s_c$, the two global decoding entropies and residual information being subextensive imply $s_{\rm ret}\to s_c$. However, because $\log M \sim s_c |\Lambda|$ for a global label $Z$, the global Fano penalty satisfies $f(e_\pm) \sim e_\pm s_c |\Lambda|$, which forces $e_\pm \to 0$ as $|\Lambda| \to \infty$ (this fails for $n$ independent finite-lifetime domains at fixed $p > 0, t > 0$, where $e = 1 - (1 - q_t)^n \to 1$ and the global lower bound becomes negative).

**Intensive per-block decoding bound and order of limits.** To handle finite dimensions with finite-lifetime rearrangements at fixed $(t, T)$, partition $\Lambda$ into $m$ spatial blocks $\Lambda_1, \dots, \Lambda_m$ with local structural labels $Z_r \in \{1, \dots, M_0\}$ ($M_0 \ge 2$ fixed, $\log M_0 = O(1)$), so $Z = (Z_1, \dots, Z_m)$. Let $P_r, F_r$ denote local past and future words supporting predictors of $Z_r$ with per-block error probabilities $e_{r,-}, e_{r,+}$, and set $f_0(e) := h_2(e) + e\log(M_0 - 1)$. By the chain rule and because conditioning cannot increase entropy,
$$
 H(Z\mid P, C) \le \sum_{r=1}^m H(Z_r\mid P_r, C) \le \sum_{r=1}^m f_0(e_{r,-}),
$$
and similarly for $H(Z\mid F, C)$, yielding the **two-sided intensive bound**
$$
 \frac{H(Z\mid C)}{|\Lambda|} - \frac{1}{|\Lambda|}\sum_{r=1}^m \bigl(f_0(e_{r,-}) + f_0(e_{r,+})\bigr)
 \;\le\; s_{\rm ret}(\Lambda; t, T) \;\le\;
 \frac{H(Z\mid C)}{|\Lambda|} + \frac{\Delta}{|\Lambda|},
$$
with the exact identity
$$
 s_{\rm ret}(\Lambda; t, T) - \frac{H(Z\mid C)}{|\Lambda|} = \frac{\Delta - H(Z\mid P, C) - H(Z\mid F, C) + H(Z\mid P, F, C)}{|\Lambda|}.
$$
Notice carefully what happens at fixed finite $(t, T)$: taking $|\Lambda| \to \infty$ first at fixed $(t, T)$ yields a scale-dependent density $s_{\rm ret}(t, T)$ constrained **only** by this two-sided bound, without any general strict inequality $s_{\rm ret}(t, T) < s_c$. Indeed, $s_{\rm ret}(t, T)$ can exceed $s_c$ whenever the residual information $\Delta = I(P; F\mid Z, C)$ is extensive at fixed $t$ and larger than the per-block decoding deficit (For an extensive-$\Delta$ counterexample, at $p = 0.01$, $p' = 0.001$, and $t = 1$ with a second slow binary label not included in $Z$, $s_{\rm ret} \approx 1.2746 > s_c = \log 2 \approx 0.6931$, see calibration below). Establishing a strict upper inequality $s_{\rm ret}(t, T) < H(Z\mid C)/|\Lambda|$ (resp. $< s_c$) requires an explicit additional hypothesis such as $\Delta < H(Z\mid P, C) + H(Z\mid F, C) - H(Z\mid P, F, C)$ (or $\Delta/|\Lambda|$ strictly smaller than the intensive decoding deficit, e.g., $\Delta = 0$ with nonvanishing per-block uncertainty $e_{r,\pm} > 0$). Convergence $s_{\rm ret} \to s_c$ is therefore **conditional** on the separated-timescale limit in which $t/\tau_{\rm vib} \to \infty$ (so $\Delta/|\Lambda| \to 0$) while $t/\tau_{\rm esc} \to 0$ (so the intensive per-block decoding error $\frac{1}{m}\sum_r (e_{r,-}+e_{r,+}) \to 0$, or $e_\pm \to 0$ under global decoding). For the mean-field decomposition with weights $w_z$, $H(Z\mid C)/|\Lambda|$ is the Shannon configurational entropy $-\sum w_z\log w_z$ per unit size at fixed controls, equaling the complexity of equally weighted typical states at exponential order when $-\log w_Z/|\Lambda|$ concentrates with convergence of means. This limit does not require infinite lifetimes in finite dimensions, and in the absence of these conditional hypotheses the operational density $s_{\rm ret}(t, T)$ is bounded only two-sidedly as above.

## Calibration and estimation

For an exactly solvable example use $n$ independent domains, each retaining one fair binary structure, independently flipped each sampling step with probability $p\le1/2$. Append arbitrary independently redrawn internal-minimum labels. By the Markov property only the two nearest structure snapshots matter. The result is
$$
 n\left[\log 2-h_2((1-(1-2p)^{2t})/2)\right].
$$
Thus $N_{\rm eff} = \exp\bigl(n[\log 2 - h_2(q_{2t})]\bigr)$ with $q_{2t} = (1 - (1-2p)^{2t})/2$, independently of how many minima lie inside a structure when those internal labels are redrawn independently ($\Delta = 0$). Reaching $N_{\rm eff} \sim 2^n$ (i.e. $N_{\rm eff}/2^n \to 1$) requires the total deficit $n h_2(q_{2t})$ to vanish, which holds only in the regime $n p t \to 0$ (up to logarithmic factors, since $h_2(q_{2t}) \sim 2pt\log(1/(pt))$). In this $\Delta = 0$ case at any fixed $p > 0$ and $t > 0$, the deficit $h_2(q_{2t}) > 0$ per domain persists as $n$ grows (keeping $s_{\rm ret} = \log 2 - h_2(q_{2t}) < \log 2$, while global decoding error $e = 1 - (1-q_t)^n \to 1$), and $N_{\rm eff} \to 1$ at long times for fixed $n, p > 0$.

By contrast, when internal degrees of freedom retain non-trivial memory so $\Delta$ is extensive at fixed $t$, $s_{\rm ret}$ can **exceed** $s_c$: appending a second independent slow binary label per domain with flip rate $p'$ that is omitted from $Z$ makes $\Delta/n = \log 2 - h_2(q'_{2t})$ extensive and yields
$$
 s_{\rm ret} = 2\log 2 - h_2(q_{2t}) - h_2(q'_{2t}).
$$
For instance, at $p = 0.01$, $p' = 0.001$, and $t = 1$ (verified in `check.py`), the single-label $\Delta = 0$ model gives $s_{\rm ret} \approx 0.5959 < s_c = \log 2 \approx 0.6931$, whereas adding the second slow label gives $s_{\rm ret} \approx 1.2746 > s_c = \log 2$, directly illustrating why the general fixed-$(t, T)$ result is a two-sided bound rather than a strict inequality $s_{\rm ret}(t, T) < s_c$. Extra fast labels with their own flip rates add their corresponding terms, exhibiting continuous scale dependence across regimes.

For finite experimental error bars at fixed controls use independent paired samples. With $D=D_PD_F$ and $N$ samples the empirical joint law is within TV $\sqrt{(D\log 2+\log(2/\delta))/(2N)}$ except with probability $\delta$, by Hoeffding on every event. Cap the TV bound at one. Apply the same three entropy continuity estimates maximizing the bound over smaller TV distances. Stratify by fixed controls with known weights and split the failure budget across scales. These conservative bounds expose the cost of too fine a resolution. The protected interpretation as a state count requires the plateau conditions, while the observable and its scale increments remain defined even without them.
