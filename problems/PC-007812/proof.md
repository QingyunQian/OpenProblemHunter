# Two relaxation times, dilution of new pairs and a transient scaling law

## A contact process with a moving population profile

Use units in which the steady mass density on the occupied support is one. Let $\dot N=g(t)N$, $g\ge0$. Represent positions as $R(t)z$, with labels $z$ sampled independently from a fixed probability measure on a bounded reference support. Existing labels move by the common dilation. New residents draw fresh labels. Take the mass inside a typical small radius to scale as radius to the power $D$, more precisely $\Pr(|z-z'|\le u)\le C u^D$. The ordinary uniform ball is an example. Let $S=R^D$ be the spatial scale in volume units and put
$$
 \tau_s\dot S=N-S,\qquad d=N/S,\qquad
 \dot d=g d+d(1-d)/\tau_s . \tag{1}
$$
At fixed population the occupied volume relaxes exponentially and the density relaxes to one with linearized time $\tau_s$. This moving density obeys mass conservation with the source from growth. Its nonlinear density relaxation is a model choice.

For a pair of labels at separation $u$, a Poisson clock of rate $1/\tau_c$ redraws the link with probability
$$
 p_\gamma(Ru)=\min(1,(r_0/(Ru))^\gamma),\qquad 0<\gamma<D .
$$
Each pair starts inactive on entry. Give an active link output $2y$ per unit time. Work with the continuum mean pair mass $N^2/2$ (exact in factorial expectation for independent Poisson entries with mean population $N$). Let $P_\gamma(S)=\mathbb E p_\gamma(R|z-z'|)$ and let $C$ be the active fraction of all potential pairs. Because existing links refresh while the pair pool grows,
$$
 \dot C=(P_\gamma-C)/\tau_c-2g C,\qquad
 Y=y N^2 C,\qquad
 \tau_c\dot Y=yN^2 P_\gamma(S)-Y. \tag{2}
$$
The dilution term in the fraction equation matters. For deterministic integer arrivals one can use $N(N-1)$ in the last equation and an entry rule at each jump. A relaxation equation for the fraction without dilution describes different initialization of new links.

These equations give the entire response. With $F(t)=yN(t)^2P_{\gamma(t)}(S(t))$,
$$
 S(t)=S_0e^{-t/\tau_s}+\int_0^t e^{-(t-u)/\tau_s}N(u)\,du/\tau_s,\quad
 Y(t)=Y_0e^{-t/\tau_c}+\int_0^t e^{-(t-u)/\tau_c}F(u)\,du/\tau_c .
$$
Where $gY>0$, the instantaneous elasticity is $(F/Y-1)/(g\tau_c)$. The convolutions also work at a pause in growth, when a slope with respect to population is undefined.

## Scale limit and the leading correction

Write $\alpha=\gamma/D$, $\beta=2-\alpha$ and $K_\gamma=r_0^\gamma\mathbb E |z-z'|^{-\gamma}$. Integration over $u<r_0/R$ using the pair bound gives a finite negative moment and
$$
 P_\gamma(S)=K_\gamma S^{-\alpha}+O(S^{-1}).
$$
Indeed the clipped-off excess is bounded by a constant times $(r_0/R)^\gamma(r_0/R)^{D-\gamma}$. For $g$ constant the exact volume is
$$
 S(t)=N(t)/(1+g\tau_s)+(S_0-N_0/(1+g\tau_s))e^{-t/\tau_s}.
$$
Consequently after initial transients at large size,
$$
 \frac{Y}{yK_\gamma N^\beta}\ \longrightarrow\
 A(g)=\frac{(1+g\tau_s)^\alpha}{1+\beta g\tau_c}. \tag{3}
$$
For $g>0$ this follows by integrating the exponential source against the causal kernel. Its relative clipping error decays like $N^{-(1-\alpha)}$ since the error in the source is $O(N)$. At $g=0$ the exact steady output uses the clipped $P$.

The static amplitude is recovered to leading order if both products are small, with linear correction
$$
 A=1+\alpha g\tau_s-\beta g\tau_c+
 O((g\tau_s+g\tau_c)^2).
$$
Spatial crowding raises output, delayed entry of links lowers it. A cancellation can mimic the static law even when neither lag is small. Under sustained constant growth the *exponent* returns to $\beta$ even for order-one products. A permanent exponent shift cannot be inferred merely from the existence of these delays. For a smooth slowly varying $g$ and fixed $\gamma$, expanding the two exponential integrals after transients instead gives
$$
 \ln Y=\ln(yK_\gamma)+\beta\ln N+(\alpha\tau_s-\beta\tau_c)g+
 O(\tau^2(\|g\|_\infty^2+\|\dot g\|_\infty)),
$$
in the leading large-city law, $\tau=\max(\tau_s,\tau_c)$. This follows by Taylor expanding $N(t-u)$ and then the leading source under the kernels, whose first two moments are $\tau_j,2\tau_j^2$. With bounded higher derivatives and growth bounded away from zero the slope correction to first order is $(\alpha\tau_s-\beta\tau_c)\dot g/g$. A jump requires the unexpanded solution.

## Two distinguishable shocks

Assume the leading law and a balanced exponential past at $g_0$. Change growth to $g_1$ at zero with population continuous. Then
$$
 S/N=\frac1{1+g_1\tau_s}+
 \left(\frac1{1+g_0\tau_s}-\frac1{1+g_1\tau_s}\right)e^{-(g_1+1/\tau_s)t}.
$$
Insert this expression, without linearization, in $F=yK_\gamma N^\beta(S/N)^{-\alpha}$ and use (2). Both $F$ and $Y$ are continuous at zero, so the initial elasticity jumps to $\beta g_0/g_1$ for $g_1>0$ and later returns to $\beta$. The volume fraction and normalized output have relaxation rates $g_1+1/\tau_s$ and $\beta g_1+1/\tau_c$ in the linearized approach, with a time times exponential at a repeated rate when the coupling is nonzero.

If instead $\gamma$ changes to $\gamma_1$ at constant growth, there is no change in spatial scale. With the new indices and $F_1(0)=yK_{\gamma_1}N_0^{\beta_1}(1+g\tau_s)^{\alpha_1}$,
$$
 Y(t)=\frac{F_1(0)e^{\beta_1gt}}{1+\beta_1g\tau_c}
 +\left(Y_0-\frac{F_1(0)}{1+\beta_1g\tau_c}\right)e^{-t/\tau_c}.
$$
Output is continuous but its derivative jumps by $(F_1(0)-F_0(0))/\tau_c$. Even with increasing population it can initially decline.

## Observable separation

A radius quantile of the resident distribution, raised to $D$ and calibrated at steady density, supplies $S$. In a transient (1) identifies $\tau_s=(N-S)/\dot S$ whenever the denominator is nonzero. Independently follow already-present pairs at given distance histories through a change of contact conditions. An old cohort has no dilution, and its link probability solves $\tau_c\dot C_{\rm old}=P_{\rm old}-C_{\rm old}$, where $P_{\rm old}$ averages the new kernel at those actual distances. After a step at fixed distances this is a pure contact exponential. Alternatively use $\tau_c=(F-Y)/\dot Y$ if output per link and the distance kernel are calibrated. Output versus population alone can lose both time constants through the cancellation in (3). These are predictions for a specified mechanism, not an empirical estimate of urban parameters.
