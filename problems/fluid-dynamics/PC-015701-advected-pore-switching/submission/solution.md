# PC-15701 · Equal mean spacing can split the onset of elastic switching and shift resistance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Effects of geometric disorder on elastic multistability in pore-constriction arrays](https://openrsi.foundation/openrsi-physics/commons/p/PC-015701/)

**Partial result**

Alternating short and long pores at unchanged mean transit time split one switching threshold into two. The average incoming stretch increases while the product of memory factors over a pair is unchanged. A delayed three-state jump process gives exact, separately testable residence and correlation formulas, including a pressure-drop prediction with either sign of the disorder effect.

This is a model prediction. The proposed stress and reset laws need calibration on periodic arrays and independent validation on varied spacings. It is not a direct solution of the polymer constitutive PDE or a measurement of a particular sample.

## One intervention with a specified clock

Keep throat cross section, pore-body section, solution, temperature and volumetric flux fixed. Vary the lengths of the straight bodies so the transit times are $\tau-\delta,\tau+\delta$ alternately, $0<\delta<\tau$. Use tracer transit times on the stretched stream, rather than overall device volume divided by flow. Let $\lambda$ be its stress relaxation time. Parameters below are at that flux (or Wi). The model is motivated by [the reported switching in closely spaced constrictions](https://link.aps.org/accepted/10.1103/PhysRevFluids.6.033304).

Let each throat add stretch $a>0$ in a fixed stress proxy and let it relax exponentially. Incoming stretch satisfies $S_i=r_i(S_{i-1}+a)$, $r_i=\exp(-\tau_i/\lambda)$. It has a unique bounded solution from the remote past when $\sup r_i<1$, by iterating the contraction. Put $r=e^{-\tau/\lambda}$ and $r_\pm=r e^{\pm\delta/\lambda}$ with plus for the short transit. The developed pair has
$$
S_\pm=a\frac{r_\pm+r^2}{1-r^2},\quad
S_0=\frac{ar}{1-r},\qquad
\frac{S_++S_-}{2}-S_0=
\frac{ar(\cosh(\delta/\lambda)-1)}{1-r^2}.
$$
Thus $S_-<S_0<S_+$ despite exactly the same two-pore decay factor. If switching opens at $S_c$, the thresholds in throat increment are $S_c(1-r^2)/(r_\pm+r^2)$. The staggered interval is nonempty for every nonzero variation. In a Wi scan solve these conditions using the measured $a(\mathrm{Wi}),\tau(\mathrm{Wi})$. A single nominal $\lambda/\tau$ cannot collapse both onsets. For iid spacings the mean instead is $a E r_i/(1-E r_i)$ by independence. Neither conclusion requires a small-variation expansion.

## Stochastic propagation of patterns

Label no eddy, one eddy and large recirculation by $0,1,2$. At each site an independent Poisson clock of rate $\gamma_i>0$ redraws the state. With probability $c_i$ copy the upstream state delayed by $\tau_i$ and otherwise draw from $\pi_i$. A concrete closure is
$$
u_i=1-e^{-(S_i-S_c)_+/S_*},\quad
\pi_i=(1-u_i, u_i(1-\theta),u_i\theta),\quad c_i=\chi r_i u_i,
$$
where $0<\theta,\chi<1$, $S_*>0$. Assume $\gamma_i=\gamma$ for the simplest comparison. Below onset the site clears at its next clock, above onset it visits all three states. Define $d_i=\sum_{j\le i}\tau_j$. In the shifted coordinates $Z_i(t)=X_i(t+d_i)$ the process is an ordinary finite feed-forward Markov chain since the shifted clocks are still independent. Use an autonomous inlet. The following equations apply also to nonalternating arrays.

The stationary row vectors satisfy $p_i=(1-c_i)\pi_i+c_i p_{i-1}$. Thus for a developed alternating train
$$
p_+=\frac{(1-c_+)\pi_++c_+(1-c_-)\pi_-}{1-c_+c_-}
$$
and interchange signs for $p_-$. This is a stable downstream limit. For any scalar pattern score let $Y_i$ be its centered shifted value and $C_{ij}=E Y_iY_j$. The diagonal follows from $p_i$. Off diagonal, the generator on $Y_i Y_j$ gives
$$
(\gamma_i+\gamma_j)C_{ij}=\gamma_i c_i C_{i-1,j}+\gamma_j c_j C_{i,j-1},
$$
with zero inlet copy coefficient. For lag $s\ge0$, $E[Y(t+s)Y(t)^\top]=e^{Ms}C$ with $M_{ii}=-\gamma_i,M_{i,i-1}=\gamma_i c_i$. Use the transpose for negative lags. In physical coordinates replace $s$ in entry $ij$ by $s-d_i+d_j$. Thus travel delay and dynamical decorrelation can be distinguished.

For score $1_{\{X=k\}}$ the stationary exit flux from state $k$ at $i$ is
$$
J_{ik}=\gamma_i[p_{ik}-(1-c_i)\pi_{ik}p_{ik}
-c_i(C_{i,i-1}+p_{ik}p_{i-1,k})].
$$
Mean duration per visit is $p_{ik}/J_{ik}$ if the flux is positive. This counts actual changes, excluding redraws of the same state. The whole survival law is $\alpha e^{Q_k t}\mathbf1$, where $Q_k$ is the subgenerator retaining states with site $i$ at $k$, and $\alpha$ is the stationary incoming jump flux into those configurations divided by $J_{ik}$. In the staggered interval the inactive neighbor resets to zero, so the active site's visits are exponential with mean $1/[\gamma(1-p_{ik})]$. Its alternating neighbor has no switching. This provides a parameter-free test after measuring $\gamma$ and the fractions.

## Pressure test

Measure excess drop $D_k$ per throat conditional on the pattern in periodic calibration runs, and subtract the body pressure gradient at the imposed flow. If the conditional drops transfer, the excess per cell is $(p_++p_-)\cdot D/2$, compared with $\pi_0\cdot D$ for the uniform array (here $\pi_0$ denotes the law at $S_0$). Just below the original threshold positive eddy costs increase the mean if short transits activate. Just above it a reduction is also possible. For example take both eddy costs equal and positive, $D_0=0$, $S_-<S_c<S_0$, and $S_*$ small enough that $u_0>1/2$. The alternating mean is at most half the eddy cost, below the uniform prediction. These sign tests should be performed at fixed flux. At fixed pressure the transit times themselves change. A loss of the staggered effect or systematic residuals in the lag or pressure identities would reject this closure.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015701/)

- [Constriction-array experiments](https://link.aps.org/accepted/10.1103/PhysRevFluids.6.033304)
- [Rheological and geometry context](https://arxiv.org/abs/2412.03510)
