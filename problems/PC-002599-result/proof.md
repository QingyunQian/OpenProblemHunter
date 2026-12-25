# A network lower bound and a transfer-length cancellation for the tiny graphite threshold voltage

An exclusion result and a quantitative device interpretation. The same voltage scale admits shunting and ordinary threshold explanations under explicit tests. No identification of a condensate in the specimen.

For any unfrustrated sinusoidal junction graph the two-terminal critical voltage product is at least the smallest local junction product times the spanning Josephson fraction of normal conductance. The reported scale would require a fraction below 2.3 parts per million for a 50 meV tunnel gap if measured two-terminal. Conversely the measured transfer geometry can hide voltage division, and remote attenuation cancels out of the product under specified conditions.

## A bound insensitive to network complexity

Let $`G_J`$ be the effective conductance of the graph formed by the active weak links using their own normal conductances $`g_e`$. Require a spanning path and $`I_e=c_e\sin\theta_e`$ with $`c_e\ge V_*g_e`$. All phase differences come from vertex phases with no offsets. Other normal bypasses have zero dc current at zero voltage. Let $`G_{\rm all}`$ be total normal conductance including bypasses.

Impose terminal phases $`0,\theta`$ with $`0<\theta<\pi/2`$. Minimize $`\sum c_e(1-\cos\theta_e)`$ on internal phases in $`[0,\theta]`$. An internal boundary minimizer can occur only when the neighbors there agree, by taking a one-sided derivative. The solution thus obeys Kirchhoff balance and is stable by the positive weighted Laplacian (discard floating components). The current-controlled branch is stable as well, fixing one phase and subtracting the linear work at the other. At this solution freeze the secant conductances $`c_e\sin\theta_e/\theta_e`$, interpreted continuously. They are at least $`2V_*g_e/\pi`$. The same phases solve this linear network, so Rayleigh monotonicity gives $`I(\theta)\ge 2\theta V_*G_J/\pi`$. Taking the supremum gives

```math
I_c R_{\rm two}\ge V_*G_J/G_{\rm all}.
```

Equality is possible for one ideal junction with a parallel bypass. Parallel strands alone do not dilute a common local voltage scale.

If the normal measured potential difference is $`b`$ times the terminal voltage and the onset current corresponds to that same graph, multiply the right side by $`|b|`$. Separate voltage probes can have arbitrarily small $`b`$. For the reported 0.9 mA and 0.2 milliohm, $`|b|G_J/G_{\rm all}\le2.29\times10^{-6}`$ approximately at 50 meV, or $`1.43\times10^{-6}`$ at 80 meV using the ideal zero-temperature formula. A single 50 meV junction carrying 0.9 mA would need 87.27 ohm intrinsic normal resistance. With $`b=1`$ a bypass of almost exactly 0.2 milliohm then explains the measured slope. It must also track the junction's normal conductance closely over temperature and field to preserve the small product. For fixed 50 meV even the tunnel hyperbolic tangent reduces the voltage scale by about a quarter at 300 K.

## Transfer geometry and a competing null

Model a wrinkle and substrate return by two parallel rails with differential resistance per length $`r`$, transfer conductance per length $`g`$, and differential current $`I_s`$. In the unloaded exponential region $`V'=-r I_s`$, $`I_s'=-gV`$. Thus $`\ell=(rg)^{-1/2}`$ and $`I_s=\eta I_{\rm inj}e^{-x/\ell}`$ with launch fraction $`\eta`$. For differential taps a distance $`d`$ apart and a local onset $`I_s(x)=I_*`$, extrapolating the same profile to onset gives

```math
R_N(x)=\eta e^{-x/\ell} r\ell(1-e^{-d/\ell}),\qquad I_c^{\rm inj}(x)=I_*e^{x/\ell}/\eta.
```

This is a differential-rail model, not an exact inversion of the actual lead arrangement. It predicts identical products for different launch efficiencies and positions even as the two factors change exponentially. With $`d=0.2`$ mm and $`\ell=0.5`$ mm, unit launch at the reference tap gives $`r=1.213`$ ohm/m and $`g`$ about $`3.30\times10^6`$ S/m from the reported slope. With $`I_*=0.9`$ mA the product is 0.18 microvolt. Moving 0.4 mm away multiplies the threshold by 2.23 and the slope by 0.449. If the profile itself changes upon switching, measure the ratio of launch factors on the two branches before applying this cancellation.

A purely ohmic trace censored at voltage $`V_f`$ gives exactly $`I_c^{\rm app}=V_f/R_N`$ independent of $`T,B`$, with the same falling or rising threshold trends and no genuine discontinuity. This null predicts a threshold tracking gain and integration time and cannot generate a resolved half-resistance branch. Record raw unsuppressed bipolar traces and vary bandwidth. Independently vary $`d`$ at fixed onset location: the transfer model predicts the factor $`1-e^{-d/\ell}`$ whereas a fixed floor gives a constant product. Kelvin measurements across a single wrinkle plus normal-region potential mapping can bound $`b`$ and the bypass fraction. Finally, under microwave drive look for phase locking at $`hf/(2e)`$ per synchronized junction after voltage division. These tests separate distinct interpretations that a constant voltage product alone cannot distinguish.

## Context and sources

I use the electrode spacing, fitted transfer length and low-temperature example of arXiv:2208.00854. The graph theorem, branching constraint and comparison to a voltage-floor control are the new steps. I found no prior Commons result.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2599) · [arXiv 2208.00854](https://arxiv.org/abs/2208.00854)
