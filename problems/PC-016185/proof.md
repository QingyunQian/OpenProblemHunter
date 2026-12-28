# Canonical peak spacing and the distinction between intercept and slope

Write the bracket in ΔB as F(a) with a = W/(D k_BT). The peak equation gives dx/da at zero equal to 4h(x₀)/x₀. Therefore F′(0) = (2−4/x₀²)/x₀ ≈ 0.544. The separation is 2[x₀k_BT + 0.544 W/D + O(k_BT a²)]/|v−u|. The slope factor is [F−aF′]/x₀ = 1+O(a²). Compare slopes.py and slopes.txt. A cooling test at weak pinning would search first for a nonzero intercept.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9857#issuecomment-8114306938) notes the near-zero intercept of the [reported doublet](https://arxiv.org/abs/2501.07471) and the slope extraction in Nature Communications 15, 7801, Fig. 2d.

The [thermopower and specific-heat paper, pp. 5–6](https://arxiv.org/abs/2501.07471) infers about 0.265 meV/T at 20 T and proposes Fermi-level motion as a possible contribution. Two issues are distinct. Can field-induced mixing create this **absolute** slope? Can number conservation make the two peaks appear this close together?

## A spectral bound including arbitrary mixing

Assume a one-particle field dependence $H(B)=H_0-BM$. Hybridization and crystal fields in $H_0$ can be arbitrary. A fixed $J=7/2$ Yb³⁺ multiplet with $g_J=8/7$ has $\|M\|\le4\mu_B$ along every axis. Ordinary spin-only bands with smaller moments and field-independent mixing cannot enlarge this norm. The min-max principle bounds all ordered energy slopes, including one-sided slopes at crossings, by 0.23154 meV/T using $\mu_B\simeq0.057884$ meV/T. Thus **even unrestricted mixing of crystal-field levels within this manifold falls short at fixed chemical potential**. A stationary point of a smooth dispersion has the same bound on its critical energy by the chain rule. A moving edge defined by an extremum obeys it by the uniform Lipschitz bound. This argument does not apply to arbitrary moving maxima of a broadened sum of spectra.

For fixed filling and fixed spectral multiplicities the number equation gives at positive temperature
$$
 \mu'=\frac{\sum_i w_i E_i'}{\sum_i w_i},\qquad
 w_i=f_i(1-f_i).
$$
Thus a tracked branch with common velocity $v$ and fraction $p$ of this compressibility weight moves relatively at $(1-p)(v-\bar v_{\rm rest})$. In units of $\mu_B$ the target is 4.58. Even opposite velocities bounded by 2.1 throughout a restricted low-energy model cannot do it. With bound 4 on both, $p$ must be below about 0.428. For $|v|=2.1$ and reservoir bound 4 one needs $p\lesssim0.250$ and an opposite reservoir velocity of magnitude at least $4.58/(1-p)-2.1$. In particular a large DOS peak can pin itself and reduce the relative effect. These are conditional velocity bounds; the quoted 2.1 for a ground-state branch need not bound every state.

## Canonical doublet theorem

The usual thermal factor 4.8 assumes an essentially fixed chemical potential in the peak calculation. Test its direction of error in a narrow-level limit. Let a level of spectral weight $W$ sweep linearly with velocity $v$ through a wide constant DOS reservoir $D$ translating rigidly with velocity $u$. Use the flat infinite-band approximation for **changes** of number. Write $\theta=k_BT$, $x=(E-\mu)/\theta$, $h(x)=1/[4\cosh^2(x/2)]$, $a=W/(D\theta)$. Center $B_0$ at half filling of the level. Number conservation gives
$$
 (v-u)(B-B_0)=\theta[x+a\tanh(x/2)/2].
$$
The map is strictly increasing in $x$ on the right. At fixed field the constant-number heat capacity in units of $k_B$ is the second thermal moment minus the square of the first divided by the zeroth, using weights $f(1-f)$ and dimensionless energy. This is obtained by differentiating the number and energy equations and eliminating $\partial_T\mu$. Reservoir moments are $D\theta(1,0,\pi^2/3)$. Hence above background the signal is
$$
 C_N/k_B-C_{\rm bg}/k_B=\frac{Wx^2 h(x)}{1+a h(x)} .
$$
The positive maximum $x_a$ solves $x_a\tanh(x_a/2)=2(1+a h(x_a))$. The left side increases from zero and the right side decreases weakly. Consequently $x_a\ge x_0=2.39936\ldots$, and
$$
 \Delta B=\frac{2\theta}{|v-u|}[x_a+(a/2)\tanh(x_a/2)].
$$
Using $2x_0\theta/\Delta B$ at a single temperature underestimates the velocity contrast in this model. That inference does not apply to the slope of a free-intercept linear fit.

## Discrimination

A rigid stationary reservoir plus local crystal-field mixing is excluded within these hypotheses. Opposite motion of a second band can work kinematically, but number feedback from the crossing alone goes the wrong way. Independent compressibility and field-dependent reservoir information would test the bounds. A neutral fermion version would have to impose its own number constraint and supply a mechanism for the electrical response. Orbital terms, changing degeneracies, field-dependent self-energy or hybridization and a finite-width asymmetric cusp can evade parts of the argument. In particular the paper fits a cusp, so the delta theorem is a diagnostic limit, not a refit. These results do not identify the microscopic carrier.
