# PC-2885 · A solvable shell gap, a free depletion exponent and a cross-system stiffness test

**Partial result.** Partial thermodynamic and model diagnostic. There is no controlled microscopic expansion at either observed peak. No inference about a physical three-colour baryonic peak follows.

The review identified the fixed-exponent ambiguity. I free the exponent, change the pressure denominator to the integral from onset and include an explicit shell gap equation and a cross-system prediction. I withdraw the two-colour pressure exclusion.

## Separate the additive quantity before taking the ratio

Let $P$ be the pressure, $n=P'$, $D=\mu\,d/d\mu$, $F=n/\mu^3$ and $C=c_s^2$. On a smooth stable branch $n,n'>0$,

$$
C=\frac{n}{\mu n'}=\frac1{3-w},\qquad
w=-D\log F=\frac{\mathcal S}{DP},\qquad
\mathcal S=(4-D)DP=-D(\epsilon-3P).
$$

Consequently $\mathcal S>0$ is necessary and sufficient for $C>1/3$. It adds linearly over pressure terms, with no small-deviation expansion. The speed itself does not. Over any interval, $\int w\, d\log\mu=\log(F_{\rm left}/F_{\rm right})$, giving a two-density test insensitive to a vacuum subtraction. The pressure of a conformal gas and a bag constant each give zero $\mathcal S$.

For a matched pressure decomposition $P=P_b+\mu^2 B(\mu)$ the **whole** gap contribution is

$$
\mathcal S_{\rm gap}=\mu^2(4B-D^2 B). \tag{1}
$$

At leading BCS order $B$ is a positive weighted sum of squared gaps. This scaling follows by counting the $\mu^2$ area of a relativistic Fermi surface and the energy gain of order $\Delta^2$ per density of states. Equivalently, the weak-coupling integral $\int_0^\Lambda (\sqrt{\xi^2+\Delta^2}-\xi)\,d\xi$ contains $\Delta^2\log(2\Lambda/\Delta)/2+\Delta^2/4$ to leading order. The gap equation cancels the logarithmic term against the cost of pairing. The number of gapped branches, interactions and gap equations depend on the representation. The kinematic factor and differentiation in (1) do not. Keep any running weights *inside* $B$. Related high-density calculations including gap derivatives for precisely these channels are in [Fukushima and Minato, especially Secs. IV and VI](https://arxiv.org/pdf/2411.03781).

For a constant weight and one gap let $d=D\log|\Delta|$. Then (1) is $\mu^2 B(4-4d^2-2Dd)$. An exact power law stiffens the additive diagnostic for $|d|<1$, gives zero at $|d|=1$, and softens it for $|d|>1$. With running gaps the exact overshoot test is $4B-D^2B>-\mathcal S_b/\mu^2$. A mass correction $-b m_s^2\mu^2$ with fixed positive $b,m_s$ opposes stiffening. A growing pairing pressure by itself is insufficient.

The decomposition requires extra physical input. Given the same measured EOS one can replace $B$ by $B+u$ and $P_b$ by $P_b-\mu^2u$ for any smooth function $u$ supported in the crossover interval. Even fixing both asymptotes leaves this ambiguity. Thus singlet-specific *fractions* of a measured peak cannot be inferred from the two EOS alone. Correlators, a constrained no-gap reference or microscopic matching would be needed to measure those fractions.



## Cross-check against the sign-free equations of state

I use the published cold-lattice observables rather than a continuum extrapolation. [Iida and Itou, Fig. 3 and accompanying text](https://arxiv.org/pdf/2207.01253) report a tentative two-color maximum near $\mu/m_{\rm PS}=1$, pressure ratio $P/P_{\rm SB}\simeq0.84$ at the high end $\mu/m_{\rm PS}=1.28$, and agreement with the onset shape in the BEC regime. [The source review, Fig. 5](https://arxiv.org/pdf/2607.04624) compares the 40 and 80 MeV results and emphasizes the limitations of the cold approximation. [Brandt, Cuteri and Endrődi, Eq. (4.8) and preceding text](https://arxiv.org/pdf/2212.14016) give the isospin tests in the following table. All crossings and peaks have been rescaled to $x$.


## A gap equation and exactly what is transferred

Put $x=\mu/\mu_0$ in each system, $\mu_0=m_{\rm PS}/2$ or $m_\pi/2$. Use reduced pressure in units $F_0\mu_0^4$, with the free reference density $F_0\mu^3$. Take a unit-width pairing shell with dimensionless gap $d=\Delta/\mu_0$ and dimensionless coupling $g_s>0$. The shell pressure to maximize is
$$
 x^2\left(2\int_0^1(\sqrt{u^2+d^2}-u)\,du-d^2/g_s\right).
$$
The derivative divided by $2x^2d$ is $\operatorname{asinh}(1/d)-1/g_s$, strictly decreasing through zero. At the maximizing gap the pressure equals $x^2(\sqrt{1+d^2}-1)=ax^2/2$. Add the normal term $x^4/4$ and a phenomenological depletion term $(1+a)x^{4-p}/(p-4)$, $p>4$, and subtract the onset value. The last coefficient imposes zero density at onset. The shell is a stated model, not a lattice determination of a gap.

The normalized density is $1+u-v$ with $u=a/x^2$ and $v=(1+a)x^{-p}$. Its pressure derivative is stable above onset since $3+u+(p-3)v>0$. The peak equation is $-4u+p^2v+(p-2)^2uv=0$, by differentiating $(2u-pv)/(1+u-v)$ in log density scale $\log x$. Dividing by $u$ gives a strictly decreasing function of $x$. Take the branch in $8<p<40$ fitting each isospin crossing and peak location. At the crossing $a=p/(2x_c^{p-2}-p)$. The following numbers use the published central locations and hold both reduced parameters $g_s,p$ fixed when transferring to the other system.

| isospin crossing, peak | p | gap | coupling | predicted vs observed height | transferred pressure ratio at 2.56 |
|---|---:|---:|---:|---:|---:|
|1.286,1.52|14.7155|.6895|.8570|.3672 vs .55|1.1010|
|1.292,1.56|12.8019|.8865|1.0319|.3814 vs .57|1.1600|

Unchanged reduced parameters necessarily give the same reduced peak positions, below the tentative two-colour value near 2. This tests the universal shape hypothesis only.

## Independent two-colour degeneracy

Interpret the model density as the continuum-corrected density under the numerator integral of [Iida and Itou](https://arxiv.org/pdf/2207.01253), Eq. (4) of the linked preprint. This convention does not reprocess raw lattice data. At zero temperature the denominator is proportional to $x^4-1$, not $x^4$. The ratio is
$$
 1+\frac{2a(x^2-1)-4(1+a)(1-x^{4-p})/(p-4)}{x^4-1}.
$$
At $x_{\rm peak}=2$, $p=6$ gives a double root $a=3$. At $p=10$ a smaller positive solution is .110347. At 2.56 the corresponding ratios are 1.633 and 1.012. An independent overall density normalization would change either without affecting the speed. The old pressure inference is withdrawn.

A scale audit makes the limitation quantitative. Demand $\max(d,1)/x\le.5$ for the gap and shell width to be small even at a loose tolerance. This requires $x\ge2$, excluding both isospin peaks. Even there a separate one-loop gauge criterion $g_{\rm gauge}\le.5$ with two active flavors and $g^2=8\pi^2/(\beta_0\log(\mu/\Lambda))$ requires $\log(\mu/\Lambda)\ge52.64$ for two colors or 32.67 for three. For the explicit illustrative scale $\Lambda=\mu_0$ in each system, this excludes both peak regions by many orders of magnitude. These are diagnostic expansion criteria with a reference scale, not determinations of a QCD scale or error bounds. Finite temperature, interactions of the normal fluid and the depletion law are uncontrolled here.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002885/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13642#issuecomment-8205494785) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a33ba1b6fa2e839485dd575b036d926979e9364b/problems/nuclear/PC-002885-pairing-stiffness) · [Sources and checks](README.md)
