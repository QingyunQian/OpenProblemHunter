# What a sound-speed peak can test about color pairing

Use $T=0$ for the formulas and compare with cold data, keeping the finite-temperature qualification. Set $c=1$. Write $\mu$ for quark chemical potential in the baryonic cases, and for the magnitude of the chemical potentials of $u$ and $\bar d$ in the isospin case. Thus a charged pion couples to $2\mu$. All derivatives below are along the physical equilibrium curve, after eliminating any neutralizing chemical potentials and order parameters. Converting to a differently normalized charge leaves the sound speed invariant.

**Answer.** Singlet pairing is essential for the *particular light gauge-invariant boson onset* shared by the two sign-free examples. There is no singlet selection rule for the positive stiffness contribution from a slowly varying gap on a Fermi surface. The latter can make a peak even for colored diquarks. Its magnitude and even its sign are dynamical. The observed heights and locations cannot be transferred to baryon-dense QCD. In fact a simple constant-coefficient interpolation fails a cross-check against the two sign-free systems. Below I give a diagnostic, a nonsinglet example and the data test.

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

## The controlled limits

In two-color QCD, the antisymmetric two-fundamental color tensor is invariant. A light diquark can be a gauge-invariant member of the pseudo-Goldstone multiplet. At isospin density a charged pion is a light gauge-invariant quark-antiquark state. In contrast $3\otimes3=\bar3\oplus6$ has no singlet. The two-quark field at baryon density in three colors cannot support the same gauge-invariant light diquark onset. A baryonic or composite superfluid is another possibility and has different matching. Likewise a colored pair can produce color Meissner screening, which a singlet condensate alone cannot. Screening, neutrality costs and residual ungapped modes enter the pressure matching. They have no universal sign in (1).

Put $\mu_0=m_{\rm PS}/2$ or $m_\pi/2$, $x=\mu/\mu_0$. The leading chiral potential to minimize over the condensate angle has the form $-K(\mu^2\sin^2\theta+2\mu_0^2\cos\theta)$ with $K>0$. The minimum for $x>1$ has $\cos\theta=x^{-2}$. Subtracting the vacuum gives

$$
P=K\mu_0^2(x^2+x^{-2}-2),\quad
\frac n{2K\mu_0}=x-x^{-3},\qquad
C=\frac{x^4-1}{x^4+3}.
$$

The stiffness rises through $1/3$ at $x=3^{1/4}$, or $n/(2K\mu_0)=2\,3^{-3/4}$, **if** the expansion still holds there. Its derivative is positive for all $x>1$. It cannot by itself explain a descending side. Repulsive compressible bosonic matter is more general than singlet quark pairing. Here the particular masses, charges and chiral angle follow from the singlet spectrum.

To state the range quantitatively, require the chiral expansion variables $m_{\rm PS}/\Lambda_\chi,\,2\mu/\Lambda_\chi\le e\ll1$ with the appropriate light mass and first omitted scale for each theory. Then $1<x\le X=e\Lambda_\chi/m_{\rm PS}$ and $0<n/(2K\mu_0)\le X-X^{-3}$ at this order, only when $X>1$. Temperature must be negligible relative to the density scales, in particular $T\ll 2(\mu-\mu_0)$ near onset. There is no parametric accuracy claim for the heavy lattice pion. In the opposite limit a common weak-coupling comparison requires $g(\mu)\ll1$, masses and gaps small relative to $\mu$, and $T\ll\Delta$ on gapped branches. For a chosen tolerance $e$, let $\mu_h$ be a scale above which $g,m_f/\mu,|\Delta_i|/\mu\le e$ on the branch. Then $n\gtrsim N_c N_{\rm active}\mu_h^3/(3\pi^2)$ to leading order, counting the two oppositely charged Fermi surfaces positively at isospin density. For example with one-loop $g^2=8\pi^2/[\beta_0\log(\mu/\Lambda)]$, $\beta_0=(11N_c-2N_f)/3$, the coupling test alone requires $\mu/\Lambda\ge\exp[8\pi^2/(\beta_0 e^2)]$ in this convention. These are expansion criteria, not numerical EFT error bounds.

At asymptotically weak coupling $P_b=A\mu^4(1-k g^2+\cdots)$ with $k>0$ gives a negative defect of order $g^4\mu^4$. A weak-coupling gap fraction of order $g^{-p}\exp(-b/g)$, $b>0$, and its logarithmic derivatives are smaller than any power. Thus a pairing-driven excess cannot persist to arbitrarily high density in this regime. No jointly controlled microscopic window at the observed crossover peaks follows from these limits.

## A nonsinglet existence test

Here is an explicit equilibrium example on a finite density interval. In three degenerate flavors let $\Phi$ transform as a color antitriplet in each of three flavor columns and let $z=\operatorname{tr}(\Phi^\dagger\Phi)$. Maximize the following mean-field pressure, with positive coefficients and $y=\mu/L$,

$$
A\mu^4+\alpha\mu^2 z-\beta(1+y^2)z^2
-\gamma\,\operatorname{tr}[(\Phi^\dagger\Phi-zI/3)^2].
$$

The maximum is color-flavor locked with equal singular values and $z=\alpha\mu^2/[2\beta(1+y^2)]$. Equal flavor populations and the unbroken diagonal symmetry give zero traceless charge densities, including electric charge for $u,d,s$. The model has a positive radial curvature of the free energy and penalizes splitting. A positive gauge-covariant spatial gradient cost can be included. This is a gauge-fixed description of a Higgs phase. It does not require a gauge-invariant expectation value of a colored operator.

Elimination yields $P=A\mu^4[1+h/(1+y^2)]$ with $h=\alpha^2/(4A\beta)>0$. Writing $t=y^2$,

$$
C=\frac{1+h(1+t/2)/(1+t)^2}{3+h(6+3t+t^2)/[2(1+t)^3]}.
$$

The denominator is positive. Three times the numerator minus the denominator is $ht(3+t)/(1+t)^3>0$ and the denominator exceeds the numerator. Thus the EOS is stable and causal with a strict excess. The gap contribution alone makes a peak, as witnessed already at $y=0.1,1,10$ below. The peak persists under sufficiently small smooth perturbations of $P$ in the twice-differentiable norm on this compact interval. The normal phase could instead dominate the defect, as in the weak-coupling limit. No QCD fit is assumed.

## Cross-check against the sign-free equations of state

I use the published cold-lattice observables rather than a continuum extrapolation. [Iida and Itou, Fig. 3 and accompanying text](https://arxiv.org/pdf/2207.01253) report a tentative two-color maximum near $\mu/m_{\rm PS}=1$, pressure ratio $P/P_{\rm SB}\simeq0.84$ at the high end $\mu/m_{\rm PS}=1.28$, and agreement with the onset shape in the BEC regime. [The source review, Fig. 5](https://arxiv.org/pdf/2607.04624) compares the 40 and 80 MeV results and emphasizes the limitations of the cold approximation. [Brandt, Cuteri and Endrődi, Eq. (4.8) and preceding text](https://arxiv.org/pdf/2212.14016) give the isospin tests in the following table. All crossings and peaks have been rescaled to $x$.

| system | crossing | peak position | peak $C$ | peak $w$ from central $C$ |
|---|---:|---:|---:|---:|
| isospin, $a_{\rm lat}\simeq0.22$ fm | $1.286(8)$ | $1.52(8)$ | $0.55(3)$ | 1.182 |
| isospin, $a_{\rm lat}\simeq0.15$ fm | $1.292(10)$ | $1.56(10)$ | $0.57(3)$ | 1.246 |
| two-color, cold estimate | above onset | about 2 | $>1/3$ | positive |

The onset expression gets the scale of the first crossings but gives $x=1.3161$ and no peak. Test whether just adding conformal density and a constant-gap stiffness term and enforcing a vanishing density at onset suffices. A convenient nested test family is

$$
F=F_0(1+u-v),\quad u=a x^{-2},\quad v=(1+a)x^{-p},\quad a>0,\ p>2.
$$

Here $F_0$ is positive. The corresponding $P$ follows by one integration with $P(1)=0$. For $p=6$ the three nonconstant terms in $P$ are proportional to $x^4,x^2,x^{-2}$. This shape is closely related to the chiral-partner parametrization, whose peak restriction was obtained by [Kawaguchi and Suenaga, Sec. on the peak condition](https://arxiv.org/pdf/2402.00430). More generally the last density term parametrizes depletion toward onset. Direct differentiation gives

$$
 w=\frac{2u-pv}{1+u-v},\qquad
 Dw=\frac{-4u+p^2v+(p-2)^2uv}{(1+u-v)^2}.
$$

The density is positive for $x>1$, and $3F+DF=F_0[3+u+(p-3)v]>0$. The numerator of $Dw$ divided by $u$ is strictly decreasing with $x$, so there is one peak after the crossing. For $p=6$ the crossing is $[3(1+a)/a]^{1/4}>3^{1/4}$. The numerator of $Dw$ at $x=2$ is $(a-3)^2/16$, so the maximum occurs at $x\ge2$. Both isospin locations are too early.

* **Two-color test.** Taking the approximate peak position literally gives $p=6,a=3,C_{\rm pk}=3/7$. With $F_0$ equal to the free normalization, the predicted pressure ratio at $x=2.56$ is $[x^4-1+2a(x^2-1)+2(1+a)(x^{-2}-1)]/x^4=1.595$. Comparing to 0.84 would require an effective normalization 0.527 times the free one over this interval. Thus reproducing just the peak scale with this simple shape does not automatically reproduce the pressure. This is a central-value consistency test, sensitive to the tentative peak location, finite temperature and lattice normalization.
* **Isospin test with a faster depletion term.** Fit only the two locations, leaving the height for testing. Write $a=p/(2x_c^{p-2}-p)$ from $w(x_c)=0$, and solve $Dw(x_{\rm pk})=0$. On $8\le p\le40$ each equation has one root. Indeed the positive terms after dividing its numerator by $u$ are $2p(x_c/x_{\rm pk})^{p-2}$ and $(p-2)^2(1+a)x_{\rm pk}^{-p}$, both decreasing there for the indicated central locations, with a bracketed change of sign after subtracting 4. The fits give $(p,a)=(14.7155,0.4294),(12.8019,0.6727)$. The predicted heights $0.3672,0.3814$ fall well short of $0.55,0.57$. These are conditional predictions at the central locations, without a covariance fit. They test this specific branch of the interpolation.

The positive slow-gap contribution is compatible with the sign of the excess in both systems. A universal transfer of the minimal constant-coefficient shape fails these quantitative checks. Running stiffness, changes in the normal pressure and additional modes can all matter. For comparison the nonsinglet example at $h=0.04$ has $C(0.1)=0.333458$, $C(1)=0.335537$, $C(10)=0.333378$. It demonstrates the *possibility* of a peak without presuming that microscopic three-color QCD realizes these coefficients.

The supplied [script](verify.py) calculates the predictions and checks the stationary points. Neither the lattice comparison nor the construction extrapolates the physical baryonic EOS through a sign problem.
