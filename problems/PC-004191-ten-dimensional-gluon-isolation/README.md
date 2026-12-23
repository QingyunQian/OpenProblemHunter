# PC-4191 | Six-point isolation in the ten-dimensional gluon sector

Use the gluon channels $R=1,\ldots,6$ of [Boisvert, Knop and Rastelli, §3](https://arxiv.org/pdf/2606.09980). The following is a conditional isolation theorem for the **four-gluon** observable. The contact and spectrum restrictions are explicit.

* Require the six-point scalar reflection condition of [Chiang, Huang and Weng](https://arxiv.org/pdf/2610.12318) on the four-dimensional momentum slice and the discrete R transformation used in [the collinear projection](https://arxiv.org/pdf/2610.02124). Scalars here are internal polarizations of the ten-dimensional gauge field. In particular one must exclude an independent parity-odd scalar remainder that spoils this projection. We do not derive this restriction from ten-dimensional chirality.
* Use meromorphic trees with ordinary simple particle poles in each channel, locally finite massive spectrum, nonzero gravitational and Yang–Mills residues and the strict fixed-transfer bounds of (3.14) uniformly at large complex energy away from the real poles. Require **finite spin at the first massive gluon-amplitude level**. The massless sector is the one in the question.
* Only for the final coupling selection, require **no reduced spin zero at the first level in $`R=3`$**. The functional result and the exclusions below do not use this last condition.

Then the common form factor and the shifted double-trace denominator are forced to be heterotic. With the last condition the coupling ratio is also heterotic. In particular none of the single-representation extremal spectra in §3.4, (3.41), extends under the first two restrictions. The heterotic point does have higher-point data. A claim about the pure four-graviton trajectories of §2 independently of their couplings to gluons would be stronger and is outside this result.

## 1. What six points imply on the slice

Use $s+t+u=0$, $`\mathrm{tr}(T^aT^b)=\delta^{ab}`$. Label the double trace by the invariant **within** a pair, so $`F^{DT}(s,t)`$ corresponds to $`M^{(2)}(t,u)`$ of the ten-dimensional source. Write $\kappa^2$ for the positive coefficient of the reduced massless gravitational pole. The other function is the adjacent-invariant single trace. By the ten-dimensional four-gluon super Ward identity the reduced functions are scalar functions of two invariants. Generic four-particle kinematics fit in the slice, so knowing these functions there determines them in ten dimensions.

We use the [all-order mixed and triple-trace identities of Danilo Hernandez, PC-4385 #521](https://github.com/OpenRSI-Foundation/physics-commons/issues/521), [proof §§2–3](https://github.com/unbowedgod/openrsi-physics-submissions/blob/main/PC-4385/submission/proof.md). Here is the detail necessary to transfer that argument. Restrict all momenta to four dimensions and decompose the massless states under the resulting sixteen supercharges. The ten-dimensional gauge multiplet gives the ordinary adjoint vector multiplet. Extra vector multiplets from the supergravity reduction are color singlets. At a three-against-three pole any singlet state multiplies two invariant tensors on three adjoints, hence two length-three traces ($`SO(32)`$ has just the alternating cubic tensor). This contributes neither to a length-four times length-two trace nor to three length-two traces. At a two-against-four pole a singlet must be paired with the two-leg delta, and adjoint exchange requires adjacency in a trace by the commutator. In particular the excluded 36 pole remains absent for the safe structures in that proof. Internal momentum vanishes in the extra directions. These observations check the exchange content needed in the regular-remainder argument, including the extra reduced modes. On the slice the internal rotations give the usual R action. We impose the scalar contact restriction separately.

Consequently, with $S=F^{ST}$ and $D=F^{DT}$, the mixed identity is

$$
(a+b)D(s,a+b)S(a,b)=(s+a)D(s,a)S(s+a,b)+(s+b)D(s,b)S(s+b,a).
$$

The triple identity and the all-order solution in #521 give near zero

$$
S=-g^2 W/(st),\qquad D=-\kappa^2 W/[s(1+cs)],\qquad
W=\exp(f(s)+f(t)-f(s+t))
$$

for odd $f$, up to its irrelevant linear term. These are necessary conditions. The following steps eliminate the infinite freedom without assuming a string spectrum.

## 2. A forward derivative counts the masses

Define $`G(s)=\partial_t W(s,0)`$. From the germ and meromorphic continuation,

$$
W(s,0)=1,\qquad G(-s)=G(s),\qquad
\partial_s\log W(s,t)=G(s+t)-G(s). \tag{1}
$$

Indeed $`G(s)=f'(0)-f'(s)`$ locally. The analogous formula holds with $s,t$ exchanged. In particular one never needs a global logarithm of $W$.

At generic fixed $t$, the logarithmic derivative in (1) has simple poles with integer residues. $G$ can have poles only at positive or negative particle masses squared, by its definition on $t=0$ and regularity at the origin. For a positive pole $a$ of $G$, the divisor $s=a$ has order $`-\operatorname{Res}_a G`$ in $W$ and $s=-a$ has the opposite order by evenness. Negative fixed-channel poles of $W$ are forbidden at generic transfer. Thus $`\operatorname{Res}_a G=1`$ by simplicity, and conversely every massive $`s`$-pole of $W$ gives such a pole of $G$. At negative partners the residue is $-1$. If there were no such masses, $W$ would be entire at fixed small negative transfer and tend to zero by the single-trace bound. The maximum principle would contradict $`W(0,t)=1`$.

The constant $c$ cannot be negative. Otherwise $`a=-1/c>0`$ gives a double pole in $D$ if it is a $W$ mass. If it is not, it gives a pure singlet pole with **negative** forward absorptive weight, since $`\operatorname{Res}_{s=a}D=+\kappa^2W(a,t)`$ and $`W(a,0)=1`$. We use the sign in which the absorptive weight is minus the ordinary residue. Both alternatives are excluded. Thus the first massive level is a $W$ mass. Set it to one.

## 3. The first level fixes the entire tower

Let $`R(t)=\operatorname{Res}_{s=1} W(s,t)`$. It is a polynomial by finite spin in the independent $`D(s,t)`$ coefficient, since $1+c\ne0$. By (1)

$$
R'(t)/R(t)=G(1+t)-G(t). \tag{2}
$$

At $0,-1$ the right hand side has residue one. There are no other possible zeros off the real axis or in $`(-1,0)`$.

For $`t>0`$ take a definite elastic color state with the two colors rotations in disjoint coordinate planes. All single traces vanish, and only the forward-pair double trace survives, with absorptive residue proportional to

$$
\frac{R(t)}{t(1+ct)} .
$$

Use the ordering in which $t$ is the forward transfer. This polynomial is strictly positive for $`t>0`$. Its partial-wave expansion is a finite positive combination of normalized ten-dimensional Gegenbauer polynomials at $`1+2t>1`$, and its value at zero is nonzero by (2). Each such Gegenbauer polynomial is positive there, for example by the location of its zeros. Thus $R$ has no positive zero. The symmetry $`R(t)=R(-1-t)`$ excludes all real zeros below $-1$ too. Finally $`R'(0)=\operatorname{Res}_1 G=1`$, so

$$
R(t)=t(1+t).
$$

The same disjoint-color residue must be polynomial, forcing $c=0$ or $1$. In particular merely moving the candidate shifted pole to a higher mass fails this test.

Set $`W_*(s,t)=\prod_{v=s,t,u}\Gamma(1-v)/\Gamma(1+v)`$ and $`G_*=\partial_t W_*(s,0)`$. Gamma recurrence gives the same first residue, and (1) holds for $`W_*`$ by its odd logarithm. Equation (2) says that $`H=G-G_*`$ is one-periodic. It is entire, since its only possible poles are real, it is regular at zero and there is no mass in $`(0,1)`$. This already forces precisely the integer mass sequence.

At fixed sufficiently small negative $t$, $`Q=W/W_*`$ satisfies $`\partial_s Q=(H(s+t)-H(s))Q`$. It is entire and nowhere zero, with $`Q(0,t)=1`$. It is one-periodic since the integral of the coefficient over a unit interval vanishes by periodicity and contour translation. In a vertical period strip $`W_*`$ has magnitude comparable to $`|\operatorname{Im}s|^{2t}`$ at either imaginary end by the gamma-ratio asymptotics. The strict fixed-transfer bound on $`s S(s,t)`$ bounds $W$ there (equivalently use the usual uniform Regge estimate away from the real poles). Hence $Q$ grows at most polynomially at both ends. A one-periodic entire function with this growth is constant, by shifting its Fourier coefficient contours to the two ends. This proves $`W=W_*`$, first in a transfer interval and then meromorphically. An invisible periodic modification is thus excluded.

## 4. Ten-dimensional positivity and the residual coupling

Measure the coupling by $`r=g^2/(\kappa^2 m_1^2)`$, where $`m_1^2`$ is the first pole. Continue in units $`m_1^2=1`$. Put $`w=-t=(1-x)/2`$ at that pole. Divide the absorptive weight by $\kappa^2$. The single-trace weights in the adjacent pairs $`(s,t),(s,u),(t,u)`$ are $`r(1-w),rw,-r`$. The crossed double traces sum to

$$
B_c=\frac{1-w}{1-cw}+\frac{w}{1-c(1-w)},\qquad B_0=1,\quad B_1=2 ,
$$

where endpoint cancellations are understood. The direct double trace has weight $`-w(1-w)/(1+c)`$. Thus (3.8)–(3.9) of the ten-dimensional paper give

$$
R_3=B_c-r/2,\qquad R_4=B_c+r,\qquad
R_1=B_c+15r-\frac{496}{1+c}w(1-w).
$$

These are color-channel weights, distinct from the scalar $`R(t)`$ in §3. In ten dimensions the angular average of $x^2$ is $1/9$, so the spin-zero average of $`w(1-w)`$ is $2/9$. For $c=0$, positivity in $R=3$ forces $r\le2$, incompatible with $`1+15r-496(2/9)\ge0`$. Therefore $c=1$. In particular the small-rank zero-shift alternative cannot survive here.

Already $`R_4>0`$ and the nonzero spin-two coefficient in $`R_1`$ require distinct finite-mass color supports. The $R=3$, $4$ or $6$ only extremizers (3.41) cannot be completed this way. Positive convex mixtures confined to those three representations still lack the singlet. A single reduced spin at each level is impossible too. Spectral weight sent to infinite mass does not change a first-level residue.

The final optional absence condition reads $2-r/2=0$, hence $r=4$. This agrees with (3.16)–(3.17) and $`m_1^2=4/\alpha'`$ in the ten-dimensional conventions. The heterotic tree supplies sufficiency. Its sphere current-algebra amplitudes factorize, and for the internal gauge polarizations the supersymmetric side contracts free internal fields by metrics at zero internal momenta, giving the required scalar reflection. Its first residue above satisfies the extra absence condition.

**Boundary of the conclusion.** Without the last condition the proof determines both functions up to the coupling ratio, with $r\le4$ and $2+15r\ge496/9$ necessary. It does not assert existence for every ratio, determine amplitudes involving only external gravitons, or settle what happens with arbitrary reflection-violating six-point contacts. The single-trajectory families in the gravity-only analysis and the single-color gluon extrema are logically different observables.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
