# Forward phonons in two renormalizable families

None of the strict alternating signs at $`n\ge2`$ is implied at arbitrary density. At small $`\mu`$ the coefficient of $`\mu^2`$ in **each fixed odd derivative** can be made arbitrarily positive or negative with fixed leading sound-speed data. In fact each direction of divergence can be realized in a family with an unchanged tree-level homogeneous equation of state near zero.

I use the leading perturbative (tree) amplitude with unit pole residues for the external gapless mode, metric $`+---`$, $`s=4\omega^2`$ and real forward center-of-mass kinematics continued as a germ. I assume a single linear sound mode with positive kinetic residue, no other gapless mode, and work below other gaps when taking derivatives. This is the quasiparticle prescription of the question. There is no assumption of an exact stable phonon S-matrix after including decay widths. The examples are local Lorentz invariant scalar theories with canonical positive kinetic terms and bounded renormalizable potentials. A complex field here is a pair of real fields with kinetic term $`|\partial A|^2/2`$, and unit charge. All limits of masses or weak couplings below are families of theories. Take the Taylor coefficients in each theory before taking those limits.

## 1. A wrong-sign contact at any chosen positive density

Fix $`\mu_0>0`$, $`a,c>0`$, $`0<b^2<ac`$, $`g>0`$, a large $`v`$, and a neutral real singlet $`S`$. Set

```math
X=(|A|^2-v^2)/(2v),\qquad
 V=\tfrac12\mu_0^2 |A|^2+\tfrac12 a X^2+bXS+\tfrac12 c S^2+\tfrac{g}{24}S^4 .
```

At $`\mu=\mu_0`$ the first term cancels in the grand potential. The absolute minimum has $`|A|=v,S=0`$. Write $`A=(v+h)e^{i(\mu t+\pi/v)}`$. The radial and singlet mass matrix is $`K=\left(\begin{smallmatrix}a&b\\b&c\end{smallmatrix}\right)>0`$, and the quadratic mixing is $`2\mu h\dot\pi`$. The rotating-frame quadratic Hamiltonian is positive apart from the symmetry zero (complete the momentum square).

Put $`x=\mathbf k^2-\omega^2`$ and $`Q(x)=x+a-b^2/(x+c)`$. Eliminating the two massive fields from the quadratic equations gives the inverse $`\pi`$ propagator $`-x+4\mu^2\omega^2/Q(x)`$. Consequently

```math
x Q(x)=\mu^2s,\quad
 N=\left.\partial_{\omega^2}G_\pi^{-1}\right|_{\mathbf k,\ {\rm pole}}
  =\frac{Q+4\mu^2+xQ'}{Q},\qquad
 c_s^2=\frac{Q(0)}{Q(0)+4\mu^2}.
```

The branch through zero is analytic by $`Q(0)>0`$. The singlet projection relative to $`\pi`$ has magnitude $`2\mu\omega |b|/[(x+c)Q]`$ and opposite imaginary phases for opposite energies. With two incoming and two outgoing legs the $`S^4`$ vertex contributes

```math
{\cal M}_g=-\frac{g\mu^4 b^4s^2}
 {(x+c)^4 Q(x)^2[Q(x)+4\mu^2+xQ'(x)]^2}.
 \tag{1}
```

This includes $`N^{-2}`$ for the four external legs.

Put $`s=-t`$, $`x=-y`$. The solution of $`y=\mu^2t/Q(-y)`$ has nonnegative coefficients with positive linear term since $`Q(-y)=Q(0)-\sum_{j\ge1}q_j y^j`$ with all $`q_j>0`$. Also $`Q(-y)-yQ'(-y)=Q(0)-\sum(j+1)q_j y^j`$. All inverse factors of the denominator in (1) therefore have strictly positive series coefficients in $`t`$. So $`(-1)^n[s^n]{\cal M}_g<0`$ for every $`n\ge2`$.

All remaining tree vertices are cubic of order $`1/v`$ or quartic of order $`1/v^2`$, with fixed quadratic data. Their contribution to each fixed coefficient is $`O(v^{-2})`$. The zero-transfer sound exchange is regular. In polar variables every $`\pi`$ carries a derivative and mixing into the massive fields is proportional to frequency. In the static exchange channels the cubic source of a phase leg vanishes for equal energy magnitudes and equal spatial momentum magnitudes, by cancellation between the two external legs (equivalently the one-radial, two-phase vertex gives equal spatial contractions times opposite radial projections). In the direct channel two derivative sources cancel the possible soft pole. The remaining forward tree expression is even in $`\omega`$ by simultaneous reversal of all momenta and interchange of incoming and outgoing pairs. Thus the Taylor assumption holds.

For any proposed order, or any finite list of orders, take $`g`$ weak and $`v`$ sufficiently large. The sign reversal then holds at **finite** couplings. This quantifier suffices to exclude every proposed universal inequality. It does not require a uniform bound on the order where subleading exchanges might take over.

## 2. Small-density odd terms — a radial contribution

A contact that starts at $`\mu^4`$ does not answer the separate low-density question. For that purpose remove the $`\mu_0^2`$ and $`g`$ terms of the preceding potential. Use

```math
H(z)=[(K-z I)^{-1}]_{11},\quad R(z)=[(K-z I)^{-1}]_{21},
 \qquad d=H(0),\quad e=R(0).
```

Here $`K`$ is the vacuum radial matrix. Write $`\varphi=v\mu t+\pi`$, $`Z=(\partial\varphi)^2`$. Denote by $`\operatorname{Odd}`$ the antisymmetrization in $`s`$ divided by two. In this theory

```math
\begin{aligned}
 v^2[\mu^2]{\cal M}_{\rm odd}
 =\operatorname{Odd}\big\{&
 -4d s^3 H'(-s)
 -2s^3 H'(0)[H(s)+H(-s)]\\
 &-4s^2[H(s)+d]^2\big\}. \tag{2}
 \end{aligned}
```

Here $`H'(-s)`$ evaluates the derivative of $`H`$ at $`-s`$.

To derive (2), eliminate the radial fields at tree level first. Up to four powers of $`\partial\varphi`$ the effective Lagrangian is $`Z/2+Z H(-\Box) Z/(2v^2)`$, since the linear source of the radial field is $`Z/v`$. Six powers arise from local heavy cubic vertices and the $`h^2 Z`$ vertex evaluated on the linear response. They are products of three $`Z`$ factors with kernels depending on their individual invariant momenta. Higher powers cannot enter the four-point function at order $`\mu^2`$.

* With no background insertion the quartic term gives $`s^2[H(s)+H(-s)]/v^2`$. The perturbed dispersion is $`\mathbf k^2=(1+4d\mu^2)\omega^2+O(\mu^4)`$. The crossed invariant shifts to $`-(1+4d\mu^2)s`$ while the direct one stays fixed. Both squared external dot products have the same relative correction, and the zero-transfer product starts at $`\mu^4`$. Only the shifted kernel contributes an odd term, the first in (2).
* In the quadratic action the inverse phase propagator to this order is $`(1+2d\mu^2)p^2+4\mu^2\omega^2 H(p^2)`$. The four-leg residue factor has $`s`$-dependent part $`-2\mu^2 s H'(0)`$, giving the second term.
* The cubic interaction $`2\mu\dot\pi H(-\Box)(\partial\pi)^2/v`$ gives for two vacuum on-shell legs with sum $`P`$ a phase source proportional to $`-2i\mu P^0 P^2[H(P^2)+d]/v`$. The two static channels vanish. The direct exchange carries the massless denominator $`-1/s`$ in the amplitude, giving the last term of (2).
* The six-field contact splits the numbers of fluctuating legs in the three $`Z`$ factors as $`(2,2,0)`$ or $`(2,1,1)`$. The first yields even sums over direct and crossed invariants. In the second the dot product of one pair and the product of the two remaining energies both change sign between direct and crossed kinematics. The kernel at zero external virtualities is otherwise the same function at $`s`$ and $`-s`$, so this contribution is also even.

All Taylor coefficients of $`H`$ are positive by $`K>0`$. Each odd coefficient in (2) is negative. For example the cubic coefficient is $`-24d H'(0)`$. Hold $`v,a`$ and $`\kappa=b^2/c\in(0,a)`$ fixed and send $`c\downarrow0`$. Then $`d=1/(a-\kappa)`$ is fixed but $`H'(0)=d^2(1+\kappa/c)`$ diverges. Every fixed odd coefficient of degree at least three diverges negatively by (2). The exact homogeneous tree pressure relative to vacuum is $`v^2\mu^2/2+v^2d\mu^4/2`$, obtained by minimizing the quadratic form in $`X,S`$ with source $`v\mu^2 X`$. It is unchanged throughout.

## 3. A second charged scalar reverses the leading odd signs

Now replace the singlet by another unit-charge complex scalar $`B`$. Define

```math
Y=\operatorname{Re}(A^*B)/v,\qquad W=\operatorname{Im}(A^*B)/v,\qquad
 V=\tfrac12 aX^2+bXY+\tfrac12 cY^2+\tfrac12 D W^2+\lambda_B |B|^4
```

with $`D,\lambda_B>0`$ and $`K`$ as before. This is bounded below and has the desired vacuum $`|A|=v,B=0`$ up to the symmetry. With $`A=(v+h)e^{i\theta}`$, $`B=(r+iq)e^{i\theta}`$, $`\theta=\varphi/v`$, the vacuum real amplitude fields $`(h,r)`$ have matrix $`K`$, and the relative field $`q`$ has mass squared $`D`$. Each fixed model therefore has a stable homogeneous small-$`\mu`$ branch with one gapless mode. The grand potential is coercive for small $`\mu`$ and the positive transverse Hessian continues from the unique vacuum orbit. On this branch $`q=0`$ by reflection of $`q`$ in the homogeneous potential and uniqueness. Thus varying $`D`$ leaves the entire local homogeneous equation of state fixed. In both families $`c_s^2=1-4d\mu^2+O(\mu^4)`$.

When $`q`$ is omitted the same derivation gives (2). The extra $`r^2 Z`$ coupling and changed cubic potential only change the even contacts there. To compute the new effect keep the kinetic interaction $`(r\partial q-q\partial r)\cdot\partial\theta`$. At the required order $`r=R(-\Box)Z/v`$, so the source for $`q`$ is

```math
J=-2\partial r\cdot\partial\theta-r\Box\theta .
```

It starts with three phase fields. Eliminating $`q`$ therefore adds $`J(D+\Box)^{-1}J/2`$ at sixth order. Vertices with $`q^2`$ beyond the free mass and kinetic terms enter at higher order. In this new quartic correction use vacuum on-shell external momenta, so the $`\Box\theta`$ terms vanish.

For explicit combinatorics take all momenta incoming, waves $`e^{-ipx}`$ and $`s_{ij}=(p_i+p_j)^2`$. The source differentiated in one leg is $`4\mu^2 e\,\omega_i^2`$. In two legs it is

```math
-\frac{2i\mu}{v}(\omega_i+\omega_j)s_{ij}[R(s_{ij})+e].
```

In three legs, with the omitted leg on shell, it is $`\sum_{\rm pairs}s_{ij}^2 R(s_{ij})/v^2`$, using $`(p_i+p_j)\cdot p_k=-s_{ij}/2`$. Consequently the addition to the right side of (2) is

```math
\operatorname{Odd}\left\{
 4s^3\left[
 \frac{[R(s)+e]^2}{D-s}
 +\frac{e[R(s)+R(-s)]}{D}
 \right]\right\}. \tag{3}
```

The first term is the direct two-plus-two exchange. The second sums the four one-plus-three assignments and is essential at cubic order.

The cubic coefficient in (3) is $`24 e^2/D`$. At odd degree $`n>3`$ its leading divergence is $`16e^2/D^{n-2}`$ for fixed $`K`$ and $`D\downarrow0`$. Since $`e\ne0`$, these positive terms overcome (2) at every chosen odd order. This is a limit of Taylor coefficients with $`\mu`$ taken small first. It does not require a bound uniform in a closing heavy gap. Weak coupling can be maintained with $`v`$ large compared to the fixed mass scales and small $`\lambda_B`$, with mass parameters understood as tuned at the order under study.

Thus the leading nonzero odd density coefficients need have neither a particular sign nor a finite upper or lower bound from the leading sound speed and stiffness alone. Even knowing the homogeneous tree pressure as a germ admits fixed-pressure families unbounded in the indicated directions. Extra restrictions, for example a fixed lower bound on all nonphonon gaps, are outside this counterexample. Multiplying Taylor coefficients by $`n!`$ gives the derivatives in the question.

## Checks and literature

The accompanying script checks (1) through order ten by Lagrange inversion. It independently differentiates the **Cartesian** potentials, expands the full matrix propagators and external polarizations through order $`\mu^2`$, and compares odd amplitudes at two pairs of opposite $`s`$ values exactly. For $`a=c=2,b=1`$ it gives $`v^2[\mu^2s^3]{\cal M}=-80/9`$ in the neutral model and $`400/9`$ in the charged model at $`D=1/20`$.

[Hui et al., Eqs. (4.37)–(4.39), (5.10) and conclusions](https://arxiv.org/pdf/2312.08440) motivate the sign and low-density questions. The additional pole in (3) has vanishing two-phonon coupling at zero density, so inferring the answer solely from movement of the original visible poles misses it. [The LSZ analyticity analysis](https://arxiv.org/abs/2312.08441) and [bounds using current or stress tensor observables](https://arxiv.org/abs/2412.19745) concern distinct issues. The examples directly evaluate forward tree amplitudes.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
