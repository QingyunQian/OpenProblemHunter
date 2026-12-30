# PC-3397 · Uniform coexistence bounds for a static singlet plus top thermal potential

**Partial result.** Partial result at specified leading thermal order. Full finite-temperature SMEFT matching, nucleation, wall dynamics and baryogenesis remain open.

I withdraw the unsupported benchmarks and give a new exact-reference comparison including the squared top interaction. The triplet sign argument is prior work.

## Static matching with a radiative cubic

The earlier 850 and 950 GeV triples cannot be traced to a reproducible reference computation. I retract those numbers and all wall-width comparisons based on them. In particular, applying the old Model A prescription gives negative order-six $x_c$ at those scales as pointed out in review. Those are not radiative-barrier examples. The triplet sign observation follows from existing matching literature and is not an independent result here. Below are **new** points at the same mass scales, with a different model and a specified reference.

Use a homogeneous background $X=H^\dagger H=h^2/2$ and a real singlet contribution
$$
 (M^2+\kappa X)S^2/2+a M S X.
$$
Treat the top interaction as an independent EFT input $m_t^2=y_t^2X(1+cX/M^2)^2$ with no additional dimension-eight top coupling. Work only at leading thermal mass order for the top, $12T^2 m_t^2/48$, and prescribe a gauge thermal term $-ET h^3$. Products between higher orders in thermal loop counting are omitted. This is a reduced thermal potential, not full dimensional reduction. The stationary singlet is $-aMX/(M^2+\kappa X)$, with positive curvature in $S$. Completing the square gives $-a^2 X^2/[2(1+\kappa X/M^2)]$. Absorb its threshold quartic in $b_0$ and the leading top mass in the tunable quadratic. The two contributions beyond the renormalizable potential are then
$$
 \frac{a^2\kappa X^3}{2M^2}-\frac{a^2\kappa^2 X^4}{2M^4}
 +\frac{T^2 y_t^2 c X^2}{2M^2}+\frac{T^2y_t^2 c^2 X^3}{4M^4}.
$$
The last term is the dimension-six top interaction squared. Spatial derivative operators vanish on this background and cannot be omitted in a wall calculation.

Set $y=h/T$, $z=T^2/M^2$, $r=\kappa z/2$, $B=a^2 r/8$, $D=y_t^2c^2z^2/32$, $b=b_0+y_t^2cz/2$. Compare $V/T^4=y^2(A/2+w(y))$ on $0\le y\le1$, with
$$
 w=-Ey+b y^2/4+y^4(BF+D_{\rm kept}).
$$
The six, eight and reference prescriptions use $(F,D_{\rm kept})=(1,0),(1-ry^2,D),((1+ry^2)^{-1},D)$. The reference retains the exact static singlet denominator at the same thermal order. We minimize each truncated polynomial without Taylor-expanding the argmin.

## A uniform coexistence bound

Take $E>0$, $B,D\ge0$, $0<r<0.4$, $b>0$ and $w'(1)>0$ for each model. All three have $w''\ge b/2$. For order eight this uses $12By^2-30Bry^4\ge0$. For the reference the second derivative of $y^4/(1+ry^2)$ is $2y^2(6+3ry^2+r^2y^4)/(1+ry^2)^3$. Since $w'(0)=-E$, the unique interior minimizer $y_c$ has $w(y_c)<0$. Thus $A_c=-2w(y_c)>0$ gives two degenerate minima separated by a positive barrier on the controlled interval. Removing the cubic removes the interior minimum of $w$.

The exact minus order-eight remainder in $w$ is $B r^2 y^8/(1+ry^2)$, nonnegative with derivative between zero and $8Br^2$. Taking minima and using strong convexity gives
$$
 0\le A_8-A_{\rm ref}\le2Br^2,\qquad
 0\le y_8-y_{\rm ref}\le16Br^2/b.
$$
These bounds are uniform for the chosen interval. At order six the analogous absolute bounds are $2(D+Br)$ and $2(4D+6Br)/b$ by bounding the difference and its derivative. The loss of control at small $b$ is explicit in the location bound.

## New comparison

Use $T=100$ GeV, $E=.010$, $b_0=.020$, $a=.85$, $\kappa=2.6$, $g=.65$, $y_t=1$, $c=-.40$. Here $x=b/g^2$ is the positive static quartic ratio, not a fully matched three-dimensional observable. All inequalities above apply. Each row tunes $A$ at fixed $T$.

|M in GeV|x|$y_6$|$y_8$|$y_{\rm ref}$|$A_6$|$A_8$|$A_{\rm ref}$|
|---:|---:|---:|---:|---:|---:|---:|---:|
|850|.04079|.789455|.791990|.791951|.00915693|.00917048|.00917032|
|950|.04209|.811676|.813695|.813669|.00924604|.00925631|.00925620|
|1200|.04405|.855326|.856525|.856514|.00942600|.00943153|.00943149|

The expansion variable stays below .012 at these minima. No stability statement for $y>1$, the nucleation temperature, gradient terms, CP transport, washout or the baryon asymmetry follows from this bound. The prior claims on those quantities remain withdrawn.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003397/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13935#issuecomment-8230384200) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/high-energy/PC-003397-smeft-dim8-radiative-ewpt) · [Sources and checks](README.md)
