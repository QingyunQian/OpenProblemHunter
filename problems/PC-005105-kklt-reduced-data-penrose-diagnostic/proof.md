# PC-5105 · A one-path construction of unbounded Penrose ratios in a two-instanton KKLT family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5105) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11055#issuecomment-8174139733) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/56ee21f0ff2a1068b89b0192130d10e355e9342a/problems/PC-005105-kklt-reduced-data-penrose-diagnostic)

## What the construction adds

Take four-dimensional Einstein gravity with scalars, standard AdS falloff and the normalization of [Engelhardt and Nally (EN), Eqs. 3.22–3.31](https://arxiv.org/abs/2611.21722). EN already found violations on their $A=146,\ \sigma_*=0.98$ slice. I give a sufficient condition along a **single field-space path**, then check it on a continuous family off that slice. It produces smooth time-symmetric data at **any prescribed horizon radius**, with any prescribed positive mass below the Schwarzschild–AdS value. In particular the area ratio is unbounded at fixed horizon. The proof uses the constraint directly and does not assume a converse to the weak-superpotential theorem.

## 1. An upper bound on the potential that constructs data

Let $s$ be arc length along a smooth field-space curve, with an AdS vacuum at $s=a$, $V(a)=-3/L^2$. Assume a strict local minimum along the curve there. Only the potential along the curve enters below. Suppose on $[a,c]$ there is a smooth function $H>0$ with $H'>0$ satisfying

$$
 V(s)\le 2H'(s)^2-3H(s)^2,\qquad
 D=H(a)^2-L^{-2}>0,\qquad H(c)^2+V(c)/3<D .
$$

This is an upper comparison on one interval. In particular $V(c)<V(a)$. Primes here are arc-length derivatives.

**Construction.** Fix $h>0$. Set the extrinsic curvature and scalar momenta to zero. Use the metric $dr^2/F+r^2d\Omega^2$ with $F=1+r^2/L^2-\mu/r$. Write $t=\log(r/h)$, $Y=F/r^2$ and $v=\dot s$. The momentum constraint holds identically. From $\partial_r\mu=r^2(V+3/L^2)+v^2 F/2$ the remaining constraint is
$$
 \dot Y+(3+v^2/2)Y=r^{-2}-V,\qquad Y(0)=0 .
$$
Only the field configuration on the initial slice is being specified. No assumption about the evolution staying on that curve is required.

Choose $\max(0,H(c)^2+V(c)/3)<\epsilon<D$. On $h\le r\le r_p$ set $s=c$. Then
$$
 Y=r^{-2}(1-h/r)-\tfrac13 V(c)[1-(h/r)^3].
$$
This is positive outside the simple horizon. Choose $r_p$ so large that $Y(r_p)>H(c)^2-\epsilon$ and $r_p^{-2}<D-\epsilon$. Next follow the ODE $v=-2H'/H$ from $c$ down to $a$, for the finite time $\int_a^c H/(2H')\,ds$. On this segment
$$
 \frac{d}{dt}(Y-H^2)+(3+v^2/2)(Y-H^2)
   =r^{-2}+2H'^2-3H^2-V\ \ge 0 .
$$
Thus $Y>H^2-\epsilon\ge L^{-2}+D-\epsilon$ everywhere along it. At the end point $r_e$,
$$
 \mu(r_e)/r_e^3=r_e^{-2}+L^{-2}-Y(r_e)<0.
$$
Set $s=a$ beyond $r_e$. There $\mu$ is constant and $F>0$.

The two bends in $s(t)$ can be smoothed by convolution with a nonnegative compactly supported mollifier after constant extension. This preserves the range and the constant tails away from the bends. On compact intervals it gives uniform convergence of $s$ and $L^2$ convergence of its velocity, hence $L^1$ convergence of the coefficients in the linear equation. Its integrating factor gives uniform convergence of $Y$ there. The strict positivity margin on a fixed compact interval containing both bends and the strictly negative final mass survive. The near-horizon segment is unchanged. Reflection in proper distance gives a smooth throat. The spheres outside have mean curvature $2\sqrt{F}/r>0$, excluding even a nonspherical compact exterior minimal surface by contact at its maximum radius.

**Positive mass, fixed horizon.** In the vacuum tail add a bump $s=a+\alpha f(r/R)$ with $0\le f\le1$ smooth, nonzero and supported in $(1,2)$, $R$ beyond the preceding transition, $0\le\alpha\le\alpha_0$. Choose $\alpha_0$ small enough that $V<0$ and $V\ge V(a)$ on this interval, strictly above $V(a)$ away from $a$. The source in the $Y$ equation is positive so there is no new horizon. At $\alpha=\alpha_0$ the mass gain is bounded below by
$$
 R^3\int_1^2 x^2[V(a+\alpha_0 f(x))-V(a)]\,dx .
$$
This positive coefficient is independent of $R$. Choose $R$ large, then use continuity in $\alpha$ to hit any desired $0<M<h+h^3/L^2$. The scalar takes its vacuum value outside compact support. As $M\downarrow0$, the Schwarzschild–AdS radius defined by $r_S+r_S^3/L^2=M$ tends to zero while $h$ is fixed.

## 2. Application to the earlier path proposition

Suppose along $[0,b]$ one has $V=2P'^2-3P^2+ZU$, $P>0$, $P'(0)=P'(b)=0$, $P'>0$ inside, $Z,U>0$, $(U/P)'\le0$ and $H^2=P^2-ZU/3>0$. Take the positive root. If a shifted AdS vacuum $0<a<b$ is a strict minimum on the curve then
$$
 H(H'-P')=\frac{ZU P'}{3(P+H)}-\frac{ZU'}6
 \ge\frac{ZU P'(P-H)}{6P(P+H)}>0
$$
in the interior. Hence $V\le2H'^2-3H^2$. The gap $D=2P'(a)^2/3$ is positive. The terminal defect $H(c)^2+V(c)/3=2P'(c)^2/3$ tends to zero as $c\uparrow b$. Taking $c<b$ close enough proves all of Section 1, without dividing by a derivative at $b$. The endpoint $b$ need not be a vacuum after uplift.

For completeness this also verifies the earlier obstruction. Any absolutely continuous weak branch $Q(a)=1/L$ with $2Q'^2\le V+3Q^2$ satisfies $|Q'|\le P'$ while $|Q|<H$. Integrating prevents a first contact and leaves $H-|Q|\ge H(a)-1/L>0$. Then $V+3Q^2=2P'^2-3(H^2-Q^2)$ is strictly negative near $b$, a contradiction. Section 1 goes further by constructing initial data.

## 3. An interval of explicit two-instanton KKLT vacua

Use EN Eqs. 3.2–3.4, 4.6, 4.11 and 4.15, with $\rho=u+i\sigma$, $k=2\pi$,
$$
 K=-3\log(2\sigma),\quad
 W=W_0+e^{ik\rho}-Ae^{2ik\rho},\quad
 V=V_F+Z/\sigma^2,\quad
 d\ell^2=3(du^2+d\sigma^2)/(2\sigma^2).
$$
The real metric includes the factor two converting the complex kinetic term to the real convention. The following prescriptions fix a **one-parameter family**. They do not vary $A$ at fixed $W_0$ or fixed $Z$.

* Take any $147\le A\le160$. Put $d=0.98$, $\alpha=0.985$, $T=e^{-k\sigma}$ and $T_d=e^{-kd}$.
* Set $W_0=-[T_d(2kd+3)-AT_d^2(4kd+3)]/3$ as in EN Eq. 4.16. Write $w=W_0+T-AT^2$, $p=\partial_\sigma w$, $q=\partial_\sigma^2 w$, $j=\partial_\sigma^3 w$ on $u=0$.
* Set $Z=\alpha^3\,\partial_\sigma V_F(\alpha,0)/2$, writing the arguments in the order $(\sigma,u)$. The shifted vacuum is at $(\alpha,0)$. The unshifted supersymmetric point is $(d,0)$.

On this ray $s=\sqrt{3/2}\log(\sigma/d)$, $a=s(\alpha)$, $U=\sigma^{-2}$ and
$$
 P=-w/(2\sigma)^{3/2},\quad N=-\sigma p+3w/2,\quad
 P'=\sqrt{2/3}\,N/(2\sigma)^{3/2},\quad
 V_F=p^2/(6\sigma)-wp/(2\sigma^2)=2P'^2-3P^2 .
$$
The axion reflection leaves the potential invariant, so $V_u=V_{\sigma u}=0$ on the ray. The choice of $Z$ kills $V_\sigma$ at $\alpha$. For checking the diagonal Hessian the relevant derivatives of $V_F$ are
$$
 \partial_\sigma V_F=-\frac{N(\sigma q-2p)}{3\sigma^3},\qquad
 \partial_{uu}V_F=\frac{q^2-pj}{3\sigma}-\frac{pq-wj}{2\sigma^2},
$$
$$
 \partial_{\sigma\sigma}V_F=\frac{q^2+pj}{3\sigma}
 -\frac{13pq+3wj}{6\sigma^2}+\frac{7p^2+6wq}{3\sigma^3}
 -\frac{3wp}{\sigma^4}.
$$
For the axion derivative use $\partial_u w=-i\partial_\sigma w$ and the complex expression $|p|^2/(6\sigma)-\Re(\bar w p)/(2\sigma^2)$. Add $6Z/\alpha^4$ to the radial Hessian and multiply each diagonal entry by $2\alpha^2 L^2/3$ to obtain $m^2L^2$. The positive mass tests below ensure a true local minimum. $N(\alpha)>0$ and the uplift is positive.

**Whole-path signs.** One has $1-2AT_d>0$ and $w(d)<0$, hence $w$ decreases and stays negative. Also $N(d)=0$ exactly. Its derivative is
$$
 \partial_\sigma N=kT[-1/2-k\sigma+AT(1+4k\sigma)].
$$
The bracket starts positive and decreases strictly because its derivative is $k[-1+AT(3-4k\sigma)]<0$. With $N(0.99)>0>N(1.09)$ there is exactly one further zero $\beta$ and $N>0$ between $d$ and $\beta$. Thus $P$ increases up to $b=s(\beta)$. Since $U$ decreases and $H^2(d)$ (in the $\sigma$ coordinate) is positive, Section 2 applies throughout. In particular $V(b)<V(a)$, so none of these vacua is a global minimum.

**Certificate.** [certify.py](certify.py) checks the signs just used and the following simultaneous outward bounds by covering $[147,160]$ with 130 closed intervals of width $1/10$.

| Quantity | Strict lower bound | Strict upper bound |
|---|---:|---:|
| $Z$ | $8.19\,10^{-8}$ | $3.35\,10^{-7}$ |
| $V(a)$ | $-4.22\,10^{-6}$ | $-2.77\,10^{-6}$ |
| $m_\sigma^2L^2$ | 2.98 | 67.08 |
| $m_u^2L^2$ | 30.87 | 138.82 |
| $L^2 H(0)^2$ | 0.992 | 1.007 |
| $L^2 D$ | 0.000255 | 0.000971 |

Here $H(0)$ uses the arc-length coordinate. All inputs are rational except $k$ and the exponential. The code brackets $k$ by Machin's identity with alternating arctangent series. For $0<x<8$ it bounds $\exp x$ by its sum to order 96 and adds at most $98/90$ times its first omitted term before taking reciprocals. Arithmetic rounds out to a grid of step $10^{-44}$. It evaluates $N$ using its affine dependence on $A$, to keep the cancellation from spoiling the signs. No sampling argument is needed for the interval.

For three fully specified runs use $h=L$, $r_p=300L$, $\epsilon=D/2$. The table lists $\sigma_c$ with $c=s(\sigma_c)$, a bracket for the second zero and strict lower bounds on the plateau margin $L^2[Y(r_p)-H(c)^2+\epsilon]$ even after dropping the positive curvature term in the plateau formula.

| $A$ | $\sigma_c$ | $\beta$ | margin above |
|---:|---:|---:|---:|
| 147 | 1.04350 | (1.04360, 1.04363) | 0.000128 |
| 150 | 1.05150 | (1.05158, 1.05160) | 0.000178 |
| 160 | 1.07850 | (1.07863, 1.07867) | 0.000483 |

For example, choose the middle row, smooth both bends sufficiently little and set $M=5L/8$ by the last step of Section 1. Then $r_S=L/2$ and the area ratio is **four**. This specifies data by ordinary quadrature, a smoothing limit with strict slack and a one-dimensional continuous mass adjustment. As a separate check, [integrate.py](integrate.py) uses the complex F-term expression, finite differences and a direct integration in $\sigma$ before smoothing and mass adjustment. It finds $\mu L^2/r_e^3$ about $-0.00219052$ for that row. These floating-point checks are diagnostics.

The three runs and the whole interval statement are for the two-instanton effective model. This model was designed to mimic competition between instantons. No identification of its parameters with quantized fluxes on an explicit Calabi–Yau is assumed.

## 4. A second test and what can be extracted for the actual landscape examples

A single prescribed field profile also supplies a scale-free test in a multifield compactification. Let $\Phi(x)$, $x=r/h\ge1$, be smooth up to $x=1$, with compact vacuum tail or sufficiently rapid standard falloff that the integrals below converge and the asymptotic mass is given by EN Eq. 3.29. Write $J(1)=0$, $J'=x|\Phi'|^2/2$ with the target metric and $U_0=V(\Phi)-V(a)$. Fix the **shape** independently of $h$. Define two scalar functionals
$$
 B_s=e^{-J_\infty}\left(1+\int_1^\infty e^J xJ'\,dx\right)\ge1,\qquad
 A_s=e^{-J_\infty}\left(L^{-2}+\int_1^\infty e^J(x^2 U_0+x^3 J'/L^2)\,dx\right).
$$
The first bound uses $x\ge1$. Changing variables in EN Eq. 3.27 gives exactly
$$
 M(h)=hB_s+h^3A_s.
$$
Thus **$A_s L^2<1$ suffices** for positive-mass violating data. If $A_s\ge0$, take $h$ sufficiently large. If $A_s<0$, approach $\sqrt{-B_s/A_s}$ from below. In either case there is an open interval of $h$ with $0<M(h)<h+h^3/L^2$.

One must take care with possible further roots of $F$. At each $h$ first solve the linear equation formally for all $x\ge1$. In the variable $\log x$ its solution has the form $Y_0(x)+h^{-2}Y_1(x)$ with $Y_1(x)>0$ on $x>1$, by the positive source $x^{-2}$ in the coefficient equation and zero initial value. A multiple interior zero requires $h^{-2}$ to be a critical value of $-Y_0/Y_1$. These values have measure zero by the one-dimensional Sard theorem (on each compact interval the image of the set where the derivative vanishes has arbitrarily small length by covering it with intervals of arbitrarily small derivative). Degeneracy at $x=1$ rules out at most one more scale. Choose a regular scale in the open interval. As $Y\to L^{-2}$, there is a last zero at $x_*\ge1$ with a positive exterior and a simple throat. Use only that exterior and reflect in proper distance. This keeps the mass and gives horizon radius $h x_*\ge h$, which can only strengthen the violation. Negative values of the formal $Y$ in the discarded region play no physical role.

**Consequence for any EN Table 2 witness.** Denote its actual ratio by $\mathcal R>1$, put $q=\mathcal R^{-1/2}$ and take the witness horizon to be $h_0$. At this scale
$$
 A_s L^2=q^3+(q-B_s)L^2/h_0^2<\mathcal R^{-3/2}.
$$
Moreover, for $h>h_0$,
$$
 M(h)/h-q-q^3 h^2/L^2=(B_s-q)(1-h^2/h_0^2)<0 .
$$
This proves that **each** such witness extends to a family with strictly larger ratios at regular scales of positive mass. When $A_s>0$, the lower comparison ratio $(h/r_S)^2$ tends to $(A_sL^2)^{-2/3}>\mathcal R$. For $A_s=0$ it grows without bound. For $A_s<0$ it diverges upon approaching the finite zero of $M$ from below. These are alternatives. The tabulated ratios alone do not imply which one occurs. The argument also works for piecewise smooth profiles with bounded speed and finitely many corners by avoiding zeros at those corners and smoothing with strict slack. The statements comparing to the initial witness use its scale, not an assumption that the horizon stays at $x=1$ after rescaling.

Here are the resulting **conditional** upper bounds on $L^2 A_s$, using the [ten EN Table 2 ratios](https://arxiv.org/pdf/2611.21722) as inputs. Subtract $10^{-6}$ from each printed ratio to allow for last-digit rounding. The bounds assume the reported data obey the indicated falloff and regularity, with actual ratios no smaller than those conservative inputs. This operation propagates the stated precision only. It cannot certify the numerical accuracy of the underlying profiles.

| Vacuum | 4b | 4d | 4f | 4h | 4i |
|---|---:|---:|---:|---:|---:|
| Upper bound | 0.90558 | 0.89820 | 0.84444 | 0.99390 | 0.50746 |

| Vacuum | 4l | 28a | 37a | 37b | 37d |
|---|---:|---:|---:|---:|---:|
| Upper bound | 0.95557 | 0.97042 | 0.99898 | 0.99899 | 0.78750 |

EN established the violations. The extension here concerns attainable ratios by varying scale. It uses the published numbers in reverse and is **not** an independent discovery or recomputation of those flux examples. In particular, it says nothing decisive about an unresolved compactification with only a scan below one.

## Corrections to earlier claims

The [previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/56ee21f0ff2a1068b89b0192130d10e355e9342a/problems/PC-005105-kklt-reduced-data-penrose-diagnostic/) records the withdrawal of the singular endpoint expansion, the earlier general claim about arbitrary local data, the asserted matching of jets for 4i and 4j, region-wide extrapolations from scans, and the use of pairwise depths as global depth estimates. Those withdrawals stand. Neither test above uses them.


## Scope of the conclusion

I prove a sufficient condition on a single field-space curve for positive-mass violations in the time-symmetric spherical sector. The explicit interval is in the two-instanton KKLT effective model. For actual flux examples I derive a conditional dilation result using the ten published witnesses. No new Calabi–Yau flux vacuum is classified.

[Sources and reproduction](README.md)
