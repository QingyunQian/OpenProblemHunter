# PC-14491 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The searches on invariant completion precede the polynomial and endpoint tests, including a vanishing weight. The manuscript input gives estimates (4)–(5) and the variation identity (6) together. There is no separate earlier draft of (6) in these excerpts. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13932) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/9fa18270d34b1740397acb02f66a3485aee0fa79/problems/gravitation/PC-014491-cut-entropy) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T14:55:15Z to 2026-12-29T16:47:47Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

Where a problem lookup is included, only the relevant title row is retained. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · Research assistant message](#event-01)
- [02 · Command and output](#event-02)
- [03 · Web · findInPage](#event-03)
- [04 · Web · findInPage](#event-04)
- [05 · Web · search](#event-05)
- [06 · Web · search](#event-06)
- [07 · Web · findInPage](#event-07)
- [08 · Web · findInPage](#event-08)
- [09 · Web · openPage](#event-09)
- [10 · File input · verify.py](#event-10)
- [11 · Command and output · 16:20:28–16:20:29 UTC](#event-11)
- [12 · File input · proof.md](#event-12)

## Event 01

**Research assistant message**

message

~~~~~text
我会先核对第 30 轮题库和远端连接，优先筛选能直接回答原题、能独立复核、无需额外模型假设的题目。
~~~~~

## Event 02

**Command and output**

command

~~~~~text
python3 who.py […] 14491 […]
~~~~~

output

~~~~~text
14491 gravitation Gauge-invariant second-order dynamical black-hole entropy in gravitational effective field theory ['PC-14491', 'free', 'open', 0, 0, 0, '', []] []
~~~~~

## Event 03

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2611.03970","pattern":"EFT"}
~~~~~

## Event 04

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2212.09777","pattern":"gauge invariant"}
~~~~~

## Event 05

**Web · search**

query

~~~~~text
{"type":"search","query":"\"2611.03970\" second law entropy EFT covariant black hole cuts gauge obstruction effective field theory 2026 HKR","queries":null}
~~~~~

## Event 06

**Web · search**

query

~~~~~text
{"type":"search","query":"site:arxiv.org Hollands Kovacs Reall dynamical black hole entropy gauge invariant IWW s^v entropy lemma boost weight EFT","queries":null}
~~~~~

## Event 07

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2205.15341","pattern":"invariant"}
~~~~~

## Event 08

**Web · findInPage**

query

~~~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2205.15341","pattern":"bounded"}
~~~~~

## Event 09

**Web · openPage**

query

~~~~~text
{"type":"openPage","url":"https://arxiv.org/pdf/2205.15341"}
~~~~~

## Event 10

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Exact regression for the weighted inverse estimate and EFT powers."""
from fractions import Fraction as F
from math import prod
def moment(k,p): # integral x^k (1-x)^p on [0,1]
    return F(prod(range(1,p+1)), prod(range(k+1,k+p+2)))
def ff(j,r):
    return prod(range(j-r+1,j+1)) if j>=r else 0
def gram(deg,p,r=0,trace=False):
    return [[F(0) if min(i,j)<r else ff(i,r)*ff(j,r)*(
              int(i+j==2*r) if trace else moment(i+j-2*r,p))
             for j in range(deg+1)] for i in range(deg+1)]
def positive(A):
    A=[row[:] for row in A]
    for i in range(len(A)):
        assert A[i][i]>0
        for j in range(i+1,len(A)):
            t=F(A[j][i])/A[i][i]
            for k in range(i,len(A)):
                A[j][k]-=t*A[i][k]
for p in [0,2,8,20]:
    A=gram(7,p)
    for r in (0,1,2,3):
        for trace in (False,True):
            B=gram(7,p,r,trace)
            # Check a deliberately loose inverse bound on the entire polynomial space.
            positive([[10**28*x-y for x,y in zip(u,v)] for u,v in zip(A,B)])
print("32 exact polynomial inverse and endpoint bounds, including zero weights at an endpoint")
for M in range(1,21):
    for N in range(2,31):
        beta=F(1,2*(2*M+1))
        J=(N+1)*2*(2*M+1)
        assert 1-beta*(2*M+1)>0 and beta*J>=N
        assert 1+beta*(J-2*M-1)>=N
print("580 derivative and remainder-order pairs checked")
~~~~~

## Event 11

**Command and output · 16:20:28–16:20:29 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify14491.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 16:20:28 UTC 2026
32 exact polynomial inverse and endpoint bounds, including zero weights at an endpoint
580 derivative and remainder-order pairs checked
Tue Dec 29 16:20:29 UTC 2026
~~~~~

## Event 12

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# A quadratic EFT second law for the gauge-invariant completion of IWW

Qingyun Qian

## Result and meaning of the estimate

My answer to [PC-014491](https://openrsi.foundation/openrsi-physics/commons/p/PC-014491/) is affirmative in the EFT sense of the question. Use **the invariant Iyer–Wald–Wall completion of Hollands, Kovács and Reall (HKR), §3.3, Proposition 1**, order by order in the action. Stop there. The further quadratic terms used to obtain an algebraic square in their §4 need not be included in the entropy. The point of this solution is an estimate on the quadratic terms, rather than a new square identity.

Use units of a macroscopic length \(L\), \(\eta=\ell/L\), and let \(N\) be the first omitted power. Normalize away the positive area prefactor \(1/(4G)\). Write \([2]\) for the coefficient of the perturbation amplitude squared with the horizon fixed by the usual identification. For a forward cut deformation with speed \(a(x)\) in affine coordinates the bound is
\[
 [2]\,\delta_a S\ \ge -C_N\eta^N. \tag{1}
\]
There is no first-order production through the working order. This is the accuracy convention of [Davies–Reall, Eq. (14)](https://arxiv.org/pdf/2212.09777). In particular (1) does not require that each separate coefficient in the derivative expansion have positive sign.

The scale assumptions matter. Use the smooth EFT regime, with dimensionless derivative bounds independent of \(\eta\) at each fixed order, as in [HKR](https://arxiv.org/pdf/2205.15341) and [Davies–Reall](https://arxiv.org/pdf/2312.07659). At quadratic order use these bounds for the perturbation jets in the expansion, with the equations satisfied to the working accuracy including their required derivatives. Constants can depend on those bounds, on a smooth compact cut with nondegenerate induced metric and on its deformation, and on the stationary background. Only finitely many derivative bounds are needed for any fixed order. There is no lower bound on perturbation size, no comparison of high derivatives to the **actual** size of the shear, and no frequency support assumption.

Section 3 gives the result directly for the usual HKR comparison of any two strictly ordered smooth cuts, using the same future remainder hypothesis as their second law. Sections 4–5 give a weighted argument for nonnegative speeds even with zeros, specifying future regularity explicitly. A fixed smooth cut or deformation is arbitrary. Uniform statements for families refer to bounded rescaled geometry and derivatives, including the cut data. There is no estimate uniform over cuts bent at arbitrarily short, sub-EFT scales.

## 1. Ingredients used from the horizon identities

Use affine Gaussian null coordinates (GNCs), \(v=0\) at a cut, induced metric \(q\), \(K_{AB}=\partial_v q_{AB}/2\). In particular \(K\) here includes the trace. Let \(\mathcal P\) denote the ideal generated by positive boost weight primitive jets. On the unperturbed horizon these vanish. In standard affine GNCs the scalar and one-form metric coefficients after factoring out the explicit radial powers, and \(q\), have weight zero. The jet weight counts \(v\)-derivatives minus transverse null \(r\)-derivatives. Tangential derivatives preserve weight.

Here are the precise uses of [HKR, Lemmas 3.1, 4.1 and Proposition 1](https://arxiv.org/pdf/2205.15341).
* Their off-shell null equation has, with sign fixed by Raychaudhuri, the on-shell form
\[
 -\partial_v\Theta=K_{AB}K^{AB}+
 \sum_{0<j<N}\eta^j F_j+O(\eta^N),\qquad
 \Theta=\frac{\partial_v(\sqrt q\,s^v)}{\sqrt q}+D_A s^A , \tag{2}
\]
where \(F_j\in\mathcal P^2\), of weight two. Off shell the omitted field-equation term is the corresponding null-null component, transforming tensorially. At Einstein order \(s^v=1,\ s^A=0\). The higher-order current is the IWW current. Proposition 1 permits adding terms in \(\mathcal P^2\) and integrated divergences to make the cut integral fully invariant. Keep the quadratic correction in \(s^v\), changing \(F\) accordingly. A tangential divergence can simply be left out of the computational representative since it changes no integral. A \(v\)-derivative of a positive jet remains in \(\mathcal P\). Thus (2) still has the stated structure.
* Use the resulting local cut integral \(S=\int_C s^v\,dA\). It is invariant under \(v\mapsto v/a(x)\), including the nonconstant transformations of the other GNC jets, and under relabelings of the cut. It needs no preferred extension of a normal frame. It equals Wald on stationary horizons. This is the gauge-invariant completion, not an assumption of invariance of the additional HKR square-completion density.
* By the vacuum jet reduction (Lemma 4.1 and the start of the induction following it), each positive primitive can be reduced through the required order to terms containing a factor \(D^b\partial_v^c K\). Indeed the independent non-Ricci positive jets have this form, and substituting the vacuum Ricci equation into derivatives of Ricci preserves total weight and pushes the higher-curvature terms to higher EFT powers. Apply this to each positive factor separately. Thus at quadratic order, writing \(k=\delta K\), every \(F_j\) reduces to a finite sum of
\[
 B\,\partial^\alpha k\,\partial^\beta k, \tag{3}
\]
with bounded background coefficients in bounded frames and derivatives along the horizon. The same holds for **any** local \(\mathcal P^2\) correction here, also after a \(v\)-derivative. Coordinate and covariant derivatives differ only by bounded lower-order terms on the patches used below. The Einstein contribution at this order is \(|k|^2\).

The argument uses no truncation at six derivatives. All corrections carry a strictly positive power of \(\eta\), which is all that matters for the estimate. If odd derivative orders are present, use the first omitted power and iterate Ricci elimination in increasing powers, skipping absent orders. The off-shell identity is for covariant Lagrangians. As usual the argument excludes a noncovariant Chern–Simons Lagrangian.

## 2. A scale estimate, including weights that vanish

On a bounded coordinate cylinder \(U=[0,1]\times C\), let \(f\) be a smooth tensor with bounded derivatives of all required orders, and \(a\ge0\) a similarly bounded weight on \(C\), independent of time. Put \(A=\int_U a|f|^2\) with a fixed smooth volume. For any maximum derivative order \(m\) and arbitrarily large integer \(J>m+1\), we have for \(h\) small
\[
 \int_U a|\partial^{\le m}f|^2
 +\int_{\{0\}\times C}a|\partial^{\le m}f|^2
 \le C_{m,J}\, h^{-(2m+1)}(A+h^J). \tag{4}
\]
Crucially the constant needs no bound on \(1/a\).

To prove this use patches with uniformly equivalent volumes and tensor norms and tile by cubes of side comparable to \(h\), with bounded overlap and an initial face at time zero for cubes touching the cut. On each cube approximate each component of \(f\) by its degree \(J-1\) Taylor polynomial \(P\), and \(a\) by its spatial Taylor polynomial of that degree plus \(C h^J\), called \(b\). Thus \(a\le b\le a+2Ch^J\) and derivative errors of order \(i\le m\) in \(f\) are \(O(h^{J-i})\). On a unit cube the polynomial inverse and face inequalities
\[
 \int b|\partial^{\le m}P|^2+\int_{\rm face} b|\partial^{\le m}P|^2
 \le C\int b|P|^2
\]
are uniform for nonnegative polynomial \(b\) of this fixed degree. Normalize \(\int b=1,\ \int |P|^2=1\), ignoring zero factors. Both sets are compact by finite dimensionality, and the product integral is strictly positive because a nonzero polynomial cannot vanish on an open set. The numerators are continuous. Scaling back costs \(h^{-2m}\) and one extra inverse length for a face. Summing and using the Taylor errors proves (4).

Set \(D=2m+1,\ h=\eta^{1/(2D)}\), and take \(J\ge2D(N+1)\). By (4) and \(2|uv|\le|u|^2+|v|^2\), finitely many weighted bulk and endpoint terms of type (3), each multiplied by at least one power of \(\eta\), cost in absolute value at most
\[
 C\eta^{1/2} A + O(\eta^N). \tag{5}
\]
In particular derivatives at a shear zero cannot be estimated by dividing by the shear. The adjustable mesoscopic length in (4) handles these zeros.

## 3. Direct comparison in the HKR formulation

For clarity, first take the affine speed to be one. In the HKR comparison take their entropy with square completion, denoted \(S_{\rm sq}\). Its difference from \(S\) is a local sum of strictly positive EFT order in \(\mathcal P^2\), modulo integrated divergences. Their quadratic identity (see also [Davies–Reall, Eqs. (14)–(15)](https://arxiv.org/pdf/2212.09777)) gives
\[
 [2]\,\dot S_{\rm sq}(0)=
 \int_C dA_0\int_0^\infty |k+x|^2 dv + O(\eta^N).
\]
Here \(x\) is the first variation of the square correction, a sum of positive EFT order times derivatives of \(k\) after reduction. The transverse divergence integrates away at this order, since it is already quadratic and the stationary measure \(dA_0\) is independent of \(v\). The equality uses the same late-time and integrated EFT error control as that identity. Only the positive integral on the first unit slab is needed. There \(|k+x|^2\ge |k|^2/2-|x|^2\). Both the integral of \(|x|^2\) and the absolute difference of the two entropy rates at the initial cut are bounded by (5), with \(a=1,\ f=k\). Hence
\[
 [2]\,\dot S(0)\ \ge\ (1/2-C\sqrt\eta)\int_C dA_0\int_0^1|k|^2\,dv
 -O(\eta^N).
\]
This establishes the required EFT sign. The use of \(S_{\rm sq}\) is entirely auxiliary. For any fixed strictly positive smooth speed change the affine normalization so this speed becomes unity. For any strictly ordered pair take the first cut as origin and the second as unit cut along each generator, and integrate the inequality. Gauge invariance makes these comparisons consistent regardless of the choice for other pairs.

## 4. Why one can also handle local advances and contact of cuts

Here is a way of treating vanishing lapse that avoids singular rescalings. Define the cut Euler derivative \(\mathcal E\) by varying the invariant functional on the graph \(v=\lambda a(x)\) at \(\lambda=0\), integrating by parts in \(x\):
\[
 \delta_a S=\int_C a\mathcal E\,dA .
\]
This is a local finite-jet expression because the cut geometry, including GNC jets constructed by the null normal geodesics, is local to finite order. I claim the following **off-shell** identity at the cut,
\[
 \mathcal E-\Theta\in\mathcal P^2, \tag{6}
\]
with no Einstein term.

For a proof, first use any strictly positive smooth test function \(a\) and \(v=a(x)v'\). The graph variation is the constant advance in the primed coordinates. Gauge invariance and integration of the tangential divergence give \(\delta_a S=\int_C\Theta'(0)\,dA\). Consider arbitrary off-shell background horizon jets with every positive primitive zero along the horizon. Such backgrounds remain of this type in the primed coordinates. One verification is that, to any required finite transverse order, the coefficient of \(r^b\) in each weight-zero metric field is polynomial in \(v\) of degree at most \(b\). The pullback by \((v,r)\mapsto(v/z,zr)\) therefore has no negative powers of \(z\) at those orders. The affine gauge change based at \(v=0\) commutes with this scaling by naturality of the geodesic construction. Its finite transverse jets are smooth algebraic operations and differentiations in the scaled data, with nonsingular induced metric and fixed positive \(a\). Thus primed jets also have no negative powers. Equivalently expand about the cut where each positive-weight jet would give a negative power. The finite-order polynomial horizon data and the primed transverse Taylor coefficients are polynomial in \(v\) (the inverse cut metric is constant along the generators), so the vanishing persists along the horizon. This is also the background class used in [HKR §3.3, around Eq. (122)](https://arxiv.org/pdf/2205.15341).

On such a background both currents' divergences \(\Theta,\Theta'\) vanish by weight. Vary off shell with arbitrary GNC field variations having compact support in the future direction. The null-null equation transforms with factor \(a^2\), and all \(\mathcal P^2\) terms drop out of its linearization. Equation (2) therefore gives
\[
 \partial_{v'}\delta\{\Theta'(v',x)-a(x)\Theta(a(x)v',x)\}=0 .
\]
Compact future support sets the constant to zero. At the cut the induced measure is the same, so testing with every \(a>0\) yields \(\mathcal E=\Theta=0\) on the background and \(\delta\mathcal E=\delta\Theta\) there. For the first assertion use the unvaried integral; the measure variation then cancels in the second. Positive test functions span all tests. Every finite collection of nonpositive GNC jets at a point compatible with tensor symmetries is realized by the polynomial backgrounds just described, locally extending the free coefficient fields with cutoffs. Every first jet variation can be given compact future support. Taylor expansion in the independent positive jets therefore proves (6). At Einstein order both expressions are the ordinary expansion. This argument is needed because simply weighting a spatial divergence by \(a\) and dropping it would be invalid.

## 5. Weighted future estimate and range of validity

For this version make explicit the smooth late-time control used in integrating (2). On the first unit slab and on successive slabs \(R\le v\le2R,\ R=1,2,4,\ldots\), use unit coordinates \(u=v/R,\ r'=Rr\) on the latter. Assume the smooth EFT bounds on the needed horizon jets and perturbation coefficients in these regular frames, and an \(O(\eta^N)\) equation error in the same frames through quadratic order. These are the ordinary late-time bounds in stationary scales at a nondegenerate horizon. Indeed the stationary Killing flow acts by affine dilation about the bifurcation cut, so each such slab is a bounded interval of Killing time translated back by the flow. A fixed smooth affine-origin shift or normalization changes those scaled charts by bounded transformations at large \(R\). Smooth settling with uniform EFT control in translated stationary frames suffices. No inverse lower bound on the decay rate of the perturbation is used. This states explicitly the uniformity required if taking a simultaneous family of late-time and EFT limits. Section 3 uses only the usual integrated HKR remainder and local bounds for strict comparisons.

Integrate (2) back from the settled future. Its first variation vanishes through the retained orders because the source on the right is quadratic, and the same holds for (6). At quadratic order the area-measure variations in the entropy rate therefore multiply zero through these orders. On a scaled future slab write \(k_R=R k(Ru,x)\). Weight two of the source and \(dv=R\,du\) give the leading contribution to \([2]\,\delta_a S\) as
\[
 R^{-1} A_R,\qquad A_R=\int_1^2du\int_C a(x)|k_R|^2dA_0 .
\]
All higher quadratic terms from that slab are of type (3) in the same frame and bounded in absolute value by
\(R^{-1}(C\sqrt\eta\, A_R+C_N\eta^N)\)
by (5), with uniform constants. The integrated equation error costs \(O(R^{-1}\eta^N)\) as well. Use the analogous first-slab estimate on \([0,1]\), there also including the cut term (6) by the endpoint part of (4). The sum of \(R^{-1}\) converges, so the nonnegative leading terms absorb the errors proportional to \(A_R\). This proves (1) for every smooth \(a\ge0\) including speeds supported in only part of the cut. Interpolating between ordered smooth graphs by the straight graph path and applying the estimate at each intermediate cut proves the pair comparison. The constants are uniform along a fixed smooth compact path of cuts. No division by a lapse tending to zero was used in the bound.

The analytic trade is that one needs higher derivative **bounds** than the derivative order of the action. One does not need the corresponding unknown Wilson coefficients. For a fixed EFT order the number of bounds is finite, and the smooth-scale definition supplies them. A theory of arbitrary short-wave excitations with only a small curvature bound would not supply them. In particular this does not imply an exact monotonicity theorem. The [exact Einstein–Gauss–Bonnet obstruction](https://arxiv.org/abs/2611.03970) concerns an exact inequality on unrestricted cuts. The known eight-derivative gauge dependence of the square-completed prescription likewise stays intact. Here a different, fully invariant representative satisfies an inequality with the first omitted EFT error. This answers the existence question without identifying it with the covariant phase-space entropy discussed in [the comparison paper](https://arxiv.org/pdf/2607.27732).
~~~~~
