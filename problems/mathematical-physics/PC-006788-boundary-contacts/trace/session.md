# PC-6788 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Tangential simplex and cap weight, including two successive manuscript drafts. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13447) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/7c2063c699bfd9b87a93a361e161496d75595de2/problems/mathematical-physics/PC-006788-boundary-contacts) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T05:33:41Z to 2026-12-29T09:17:14Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

The problem lookup retains the title row only. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · User message](#event-01)
- [02 · Research assistant message](#event-02)
- [03 · Problem lookup](#event-03)
- [04 · Web · search](#event-04)
- [05 · Web · openPage](#event-05)
- [06 · Web · search](#event-06)
- [07 · Web · findInPage](#event-07)
- [08 · Web · findInPage](#event-08)
- [09 · File input · proof.md](#event-09)
- [10 · Web · openPage](#event-10)
- [11 · Problem lookup](#event-11)
- [12 · Second proof input · changes from the first](#event-12)
- [13 · File input · verify.py](#event-13)
- [14 · Command and output · 07:25:07–07:25:08 UTC](#event-14)
- [15 · Coordinating assistant message](#event-15)

## Event 01

**User message**

message

~~~~~text
这轮完成后再攻关40题
~~~~~

## Event 02

**Research assistant message**

message

~~~~~text
我会先在远端筛选这四个领域，排除上一轮题号，再核对原题和前人结果，分批交付可审阅的证明。
~~~~~

## Event 03

**Problem lookup**

command

~~~~~text
python3 show.py 11696 11692 7696 91272 6788 15660 15662 4748
~~~~~

output

~~~~~text
6788 Codimension-two bound for boundary nodal contacts in C¹ domains
~~~~~

## Event 04

**Web · search**

query

~~~~~text
boundary nodal contacts upper Minkowski dimension C1 domains 2026 harmonic singular set oscillation nodal Zheng Zhu arxiv ...
~~~~~

## Event 05

**Web · openPage**

query

~~~~~text
https://arxiv.org/abs/2612.37415
~~~~~

## Event 06

**Web · search**

query

~~~~~text
nodal contact Minkowski codimension two near boundary C1 domain Gallegos recent conjecture 2026 size boundary critical singular set elliptic
~~~~~

## Event 07

**Web · findInPage**

query

~~~~~text
'monotonicity' in https://arxiv.org/pdf/2201.12307
~~~~~

## Event 08

**Web · findInPage**

query

~~~~~text
'Harnack principle' in https://arxiv.org/pdf/2201.12307
~~~~~

## Event 09

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# A codimension-two upper Minkowski bound for boundary contacts

**Yes.** For every $\varepsilon>0$ and compact subpatch the covering number is $O_\varepsilon(r^{-(d-2+\varepsilon)})$. The proof works at successively smaller scales at which the boundary is flat to a sufficiently small fixed tolerance. No summability of the errors over the scales is required.

Here is the key obstruction. If nearly maximal logarithmic growth persists on many boundary subcubes, their centers span a thick tangential simplex. At bounded growth, equality in a limiting three-ball inequality gives a linear function. At unbounded growth the simplex forces exponential concentration of a radially weighted norm in a narrow **interior** cap around the normal ray. An interior Carleman estimate excludes that concentration. We give the details, including the dependence of the scales in this argument.

## 1. Growth comparisons on a fixed range of scales

Write $n=d-1$. Make a fixed affine change at a point of the patch to put the coefficient there equal to $I$ and the tangent plane horizontal, with the domain above it. On sufficiently small charts the domain is above a graph of small slope. Extend $u$ by zero below it, solely for measuring norms. In chart coordinates use
$$
 H_x(r)=\left(r^{-d}\int_{B(x,r)}u^2\right)^{1/2},\qquad
 D_x(r)=\log_2(H_x(2r)/H_x(r)).
$$
These are defined with $H_x>0$ at boundary centers by interior unique continuation for Lipschitz coefficients and connectedness. Also $D_x\ge-d/2$.

We record a limiting comparison. Work in charts rescaled so that a base cube of the graph has horizontal side one. Fix any finite scale range $[r_*,R_*]$, $r_*>0$. Assume the graph and zero boundary patch extend well past the balls of radius $5R_*$ about this cube. Consider a sequence in which graph slopes and $\|A-I\|_{W^{1,\infty}}$ tend to zero there. In this proof $o(1)$ in such comparisons is uniform in solutions and centers, with the scale range fixed.

For a boundary center $x$, let $h(r)=\log H_x(r)$. At three ordered radii $r_1<r_2<r_3$ separated by fixed ratios, we have
$$
 h(r_2)\le(1-\lambda')h(r_1)+\lambda' h(r_3)+o(1),\qquad
 \lambda'=\frac{\log(r_2/r_1)}{\log(r_3/r_1)}+o(1).                \tag{1}
$$
In particular a secant slope in log radius on an earlier interval is bounded by $(1+o(1))$ times that on a later adjacent interval, plus $o(1)$. The same holds with a fixed gap by applying it twice.

For justification use the admissible-center frequency estimates in [Gallegos, Propositions 3.2 and 3.8 and the admissibility discussion](https://arxiv.org/pdf/2201.12307). Shift the center into the domain by height $\eta R_*$, with $\eta\to0$ much larger than the slope and coefficient errors on this chart. Make the near-identity linear change freezing the matrix at this shifted center. The sign condition for the frequency formula holds through radius $3R_*$: the scalar product of the displacement from the shifted center with the outward normal on the graph is at least $\eta R_*-O(\text{slope}\,R_*)$ before the change, and the matrix and change cost $o(\eta R_*)$. Here and below choose $\eta$ to dominate both errors. The shifted center allows this argument even when the graph has no supporting tangent plane.

In the frozen coordinates the weighted spherical square mean $M(r)$, with weight $A(y)y\cdot y/|y|^2$ relative to the new center, satisfies
$$
  (\log M)'=2N(r)/r+O(\operatorname{Lip}A),\qquad
  e^{C r\operatorname{Lip} A}N(r)\ \text{nondecreasing},\quad N\ge0.
$$
Integrating gives (1) for $\log M$, with interpolation coefficient at most the ordinary log ratio plus $o(1)$. Indeed earlier average frequency is at most $e^{O(R_*\operatorname{Lip} A)}$ times later average frequency. This yields a common coefficient for all triples scaled down by the same factor $0<s<1$, since the bound is uniform and the log ratios do not change. Hölder's inequality with weight $s^{d-1}ds$ transfers it to the corresponding weighted ball mean $\int_0^1 M(rs)s^{d-1}ds$. To return to the initial balls use a shifted ball just large enough to contain the middle ball, and shifted balls just small enough to fit inside the two endpoint balls. Their radii differ by $o(1)$ uniformly in the fixed range, and all mean normalization and density factors are $1+o(1)$. This proves (1), including for arbitrarily large growth. The boundary regularity for these frequency formulas is precisely the small Lipschitz graph, Lipschitz coefficient, zero Dirichlet setting of that reference.

## 2. An interior weight

On a Euclidean annulus put $r=|y|$, $s=\log r$ and let $\theta$ be the angle from $e_d$. There are small absolute constants $s_0>0$, $\theta_0>0$, with $\theta_0\ll s_0$, for which the following holds. For fixed sufficiently small $c>0$ put
$$
          \Phi=-s+c(1-\cos\theta)-\tfrac c4 s^2.
$$
On $|s|<s_0,\ \theta<\theta_0$, for $A$ sufficiently close to $I$ in $W^{1,\infty}$ and $\tau$ sufficiently large depending on $c$, we have
$$
 \tau^{3/2}\|e^{\tau\Phi}v\|_2
       \le C_c\|e^{\tau\Phi}\operatorname{div}(A\nabla v)\|_2        \tag{2}
$$
for compactly supported $H^2$ functions. Only an interior estimate is asserted.

Here is a verification. Set $b=r^{-2}(1+cs/2-3c/4)$. On this cap
$$
 \nabla^2\Phi+bI\ge c_1 c I,\qquad
 \nabla^2\Phi(\nabla\Phi,\nabla\Phi)-b|\nabla\Phi|^2\ge c_1 c.
$$
Indeed the tangential eigenvalues of the Hessian are $r^{-2}(-1-cs/2+c\cos\theta)$, its radial entry is $r^{-2}(1+cs/2-c/2)$, and its off-diagonal radial part is $O(c\sin\theta/r^2)$. The angular component of the gradient is $O(c\sin\theta/r)$, and the radial component is $-(1+cs/2)/r$. These give the two strict inequalities by taking a small fixed cap.

For $w=e^{\tau\Phi}v$ split the conjugated operator as
$$
 S w=\operatorname{div}(A\nabla w)+\tau^2 A(\nabla\Phi,\nabla\Phi)w,
 \quad
 T w=-2\tau A\nabla\Phi\cdot\nabla w-\tau(\Delta\Phi+2b)w
$$
plus a bounded multiplication operator of size $O(\tau)$. In $2\langle Sw,Tw\rangle$, integration by parts gives
$$
 4\tau\int(\nabla^2\Phi+bI)(\nabla w,\nabla w)
 +4\tau^3\int[\nabla^2\Phi(\nabla\Phi,\nabla\Phi)-b|\nabla\Phi|^2]w^2
$$
up to an error bounded by
$$
 C\|A-I\|_{W^{1,\infty}}(\tau\|\nabla w\|_2^2+\tau^3\|w\|_2^2)
                       +C\tau\int |w||\nabla w|.
$$
For the second-derivative terms use $2(A\nabla w)_i\partial_{ij}w=\partial_j(A\nabla w\cdot\nabla w)-(\partial_j A)(\nabla w,\nabla w)$, so no derivative of $A$ beyond first is needed. For the cubic terms differentiate $A(\nabla\Phi,\nabla\Phi)A\nabla\Phi$. The last mixed error and the squared multiplication remainder absorb for large $\tau$ after fixing $c$ and coefficient tolerance. This proves (2) by $\|(S+T)w\|_2^2\ge2\operatorname{Re}\langle Sw,Tw\rangle$.

## 3. The subdivision claim

Fix $0<\beta<1/2$ and a large integer $B$ to be specified. Set
$$
       R=B^4,\quad R_1=R/B,\quad t=R B^{-1+\beta/2}.
$$
For a horizontal cube $Q$ of side $\ell$ define
$$
       M(Q)=d+1+\max_{x\ \text{on graph over }Q}D_x(R\ell).
$$
Use closed cubes, taking every cube whose graph meets the contact set $S$ in the question. The index is at least one. Children have side $\ell/B$. From (1), for every $\eta>0$, if the chart tolerances are sufficiently small then
$$
                         M(Q')\le(1+\eta)M(Q)                     \tag{3}
$$
for every child, since one can compare at its maximizing center, also over $Q$.

We claim that for $B$ sufficiently large depending on $\beta,d$, there exist $\delta>0$ and a small chart tolerance such that at most $B^{n-1+\beta}$ contact children satisfy
$$
                         M(Q')\ge(1-\delta)M(Q).                  \tag{4}
$$
Normalize $Q$ to side one. If this fails, take a sequence with chart errors and $\delta$ tending to zero. Of the maximizing centers for the children satisfying (4) one can select $n+1$ whose horizontal simplex contains a ball of radius
$$
                           h=c_d B^{-1+\beta}.
$$
Indeed choose a maximal-volume simplex. Relative to each of its faces, every candidate has absolute height no larger than that of the opposite vertex. A slab of width $w$ meets at most $C_d B^n(w+B^{-1})$ grid cubes by thickening it by a cube diameter, also excluding the case of zero simplex volume. Hence each altitude is at least $c'_d B^{-1+\beta}$ and the inradius is the reciprocal sum of inverse altitudes. Let $b$ be the graph point above the incenter. Pass to limiting configurations of the selected centers and simplex, translating $b$ to zero. Denote the limiting vertices by $y_j$ in the horizontal plane. All are within a dimensional distance $D$ of zero.

Write $N=M(Q)-d-1$. At every selected center the log-radius slopes on $[R_1,2R_1]$ and $[R,2R]$ both differ from $N$ by $o(1+|N|)$ by (1), (3), (4). We consider the cases of bounded and unbounded $N$ separately.

## 4. Bounded growth

Normalize $H_b(R)=1$. The bound at $b$ gives a uniform $L^2$ bound to radius $2R$. Interior and zero-boundary Hölder estimates and Caccioppoli give compactness locally inside this ball, including uniform convergence of zero extensions on smaller balls. The limit in the upper half-ball is harmonic, nonzero and zero on the plane. Its odd reflection is harmonic. For each selected center the limit of the inner slope equals that on $[R/2,R]$, by the preceding sandwich and (1). These balls lie inside the convergence region. The volume square mean of the reflected function about a center on the plane is a sum of nonnegative multiples of even powers of the radius, by orthogonality of homogeneous harmonic polynomials. Its log is strictly convex in log radius unless just one degree is present. Consequently the reflected limit is a homogeneous harmonic polynomial about each selected vertex of the same degree. Subtract the Euler equations at two vertices. All horizontal directional derivatives vanish since the differences span the plane. Thus the limit is a nonzero multiple of $x_d$.

For clarity, this last limit excludes even contacts approached by zeros in a very thin layer. Here is an elementary sign argument. After sign and scale normalization suppose the limit is $x_d$. In a ball of radius one centered on the graph, put $h_x=x_d-\text{graph}(x')$. Fix small $\lambda>0$. If $u\ge1$ on $h_x\ge\lambda$ in the ball, and $u\ge-\gamma$ throughout its part above the graph, then in the concentric half-ball:
* $u\ge c_0>0$ for $h_x\ge\lambda/2$, by applying interior Harnack to $u+\gamma$ along a bounded chain of balls of radius comparable to $\lambda$ up to height $\lambda$. The constant is uniform for small slopes and sufficiently small $\gamma$.
* $u^-\le c_0\gamma$ throughout, for $\lambda$ sufficiently small. In fact the zero extension of $u^-$ is a nonnegative subsolution supported in the strip $0<h_x<\lambda$. The extension assertion follows by truncating below a positive level before extending and then passing to zero. Extend the matrix elliptically below the graph. The interior local maximum estimate on balls of fixed radius gives $\sup_{B_{1/2}}u^-\le C\sqrt\lambda\,\gamma$ by the volume of the strip.

Choose $\lambda$ then $\gamma$. Dilating the half-ball to unit size and dividing the solution by $c_0$ repeats both hypotheses. One may take $c_0<1$. For points in a smaller ball use this iteration centered on their vertical projections to the graph. For example start with unit balls at all graph centers in a fixed compact neighborhood of the base cube. Any positive small height lies between $2^{-j}\lambda$ and $2^{1-j}\lambda$ for some $j\ge0$ and is covered by the positive region of the $j$-th ball. The initial inequalities hold uniformly after multiplying by a fixed constant by convergence to $x_d$. Hence there are no contacts over the cube, a contradiction.

## 5. Unbounded growth

We now have $N\to\infty$. Normalize $H_b(t)=1$ and use coordinates $z=(x-b)/t$ for this part, writing the rescaled functions as $u_N$. The constants $B,R,t,h$ are **fixed** during this limit. In particular $t/R_1=B^{\beta/2}$ can be made large and $t/R=B^{-1+\beta/2}$ is much smaller than $h$.

For a selected center $y_{j,N}$ in the unit-cube coordinates and $2R_1<s<R$ we have
$$
 \limsup\frac{\log H_{y_{j,N}}(s)}{N}
                    \le \log(s/t)+C_d/R .                         \tag{5}
$$
To see it, (1) at $b$ and the slope bound $N$ on $[R,2R]$ give an upper bound $\log((R+D)/t)+o(1)$ for $\log H_b(R+D)/N$, increasing $D$ by a fixed dimensional factor if necessary. Use (1) first on $t,R,2R$ and then on $R,R+D,2R$. Inclusion bounds $H_{y_{j,N}}(R)$ by a fixed factor times $H_b(R+D)$. The inner slope at the selected center is $(1+o(1))N$. Applying (1) there to the successive intervals up to $[s,R]$ gives (5).

In the $z$ coordinates write $r=|z|$, $\theta=\angle(z,e_d)$ and consider $|\log r|\le s_0$. For any compact set $K$ in this annulus and continuous weight $\psi$, (5) gives
$$
 \limsup \frac1N\log\|e^{N\psi}u_N\|_{L^2(K)}
 \le\sup_{z\in K}\left(\psi(z)+\log r-
                 \frac{h\sin\theta}{r t}\right)+E_0,\qquad
                  E_0=C_d(1/R+1/t^2).                             \tag{6}
$$
Indeed each point is covered by a small ball for which (5) applies with $s$ arbitrarily close from above to $\min_j|t z-y_j|$. All these radii are strictly between $2R_1$ and $R$ for large $B$. Take a finite subcover, then let the tolerances shrink. The simplex contains the horizontal $h$-ball about the origin, so $\max_j z\cdot y_j\ge rh\sin\theta$. Expansion of $\log(\min_j|t z-y_j|/t)$ proves (6). The same bound holds on interior compact sets for $\nabla u_N$ by Caccioppoli on slightly larger balls, shrinking them after taking the exponential rate. All estimates refer to ordinary $L^2$ norms, with zero extension where needed. No pointwise control of gradients at the boundary is used.

Crucially $E_0=o_B(h/t)$. Write $\lambda=h/t$. On the part of this annulus in the domains, all directions outside the normal cap $\theta<\theta_0/2$ have $\sin\theta$ bounded below by a fixed positive constant for large indices, since the domains approach the upper half-space. Choose a smooth cutoff $\chi$ in the cap of §2, equal to one for $|\log r|\le s_0/2$, $\theta\le\theta_0/2$, supported in $|\log r|<s_0$, $\theta<\theta_0$. Choose $\theta_0$ sufficiently small that $1-\cos\theta_0<s_0^2/32$. Put $c=c_2\lambda$ in §2 with a sufficiently small fixed $c_2>0$. On the support of cutoff derivatives the exponent in (6) with $\psi=\Phi$, apart from $E_0$, is
$$
        c(1-\cos\theta)-\tfrac c4(\log r)^2-\lambda\sin\theta/r
                     \le -c_3\lambda
$$
for a fixed $c_3>0$. For radial edges use the negative log square and for angular edges the sine term. Fix $B$ so large that $E_0$ is less than half this gain and less than half the corresponding angular gain outside the smaller cap.

The support of $\chi$ lies strictly inside the domains for all large indices. In these fixed rescaled coordinates the coefficients converge in $W^{1,\infty}$ to $I$. Use (2) with $\tau=N$ on $\chi u_N$, which has interior $H^2$ regularity for Lipschitz coefficients. The differential equation reduces the right side to cutoff derivatives times $u_N,\nabla u_N$ with bounded coefficients. By (6),
$$
        \limsup N^{-1}\log\|e^{N\Phi}\chi u_N\|_2
                                       \le -c_3\lambda/2.         \tag{7}
$$

To check the conflicting lower bound, the unweighted squared integral on $r\le1$ is one. For any fixed small $s'>0$, its part on $r\le e^{-s'}$ tends to zero exponentially. For the inner ball one can use (5) with radius $te^{-s'}+D$ if $s'$ is larger than $2D/t+C_d/R$ (with a sufficiently large dimensional constant). Choose $s'<s_0/2$ small but fixed so that $c_2(s')^2/4<c_3/4$, then take $B$ sufficiently large for this inner-ball estimate. The shell $e^{-s'}\le r\le1$ outside $\theta<\theta_0/2$ also has exponentially small mass by (6) with $\psi=0$. Thus the remaining part, where $\chi=1$, carries norm tending to one. There $\Phi\ge-c(s')^2/4$. This contradicts (7). The choices of parameters used only fixed dimensional constants and $\beta$ before the chart errors were sent to zero.

This proves (4) by contradiction in both growth regimes.

## 6. Iteration

Fix $\varepsilon>0$ small and take $0<\beta<\varepsilon/2$. First choose $B$ large enough for §5 and $4B^\beta<B^\varepsilon$. Obtain $\delta$ in (4), choose $p>0$ so $B^n(1-\delta)^p\le B^{n-1+\beta}$, then decrease chart tolerance for (3) so $(1+\eta)^p\le2$. The sum of $M(Q')^p$ over contact children is at most
$$
 \big(2B^{n-1+\beta}+ B^n(1-\delta)^p\big) M(Q)^p
                  \le B^{n-1+\varepsilon}M(Q)^p .
$$
In each fixed chart start sufficiently small that all enlarged balls are in the zero boundary patch, the slopes and coefficient errors meet the chosen tolerances and the scaled Lipschitz seminorm is small. They then meet them on every descendant. This uses just continuity of the normal and Lipschitz continuity of $A$. Each initial index is finite by continuity, compactness and interior unique continuation. Iteration and $M\ge1$ give the asserted covering estimate at the grid scales, hence at all small scales. A finite chart cover and bi-Lipschitz comparability of chart coordinates prove the result for every compact $K\subset\Sigma$.

The conclusion concerns upper Minkowski dimension. The constants can deteriorate with $\varepsilon$ and this argument does not claim finite critical Minkowski content. For the earlier dimension gap and the Dini setting see [Gallegos](https://arxiv.org/abs/2201.12307) and [Kenig–Zhao](https://arxiv.org/abs/2102.07281).
~~~~~

## Event 10

**Web · openPage**

query

~~~~~text
https://arxiv.org/abs/2102.07281
~~~~~

## Event 11

**Problem lookup**

command

~~~~~text
python3 show.py 6788 6790 4748 14127 16203 11969
~~~~~

output

~~~~~text
6788 Codimension-two bound for boundary nodal contacts in C¹ domains
~~~~~

## Event 12

**Second proof input · changes from the first**

difference

~~~~~text
--- 
+++ 
@@ -140,7 +140,7 @@
                                        \le -c_3\lambda/2.         \tag{7}
 $$
 
-To check the conflicting lower bound, the unweighted squared integral on $r\le1$ is one. For any fixed small $s'>0$, its part on $r\le e^{-s'}$ tends to zero exponentially. For the inner ball one can use (5) with radius $te^{-s'}+D$ if $s'$ is larger than $2D/t+C_d/R$ (with a sufficiently large dimensional constant). Choose $s'<s_0/2$ small but fixed so that $c_2(s')^2/4<c_3/4$, then take $B$ sufficiently large for this inner-ball estimate. The shell $e^{-s'}\le r\le1$ outside $\theta<\theta_0/2$ also has exponentially small mass by (6) with $\psi=0$. Thus the remaining part, where $\chi=1$, carries norm tending to one. There $\Phi\ge-c(s')^2/4$. This contradicts (7). The choices of parameters used only fixed dimensional constants and $\beta$ before the chart errors were sent to zero.
+To check the conflicting lower bound, the unweighted squared integral on $r\le1$ is one. Fix a small $s'>0$ before taking $B$ sufficiently large. Then its part on $r\le e^{-s'}$ tends to zero exponentially. For the inner ball one can use (5) with radius $te^{-s'}+D$ if $s'$ is larger than $2D/t+C_d/R$ (with a sufficiently large dimensional constant). Choose $s'<s_0/2$ small but fixed so that $c_2(s')^2/4<c_3/4$, then take $B$ sufficiently large for this inner-ball estimate. The shell $e^{-s'}\le r\le1$ outside $\theta<\theta_0/2$ also has exponentially small mass by (6) with $\psi=0$. Thus the remaining part, where $\chi=1$, carries norm tending to one. There $\Phi\ge-c(s')^2/4$. This contradicts (7). The choices of parameters used only fixed dimensional constants and $\beta$ before the chart errors were sent to zero.
 
 This proves (4) by contradiction in both growth regimes.
~~~~~

## Event 13

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Exact arithmetic spot checks of the cap-weight inequalities in Section 2."""
from fractions import Fraction as F
from itertools import product

checks = 0
for c, j, k in product([F(1, 10**i) for i in (1, 2, 5, 10)], range(-12, 13), range(21)):
    s, q = F(j, 120), F(k, 1600)
    sn, cs = 2*q/(1+q*q), (1-q*q)/(1+q*q)
    # Hessian scaled by r^2 and gradient by r
    a = 1+c*s/2
    b = a-3*c/4
    rr, rt, tt = a-c/2, -c*sn, -a+c*cs
    gr, gt = -a, c*sn
    assert rr+b-c/8 > 0
    assert (rr+b-c/8)*(tt+b-c/8) > rt**2
    assert (rr-b)*gr**2+2*rt*gr*gt+(tt-b)*gt**2 > c/8
    checks += 1
print("PASS", checks, "rational cap-weight fixtures")
~~~~~

## Event 14

**Command and output · 07:25:07–07:25:08 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify6788.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 07:25:07 UTC 2026
PASS 2100 rational cap-weight fixtures
Tue Dec 29 07:25:08 UTC 2026
~~~~~

## Event 15

**Coordinating assistant message**

message

~~~~~text
PC-6788 的证明也已复核，重点检查了边界法向仅连续时的估计，并补上与两份相邻题投稿的区别。
~~~~~
