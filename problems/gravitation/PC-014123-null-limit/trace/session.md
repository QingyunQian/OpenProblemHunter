# PC-14123 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Shared potential in both constraints, transverse localization and radial compensation. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13322) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/410df76ed2a8f15aeb1f0ae5ac01b8455f9dadf3/problems/gravitation/PC-014123-null-limit) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T05:33:41Z to 2026-12-29T09:17:14Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

The problem lookup retains the title row only. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · User message](#event-01)
- [02 · Research assistant message](#event-02)
- [03 · Problem lookup](#event-03)
- [04 · Web · findInPage](#event-04)
- [05 · Web · search](#event-05)
- [06 · File input · proof.md](#event-06)
- [07 · File input · verify.py](#event-07)
- [08 · Command and output · 05:45:25–05:45:33 UTC](#event-08)
- [09 · File update · proof.md](#event-09)
- [10 · Coordinating assistant message](#event-10)

## Event 01

**User message**

message

~~~~~text
继续攻关30题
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
python3 show.py 6447 14123 8408 8410 15038 16221 5385 4323
~~~~~

output

~~~~~text
14123 Zero Bartnik mass for radiating pp-wave data with strong extension falloff
~~~~~

## Event 04

**Web · findInPage**

query

~~~~~text
'Corvino' in https://arxiv.org/pdf/2112.12017
~~~~~

## Event 05

**Web · search**

query

~~~~~text
"Bartnik mass" pp-wave data density strong decay approximation positive mass smoothing asymptotics null 2026 spacetime Bartnik mass zero boundary ...
~~~~~

## Event 06

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# Strongly decaying extensions of a radiating pp-wave ball

**The infimum is zero.** We construct smooth data on $\mathbb R^n$ unchanged on a neighborhood of the entire prescribed ball. Each has strong falloff. The ADM energy and momentum tend to a nonzero null vector. The construction works for every ball satisfying the horizon exclusion in the question.

The main step transfers the transverse Newtonian potential into an $n$-dimensional Newtonian tail. A shared potential in the two linearized constraints cancels all linear cutoff errors. This leaves a quadratic error whose integrated cost tends to zero. By comparison, simply cutting the transverse potential produces a scalar constraint error already in first order.

Use coordinates $x=(y,z)$, $d=n-1$, $r=|x|$. Write the constraints as
$$
 \mu=\tfrac12(R_g+(\operatorname{tr}K)^2-|K|^2),\qquad
 J=\operatorname{div}_g K-d_{\rm ext}\operatorname{tr}_g K,
$$
where $d_{\rm ext}$ means differential. The positive Newton kernel $\Gamma_j$ on $\mathbb R^j$ satisfies $-\Delta\Gamma_j=\delta_0$. The pp-wave convention is the one in the question.

## 1. Localizing the transverse source while keeping the ball exact

It is convenient first to make $F$ compactly supported. This is a single preliminary modification. Here are details because the problem only requires a value bound on $F$, with no uniform derivative decay.

Take $L$ much larger than the ball radius. Split the density into $F_{\rm near}+F_{\rm far}$ with a smooth nonnegative partition at transverse radii $3L,4L$, so that the far part vanishes inside $3L$ and the near part outside $4L$. For $L<t<2L$ sweep the far part onto the sphere of radius $t$ as follows. A unit source at $y'$ with $|y'|\ge3L$ has, inside that sphere, the same potential as the measure
$$
 \left(\frac{t}{|y'|}\right)^{d-2}
 \,d\omega_{t^2 y'/|y'|^2}^{\,t}
$$
on the sphere, where $\omega_p^t$ is the ball Poisson probability at $p$. Indeed on the sphere its single-layer potential equals that of the inverted interior source with the displayed weight, by the Poisson formula for exterior evaluation points followed by continuity to the sphere. Kelvin inversion gives equality there with the original source. Uniqueness of harmonic extension then gives equality inside. Integrate these positive measures against $F_{\rm far}(y')dy'$ and average in $t$ with a smooth probability density compactly supported in $(L,2L)$ of size $O(1/L)$.

The result is a smooth nonnegative volume density in that annulus. The Poisson poles lie within $2t/3$, so its size is bounded by $C L^{-d}\int F_{\rm far}=O(L^{-s})$. Smoothness follows from the separated poles and the compact radial cutoff. Adding $F_{\rm near}$ gives a compactly supported smooth density, with the same potential on $|y|<L$ and a bound $C(1+|y|)^{-s}$ independent of $L$. Here we used that the original solution is $\Gamma_d*F$ by uniqueness.

Its potential and first derivative are uniformly $O(|y|^{2-d})$ and $O(|y|^{1-d})$ for large $|y|$. These estimates follow by splitting the Newton integral into $|y'|<|y|/2$, $|y-y'|<|y|/2$ and the remainder. Consequently on large $r$ the modified pp-wave data satisfy
$$
 |g-\delta|+|\partial g|+|K|\le C r^{3-n} .
$$
Indeed the perturbation is supported in a fixed $z$ slab. The constants here are independent of $L$. Large coordinate spheres thus have $H+\operatorname{tr}_{S_r} K>0$ uniformly. Choose $L$ so large this holds already for $r\ge L$ and the original ball is inside $r<L$. The data inside $r<L$ are unchanged. The maximum-radius comparison in §5 proves the horizon condition survives. We now fix this $L$ and reuse $F,\psi$ for the localized pair.

## 2. The transfer identity

Put
$$
 \rho(x)=\phi(z)F(y),\qquad f(x)=\phi(z)\psi(y),\qquad
 w=-\Gamma_n*f,\qquad v=\Gamma_n*\rho .
$$
Then
$$
       \Delta w=f,\qquad \Delta_y w=v,\qquad \Delta v=-\rho . \tag{1}
$$
In particular the same scalar $w$ relates the slow slab tail to the fast isotropic one. The second identity follows by commuting transverse derivatives and using $\Delta_y f=-\rho$. All convolutions and derivative transfers here are justified by the compact $z$ support and transverse decay. In detail, $f$ and every fixed-order derivative are bounded by $C(1+|y|)^{3-n}$ on that slab. For $0\le j\le3$,
$$
                   |\partial^j w(x)|\le C_j r^{4-n}. \tag{2}
$$
Pass derivatives onto $f$ and bound the kernel by $C|y-y'|^{2-n}$. If $|y|\ge r/2$, splitting at transverse radii comparable with $r$ gives (2): the integral of $(1+|y'|)^{3-n}$ to radius $r$ in $d=n-1$ dimensions is $O(r^2)$, the integral of $|y-y'|^{2-n}$ over a transverse ball of radius $O(r)$ is $O(r)$, and the outer tail is $O(r^{4-n})$. If $|y|<r/2$, the kernel is bounded by $C r^{2-n}$ on the inner part owing to $z$ separation, with the same outer-tail bound. The smooth compact source of $v$ gives $\partial^j v=O(r^{2-n-j})$ at all orders.

For a scalar $a$ define
$$
 B(a)_{zz}=\tfrac12 a_z,\qquad
 B(a)_{za}=\tfrac12\partial_{y^a} a,\qquad B(a)_{ab}=0
$$
where Latin indices on the right refer to transverse directions. For a scalar $b$ put $Z=b\,dz$ and set
$$
 \Pi_{ij}(b)=\tfrac12(\partial_i Z_j+\partial_j Z_i-\operatorname{div}Z\,\delta_{ij}),\qquad
 D(b)=\Pi(b)-\frac{\operatorname{tr}_\delta\Pi(b)}{n-1}\delta .
$$
Thus $D-\operatorname{tr}_\delta(D)\delta=\Pi$ and $\operatorname{div}_\delta\Pi=\tfrac12\Delta b\,dz$.

The linearizations at $(\delta,0)$ on the perturbations
$$
      h=a\,dz^2+\frac{b}{n-1}\delta,\qquad k=B(a)+D(b)
$$
are
$$
       2\mu_{\rm lin}=-\Delta_y a-\Delta b,\qquad
       2J_{\rm lin}=(\Delta_y a+\Delta b)\,dz. \tag{3}
$$
For the scalar curvature use $\partial_i\partial_j h_{ij}-\Delta\operatorname{tr}h$. In the momentum equation the two mixed derivatives of $a$ cancel for transverse components. These identities are exact linear differential identities for arbitrary $a,b$.

Take a smooth radial switch $\chi=\chi(r/R)$ equal to zero up to $R$ and one from $2R$ outward. Choose $R$ so large that $\rho$ is supported inside $R/2$. Set
$$
             a=f-\Delta(\chi w),\qquad b=\Delta_y(\chi w).
$$
By commutation, $\Delta_y a+\Delta b=-\rho$ **independently of the switch**. Inside $R$ this pair is $(f,0)$, outside $2R$ it is $(0,v)$.

## 3. Nonlinear data and their deficit

Define provisional smooth data
$$
 \bar g=\delta+a\,dz^2+\frac{b}{n-1}\delta,\qquad
 \bar K=(1+a)^{-1/2}B(a)+D(b). \tag{4}
$$
These give exactly the pp-wave data inside $R$. On $R<r<2R$ both $a,b$ and their derivatives through order two are $O(R^{3-n})$. To see this, expand the Laplacians, replacing the terms without derivatives of $\chi$ by (1). Every remaining term has at least one factor $O(1/R)$ and involves at most three derivatives of $w$ after the two differentiations, so (2) suffices. This proves positivity of the metric and $1+a$ for large $R$.

On the annulus the exact constraints differ from (3) by $O(R^{6-2n})$. Indeed the scalar curvature remainder is bounded by $C(|h||\partial^2 h|+|\partial h|^2)$, quadratic extrinsic terms have the same bound in order, and the momentum error is bounded by $C(|h||\partial k|+|\partial h||k|+|\partial(\bar K-k)|)$ with the last term quadratic as well. Outside $2R$ these remainders are $O(r^{2-2n})$. Hence the positive deficit
$$
 \mathcal E=(|\bar J|_{\bar g}-\bar\mu)_+
$$
vanishes inside $R$ and is bounded by $C r^{6-2n}$ outside. Also for $r\ge R/2$ we have $|\bar g-\delta|+|\partial\bar g|+|\bar K|\le C r^{3-n}$.

## 4. Paying the deficit at vanishing ADM cost

For $g=e^{2\lambda}\bar g$, $K=e^\lambda\bar K$ the exact transformed densities satisfy
$$
 \begin{split}
 e^{2\lambda}\mu&=\bar\mu-(n-1)\bar\Delta\lambda
   -\tfrac12(n-1)(n-2)|d\lambda|_{\bar g}^2,\\
 e^\lambda J&=\bar J+(n-1)\bar K(\bar\nabla\lambda,\cdot).
 \end{split}
$$
Use $\lambda=2\log u/(n-2)$. It suffices to have
$$
    -\bar\Delta u-|\bar K|_{\bar g}|\bar\nabla u|_{\bar g}
      \ \ge\ \frac{n-2}{2(n-1)}u\,\mathcal E . \tag{5}
$$

Let $\eta$ be a smooth nonnegative radial switch, zero up to $R/2$, one from $R$ onward, obtained by scaling a fixed profile. Define a radial function $B_R$ by
$$
 B_R=0\quad(r\le R/2),\qquad
 B_R'=C_1 r^{3-n}B_R+C_2 r^{5-n}\eta(r),\qquad
 u(r)=1-\int_0^r t^{1-n}B_R(t)\,dt .
$$
All constants are independent of $R$ once the transverse localization is fixed. Variation of constants gives $0\le B_R\le B_\infty=O(R^{6-n})$, since $\int_{R/2}^\infty t^{3-n}dt$ stays bounded. Thus $1\ge u\ge u_\infty=1-O(R^{8-2n})>0$.

For $r\ge R/2$, use $\bar\Delta r=(n-1)/r+O(r^{3-n})$, $|\bar\nabla r|^2=1+O(r^{3-n})$ and $u'=-r^{1-n}B_R$. The left side of (5) is at least
$$
 r^{1-n}\big(\tfrac12 B_R'-C r^{3-n}B_R\big).
$$
Choose $C_1>2C$ and then $C_2$ large enough for the deficit bound. This proves (5), including the part where the switch is growing, since the deficit there is zero. Inside $R/2$ nothing changed.

For fixed $R$, $u=u_\infty+B_\infty r^{2-n}/(n-2)+O(r^{8-2n})$ at infinity with differentiated estimates, directly from the radial equation. The tail $(\bar g,\bar K)$ there is $(\delta+v\delta/(n-1), D(v))$. Thus after the constant coordinate dilation $x'=u_\infty^{2/(n-2)}x$ the required $C^{2,\alpha}_{-(n-2)}\times C^{1,\alpha}_{-(n-1)}$ falloff holds for every $0<\alpha<1$. Indeed the expansions hold to higher derivative orders as well. The constraint densities are integrable by the exterior remainder bounds and the radial equation, since $r^{6-2n}$ is integrable for $n>6$.

## 5. ADM charges and horizon exclusion

Write $\omega_{n-1}$ for the area of the unit sphere. With the standard ADM normalization, the charges of (4) are
$$
 \bar E=\frac{\int_{\mathbb R^n}\rho}{2(n-1)\omega_{n-1}}>0,\qquad
 \bar P=-\bar E\, e_z .
$$
Indeed the energy surface integrand is $-\partial_r v$, with prefactor $1/(2(n-1)\omega_{n-1})$. For momentum integrate the Euclidean trace reversal $\Pi(v)$, whose divergence is $-\rho\,dz/2$, with twice that prefactor. Replacing the metric in the trace and normal by its limit gives a vanishing error. The flux calculation uses $v$ on all of space only to evaluate the flux of its known exterior tail.

After the conformal correction and coordinate normalization,
$$
 E=u_\infty^2\bar E+\frac{2u_\infty B_\infty}{n-2},\qquad
 P=u_\infty^2\bar P .
$$
Lengths scale by $u_\infty^{2/(n-2)}$, hence both charges scale by $u_\infty^2$. The additional energy is twice the coefficient of $(r')^{2-n}$ in the normalized conformal factor $u/u_\infty$. The decaying part makes no momentum contribution. In particular $E>|P|$ for each constructed exterior and $E^2-|P|^2=O(R^{6-n})\to0$.

For the no-horizon condition, all coordinate spheres with $r\ge R/2$ have strictly positive outward null expansion, since $r(|\partial g|+|K|)=o(1)$ uniformly there and $g$ tends uniformly to the Euclidean metric as $R\to\infty$. On $L\le r<R/2$ use §1. If a forbidden closed immersed hypersurface reached $r\ge L$, take a maximum of $r$ on it. The side toward the connected open end is the outward side there, since every point of larger radius is connected to infinity without crossing the surface. At the maximum the tangent plane is that of the coordinate sphere and the mean curvature toward the end is at least that of the sphere, by the Hessian test on the touching sheet. The tangential trace of $K$ is identical. This contradicts vanishing expansion, also when contact from the enclosed side is allowed. Any remaining forbidden surface would lie in the unchanged region and violate the original assumption. This also justifies the preliminary replacement in §1.

The glued space is smooth $\mathbb R^n$, hence spin, with one end and a complete metric. The original ball and an open collar are unchanged, giving all four boundary data. All competitors constructed above therefore qualify. Nonnegativity of the invariant mass and the displayed limit prove the assertion. For the distinction between attained rigidity and approximation see [Huang and Lee](https://arxiv.org/abs/2007.00593), [the boundary density theorem](https://arxiv.org/abs/2112.12017), and [pp-wave rigidity](https://arxiv.org/abs/2403.15984). Here the fixed interior, strong falloff and exterior exclusion are enforced simultaneously.
~~~~~

## Event 07

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Rational checks of the transfer, conformal transformation and ADM costs."""
from fractions import Fraction as Q

checks=0
for n in range(9,21):
    for r in range(1,9):
        # Constant-coefficient symbols evaluated on real exponential jets.
        q=[Q((j+1)*r%13-4,r+2) for j in range(n)]
        sy=sum(t*t for t in q[:-1])
        lap=sy+q[-1]**2
        f,w=Q(3,r),Q(2,r+1)
        a,b = f-lap*w,sy*w
        h=[[a*(i==j==n-1)+b*(i==j)/(n-1) for j in range(n)] for i in range(n)]
        trh=sum(h[i][i] for i in range(n))
        scal=sum(q[i]*q[j]*h[i][j] for i in range(n) for j in range(n))-lap*trh
        assert scal==-sy*f
        pi=[[b*(q[i]*(j==n-1)+q[j]*(i==n-1)-q[-1]*(i==j))/2
             for j in range(n)] for i in range(n)]
        trp=sum(pi[i][i] for i in range(n))
        K=[[pi[i][j]-trp*(i==j)/(n-1)+a*(q[min(i,j)] if n-1 in (i,j) else 0)/2
             for j in range(n)] for i in range(n)]
        trK=sum(K[i][i] for i in range(n))
        for i in range(n):
            assert 2*(sum(K[i][j]*q[j] for j in range(n))-q[i]*trK)==(i==n-1)*sy*f
        u=Q(8,9)
        c=Q(2,n-2)
        assert c-Q(n-2,2)*c*c==0
        B=Q(1,(r+1)**(n-6))
        E0=Q(17,13)
        E=u*u*E0+2*u*B/(n-2)
        P=-u*u*E0
        assert E*E-P*P == 4*u**3*E0*B/(n-2)+4*u*u*B*B/(n-2)**2
        checks+=1
print("PASS: scalar and vector transfer, conformal factor, null limit",checks)
~~~~~

## Event 08

**Command and output · 05:45:25–05:45:33 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify14123.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 05:45:25 UTC 2026
PASS: scalar and vector transfer, conformal factor, null limit 96
Tue Dec 29 05:45:33 UTC 2026
~~~~~

## Event 09

**File update · proof.md**

patch

~~~~~text
@@ -52,3 +52,3 @@
  B(a)_{zz}=\tfrac12 a_z,\qquad
- B(a)_{za}=\tfrac12\partial_{y^a} a,\qquad B(a)_{ab}=0
+ B(a)_{zi}=\tfrac12\partial_{y^i} a,\qquad B(a)_{ij}=0
 $$
~~~~~

## Event 10

**Coordinating assistant message**

message

~~~~~text
PC-14123 尝试在保持原区域不变的条件下，把引力质量逼近零。
~~~~~
