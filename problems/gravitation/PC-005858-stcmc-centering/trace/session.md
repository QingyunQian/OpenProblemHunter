# PC-5858 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Weighted Bernstein estimate, the first moment and control of escaping boosts. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13411) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/ce6c0c698fb51b7f0a80ac6057f9420549bf42ac/problems/gravitation/PC-005858-stcmc-centering) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T05:33:41Z to 2026-12-29T09:17:14Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

The problem lookup retains the title row only. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · User message](#event-01)
- [02 · Research assistant message](#event-02)
- [03 · Problem lookup](#event-03)
- [04 · Web · openPage](#event-04)
- [05 · Web · findInPage](#event-05)
- [06 · Web · findInPage](#event-06)
- [07 · Web · search](#event-07)
- [08 · File input · proof.md](#event-08)
- [09 · File input · verify.py](#event-09)
- [10 · Command and output · 06:32:24–06:32:24 UTC](#event-10)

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
python3 show.py 15038 5812 5858 16221 14127 13014 6447 6448
~~~~~

output

~~~~~text
5858 Uniqueness of strictly stable STCMC foliations at null infinity
~~~~~

## Event 04

**Web · openPage**

query

~~~~~text
https://arxiv.org/abs/2607.11411
~~~~~

## Event 05

**Web · findInPage**

query

~~~~~text
'Theorem 1.' in https://arxiv.org/pdf/2607.11411
~~~~~

## Event 06

**Web · findInPage**

query

~~~~~text
'Corollary 3.' in https://arxiv.org/pdf/2607.11411
~~~~~

## Event 07

**Web · search**

query

~~~~~text
Schwarzschildean lightcone STCMC uniqueness no a priori assumptions cuts STCMC infinity 2026 Kröncke Wolff Bernstein estimate
~~~~~

## Event 08

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# Centering arbitrary far-out STCMC cuts

**Yes.** In fact the argument below does not require stability. Once the minimum affine radius of a smooth cut is sufficiently large, each value of its constant spacetime mean curvature determines at most one cut. The positive Schwarzschild mass enters in a first-moment identity. The key estimate for using that identity without any initial radius ratio is a weighted gradient bound on the reciprocal radius.

## 1. The cut equation

All derivatives, norms and integrals without a subscript are for the unit sphere $q$, with $\Delta x_j=-2x_j$ for its coordinate functions. Write the cut as $r=\omega(x)$ and its constant squared spacetime mean curvature as $4h$. Define
$$
 \epsilon=(\min\omega)^{-1},\quad l=\log(\epsilon\omega),\quad
 V=e^{-l}\in(0,1],\quad v=1/\omega=\epsilon V,\quad
 H=h/\epsilon^2,\quad U=H e^{2l},\quad Y=|\nabla l|^2 .
$$
We make all estimates uniformly as $\epsilon\to0$.

The equation has the form
$$
 A^{ij}\nabla_{ij}l=1-2mv-U+B(x,\log\omega,\nabla l),\qquad
 A^{ij}=q^{ij}+D^{ij}(x,\log\omega).                              \tag{1}
$$
Here $B$ is a polynomial in the gradient of degree at most two. All its coefficients and $D$ are $O(v^2)$, including one derivative in either the angular variable at fixed radius or the logarithmic radius. We recall the geometric justification to specify the structure used, as an undifferentiated error bound by itself would not suffice.

Use the graph formula in the proof of [Kröncke and Wolff, Lemma 3.8](https://arxiv.org/pdf/2607.11411). With outgoing affine expansion $\theta$, torsion $\zeta$ and cut metric $\gamma_\omega$, it reads in their conventions
$$
 4h=\mathcal H_r^2-2\theta\Delta_{\gamma_\omega}\omega+
 \theta^2|d\omega|_{\gamma_\omega}^2-4\theta\zeta(\nabla_{\gamma_\omega}\omega).
$$
Background quantities are evaluated at $r=\omega$. Here $\theta=2/r+O(r^{-3})$, $\mathcal H_r^2=4/r^2-8m/r^3+O(r^{-4})$. Write $\gamma_\omega=\omega^2(q+P(x,\log\omega))$ with $P=O(v^2)$. The two-dimensional scalar Laplacian scales by $\omega^{-2}$ under this conformal change. In $\Delta_{\gamma_\omega}\omega$, changing to $\log\omega$ produces the gradient-square term whose leading part cancels the term with $\theta^2$. The connection difference for $q+P$ consists of coefficients $O(v^2)$ times $1$ or a first derivative of $l$, and $\zeta=O(v^2)$ in spherical coordinates. Multiplication by $\omega^2/4$ gives (1), with principal tensor $(\omega\theta/2)(q+P)^{-1}$. The stated angular and radial differentiability of the background gives precisely the coefficient bounds, including the derivatives of the connection difference. In particular the principal tensor has no gradient dependence.

At a maximum of $l$, (1) implies $U\ge1-O(\epsilon)$ there. At a minimum, $H\le1+O(\epsilon)$. Thus $0<H\le2$ for small $\epsilon$.

## 2. A weighted Bernstein estimate independent of the radius ratio

We prove
$$
                    V^{4/3}Y\le C .                               \tag{2}
$$
Consider a maximum of $F(l)Y$ with
$$
 F=\exp(-4l/3+e^{-l}),\qquad a=-F'/F=4/3+V,\qquad a'=-V .
$$
We may assume $Y>0$ there. Let $M=\nabla^2l$ and choose a round orthonormal frame with $e_1$ parallel to $\nabla l$. Since $\nabla Y=aY\nabla l$,
$$
 M_{11}=aY/2,\qquad M_{12}=0,\qquad
 M_{22}=1-U-aY/2+O\big(mv+v^2(1+U+Y)\big).                      \tag{3}
$$
The last equality follows by solving (1) for $M_{22}$. In particular $|M|\le C(1+Y+U)$ at the maximum.

Here are details of the maximum calculation. Contract the Hessian of $FY$ against $A$ and divide by $F$. At the maximum this gives
$$
 0\ge A:\nabla^2Y-aY A:M+(-a^2-a')Y A(dl,dl).
$$
Commuting the round covariant derivatives of $l$ and differentiating (1) yields
$$
 A:\nabla^2Y
   = 2|M|^2+2Y-4UY+4mvY+O\big(v^2(1+U^2+Y^2)\big).
$$
Indeed the round Ricci contribution is $2Y$ up to $O(v^2Y)$. Differentiation of $A$ costs $O(v^2(1+\sqrt Y))$, and that of $B$ costs at most $Cv^2[(1+\sqrt Y)(1+Y)+(1+\sqrt Y)|M|]$. Multiplication by $\sqrt Y$ and (3) give the displayed bound. Inserting (3), the leading square is
$$
 2|M|^2=2(1-U)^2-2a(1-U)Y+a^2Y^2
        +O\big(mv(1+U+Y)+v^2(1+U^2+Y^2)\big).
$$
It follows that
$$
 2(1-U)^2+(3a-4)UY+(2-3a)Y+VY^2
 \le C\big[v(1+U+Y)+v^2(1+U^2+Y^2)\big].                         \tag{4}
$$
The two useful signs are $3a-4=3V\ge0$ and $-a'=V$. Since $v^2=\epsilon^2 V^2$, the $Y^2$ and $U^2$ errors absorb uniformly even at arbitrarily small $V$. Thus $VY^2\le C(1+Y)$ and $VY\le C$ at the maximum. This bounds $FY$ there and proves (2) everywhere. In particular $V^{2/3}$ is uniformly Lipschitz.

## 3. The first moment including the error terms

Write $\Delta l=1-U-2mv+E$, where $E=B-D:M$. Put $W=V^{4/3}$. We claim
$$
 \int U\le C,\qquad \|W M\|_2\le C,\qquad
             \int |E|(1+\sqrt Y)\le C\epsilon^2 .                 \tag{5}
$$
In fact $WY\le C$ by (2), and $W^2 U^2=H V^{2/3} U\le2U$. Using
$$
 \nabla^2 W=-(4/3)W M+(16/9)W\,dl\otimes dl
$$
and the round estimate $\|\nabla^2W\|_2\le\|\Delta W\|_2$ gives
$$
 \|W M\|_2\le C\left(1+\left(\int U\right)^{1/2}+\epsilon^2\|W M\|_2\right).
$$
Also $\int U\le4\pi+C\epsilon^2(1+\|W M\|_2)$ by integrating the equation. Absorbing and combining proves the first two bounds. Finally $v^2(1+\sqrt Y)\le C\epsilon^2 W$, which proves the third.

For any coordinate $x_j=x$ let $X=\nabla x$. We have
$$
             \int(\Delta l-1+U)(Xl-x)=0 .
$$
Indeed $\int\Delta l\, Xl=0$ by $\nabla^2 x=-x q$ in dimension two. Also $\int x\Delta l=-2\int xl$, $\int Xl=2\int xl$ and $XU=2U Xl$. Since $Xv=-v Xl$, this identity becomes
$$
      6m\int xv=-\int E(Xl-x),\qquad
                       \left|\int x V\right|\le C\epsilon .        \tag{6}
$$
Here positivity of the fixed mass is essential for division.

## 4. Ruling out escaping boosts

Consider any sequence $\epsilon\to0$. After passing to a subsequence $V\to V_*$ uniformly by (2), $\max V_*=1$, $H\to H_*\in[0,2]$, and $U\,dA$ converges weakly to a nonnegative measure $\mu$ of mass $4\pi$ by (5) and (1).

We also have $l\to l_*$ in $L^1$ on a further subsequence, with
$$
        e^{-l_*}=V_* \ \text{a.e.},\qquad \Delta l_*=1-\mu .
$$
Indeed $\Delta l$ is bounded in $L^1$. The Green kernel of the round sphere has logarithmic singularity with gradient $O(1/\operatorname{dist})$, so $l$ minus its average is bounded in $W^{1,p}$ for $1<p<2$. The average is bounded since $0\le l\le\log 2$ on a fixed positive-area cap for all large indices by uniform convergence near a maximum of $V_*$. Compactness and (5) now give the claims.

If $V_*(p)=0$, its Lipschitz power satisfies $V_*^{2/3}\le C\operatorname{dist}(p,\cdot)$. Thus $l_*\ge(3/2)\log(1/\operatorname{dist}(p,\cdot))-C$ almost everywhere near $p$. This forces
$$
                            \mu(\{p\})\ge3\pi .                    \tag{7}
$$
For clarity, the circular mean of $l_*$ at radius $s$ about $p$, divided by $\log(1/s)$, tends to $\mu(\{p\})/(2\pi)$. This follows by integrating its radial derivative $(|B_s|-\mu(B_s))/(2\pi\sin s)$, obtained by testing the distributional equation with radial tests, including ones constant near zero. The derivative formula holds for almost every $s$ and the mean has a locally absolutely continuous representative on $0<s<\pi$. Comparison with the lower bound proves (7).

There can be at most one zero. If there is one and $H_*>0$, Fatou's lemma would give an infinite mass since $H_*/V_*^2\ge c\,\operatorname{dist}(p,\cdot)^{-3}$ there. Hence $H_*=0$ and away from the single zero $U\to0$ locally uniformly. All $4\pi$ of the mass is at $p$. Solving $\Delta l_*=1-4\pi\delta_p$ gives
$$
                 V_*(x)=(1-p\cdot x)/2,\qquad x\in\mathbb S^2 ,
$$
by the logarithmic fundamental solution and $\max V_*=1$. Its vector first moment is $-2\pi p/3$, contradicting (6). This rules out zeros and establishes a uniform radius ratio.

## 5. The centered limit and uniqueness

Now $V$ is uniformly bounded below along the subsequence. Thus $l,\nabla l,U$ are bounded and the limit solves $\Delta l_*=1-H_*e^{2l_*}$ with $H_*>0$. It is smooth by elliptic regularity. To see directly which limits are possible, put $Z=V_*$. Then
$$
        Z\Delta Z= -Z^2+H_*+|\nabla Z|^2.
$$
For $T=\nabla^2 Z-\tfrac12\Delta Z\,q$, differentiation gives $Z\nabla(\Delta Z+2Z)=2T(\nabla Z,\cdot)$. Since $\operatorname{div}T=\tfrac12\nabla(\Delta Z+2Z)$ on the unit sphere, $\operatorname{div}(Z^{-1}T)=0$. Integrating against $dZ$ gives $\int Z^{-1}|T|^2=0$. Hence $\Delta Z+2Z$ is constant and $Z$ is a constant plus first harmonics. Equation (6) removes the latter, so $Z=1$, $H_*=1$.

Every sequence gives that same limit. Moreover $l\to0$ in $W^{2,p}$ for any fixed $p>2$. Apply the round $W^{2,p}$ estimate to (1), absorbing $C_p\epsilon^2\|\nabla^2l\|_p$ on the right. The remaining right side $1-U-2mv+B$ tends uniformly to zero by the preceding convergence and the bounded gradient.

Compare two far-out solutions at the **same** $h$. Put $t=\sqrt h$ and $w=\log(t\omega)=l+\tfrac12\log H$ for either. Both $w$ tend to zero in $W^{2,p}$ as their minimum radii diverge. Their equations are
$$
 \Delta w=1-e^{2w}-2mt e^{-w}+E_t(w)
$$
with the same coefficient functions as in (1) evaluated at $\log\omega=w-\log t$. On a fixed small $W^{2,p}$ ball,
$$
 \|E_t(w_1)-E_t(w_2)\|_p\le Ct^2\|w_1-w_2\|_{W^{2,p}} .
$$
This follows from the coefficient bounds including log-radius derivatives and $W^{2,p}\subset C^1$. In particular $\|E_t(w_i)\|_p\le Ct^2$.

For $f=w_1-w_2$, subtraction yields
$$
             \|(\Delta+2)f\|_p=o(1)\|f\|_{W^{2,p}} .
$$
Subtract also the **exact** first identities in (6) with $v=t e^{-w}$ and $Xl=Xw$. The right-hand difference is bounded by $Ct^2\|f\|_{W^{2,p}}$. Divide by $6mt$ and use $e^{-w_1}-e^{-w_2}=-f+o(1)|f|$ in the sense of a uniform remainder bound. Then
$$
               \left|\int x_j f\right|=o(1)\|f\|_{W^{2,p}} .
$$
The elliptic estimate for $\Delta+2$ modulo its first-harmonic kernel bounds $\|f\|_{W^{2,p}}$ by a fixed constant times the sum of these four left sides. Absorption gives $f=0$. This proves uniqueness for equal curvature sufficiently far out, by contradiction along any two distinct sequences.

The leaves of the [flow-constructed foliation](https://arxiv.org/abs/2412.17563) have positive $h$ tending continuously to zero on its tail. They therefore realize every sufficiently small positive $h$ there. Any asymptotic foliation in the question eventually consists of cuts with minimum radius tending to infinity and hence $h\to0$ by §1. The equal-curvature uniqueness identifies each with the corresponding constructed leaf. Conversely its continuous curvature values also fill an interval down to zero. Thus the two tails agree up to reparametrization.
~~~~~

## Event 09

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Finite exact checks of the Bernstein polynomial and escaping limit."""
from fractions import Fraction as Q
from itertools import product

count=0
for V,U,Y in product((Q(1),Q(1,2),Q(1,137)),(Q(0),Q(1,9),Q(3),Q(23)),(Q(0),Q(2),Q(19))):
    a=Q(4,3)+V
    ap=-V
    M11=a*Y/2
    M22=1-U-M11
    contracted=2*(M11**2+M22**2)+2*Y-4*U*Y-a*Y*(1-U)+(-a*a-ap)*Y**2
    collected=2*(1-U)**2+(3*a-4)*Y*U+(2-3*a)*Y+V*Y**2
    assert contracted==collected and 3*a-4==3*V
    count+=1
print("Bernstein polynomial fixtures:",count)
# x=p.dot(direction).  l(x)=-log((1-x)/2), Delta l=1 off the pole.
for k in range(-9,10):
    x=Q(k,10)
    assert (1-x*x)/(1-x)**2-2*x/(1-x)==1
# First moment parallel to p divided by 2*pi, integrate x*(1-x)/2.
moment=-Q(1,2)*Q(2,3)
assert moment==-Q(1,3)
print("escape moment / (2*pi):",moment)
~~~~~

## Event 10

**Command and output · 06:32:24–06:32:24 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify5858.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 06:32:24 UTC 2026
Bernstein polynomial fixtures: 36
escape moment / (2*pi): -1/3
Tue Dec 29 06:32:24 UTC 2026
~~~~~
