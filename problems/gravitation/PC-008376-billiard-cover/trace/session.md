# PC-8376 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Reflection matrices, unfolding and a polynomial count of empirical limit measures. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13418) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/31222ffcd1ef9ecdf8f43ca311281cf35a0a67a7/problems/gravitation/PC-008376-billiard-cover) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T05:33:41Z to 2026-12-29T09:17:14Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

The problem lookup retains the title row only. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · User message](#event-01)
- [02 · Research assistant message](#event-02)
- [03 · Problem lookup](#event-03)
- [04 · Web · openPage](#event-04)
- [05 · Web · search](#event-05)
- [06 · Web · search](#event-06)
- [07 · Web · findInPage](#event-07)
- [08 · Web · openPage](#event-08)
- [09 · Web · findInPage](#event-09)
- [10 · Web · openPage](#event-10)
- [11 · Web · search](#event-11)
- [12 · Web · openPage](#event-12)
- [13 · File input · proof.md](#event-13)
- [14 · File input · verify.py](#event-14)
- [15 · Command and output · 06:44:01–06:44:02 UTC](#event-15)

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
python3 show.py 11057 6435 8376 11969 13019 14090 14105 5836
~~~~~

output

~~~~~text
8376 High metric emergence of the Wainwright–Hsu flow near the Bianchi IX singularity
~~~~~

## Event 04

**Web · openPage**

query

~~~~~text
https://arxiv.org/abs/2609.28264
~~~~~

## Event 05

**Web · search**

query

~~~~~text
Bianchi IX almost every initial data billiard dynamics attractor quantitative Kasner BKL stochastic proof 2026 arxiv Brehm
~~~~~

## Event 06

**Web · search**

query

~~~~~text
"Era statistics for the vacuum Bianchi IX flow" arxiv empirical measures asymptotic high emergence
~~~~~

## Event 07

**Web · findInPage**

query

~~~~~text
'Wainwright' in https://arxiv.org/pdf/1606.08058
~~~~~

## Event 08

**Web · openPage**

query

~~~~~text
https://arxiv.org/pdf/1606.08058
~~~~~

## Event 09

**Web · findInPage**

query

~~~~~text
'bounded' in https://arxiv.org/pdf/1606.08058
~~~~~

## Event 10

**Web · openPage**

query

~~~~~text
https://arxiv.org/pdf/1606.08058
~~~~~

## Event 11

**Web · search**

query

~~~~~text
"metric emergence" "Bianchi" Kasner Wainwright Hsu Berger 2026 high emergence Brehm ...
~~~~~

## Event 12

**Web · openPage**

query

~~~~~text
https://arxiv.org/abs/1011.5797
~~~~~

## Event 13

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# Polynomial metric emergence for the vacuum Bianchi IX flow

**No.** For the normalized Wainwright–Hsu time of the question, $N(\varepsilon)\le C\varepsilon^{-C'}$ for small $\varepsilon$. The proof bounds the metric entropy of all possible accumulation measures for individual orbits tending to the Mixmaster attractor. It does not require a frequency law for eras or convergence of the empirical measures.

Two different scales matter. In time normalized to $[0,1]$, the logarithms of the three curvature variables trace a limiting path in the positive octant. Its initial portion can be represented to low cost by one Taub point. On the rest of the path, integer Lorentz reflections have polynomially bounded entries after unfolding. This makes it possible to count approximating measures without counting all symbolic sequences.

## 1. Equations and a uniform bound

Use [Brehm, equations (2.2.2)–(2.2.4)](https://arxiv.org/pdf/1606.08058), with time $\tau$ increasing toward the singularity. Constant time or coordinate scale changes do not affect a polynomial bound. Let $\Sigma=(X,Y)$ and let $T_i$ be unit vectors spaced by $120^\circ$, starting with $(-1,0)$ and $(1/2,-\sqrt3/2)$. Put
$$
 p_i=(1+2T_i\cdot\Sigma)/3,\quad
 C_N=\sum N_i^2-2\sum_{i<j} N_iN_j=1-|\Sigma|^2.
$$
Then
$$
 (\log N_i)'=-|\Sigma|^2-2T_i\cdot\Sigma,\qquad
 \Sigma'=C_N\Sigma+2\sum_i(N_i^2+N_jN_k)T_i                    \tag{1}
$$
where $j,k$ are the complementary indices. On the Kasner circle ($N=0$, $|\Sigma|=1$), $p$ ranges over $\mathcal K=\{p:\sum p_i=\sum p_i^2=1\}$. It parametrizes the circle by a fixed invertible affine change on its plane and $-1/3\le p_i\le1$.

First we give a uniform bound for positive-time orbits starting in a bounded region. This justifies passing to sample means even near exceptional initial data. The product $N_1N_2N_3$ is nonincreasing by (1), bounded by some $P$. For one pair put
$$
 D=2\sqrt{N_2N_3},\quad S=N_2+N_3,\quad Z=N_2-N_3,\quad
 d=2N_1S-N_1^2,\quad w=1+X .
$$
While $D$ is sufficiently large in terms of $P$, $N_1\le4P/D^2$, $d\ge0$ and
$$
  S^2=D^2+Z^2\le D^2+1+2N_1S .
$$
Thus $S\le2D$, $d=O(P/D)$, $X,Y,Z$ are uniformly bounded. Write $\alpha=(\log D)'=-|\Sigma|^2-X$. Then
$$
 \alpha=(Z^2-Y^2-w^2-d)/2,\quad
 Y'=C_NY-\sqrt3(S-N_1)Z,\quad
 Z'=\alpha Z+\sqrt3 SY,\quad S'=\alpha S+\sqrt3 YZ .
$$
Consequently
$$
 \left(\log D+\frac{YZ}{2\sqrt3 S}\right)'
 =-\frac{w^2+d}{2}+\frac{N_1 Z^2}{2S}
      +\frac{C_N YZ}{2\sqrt3 S}-\frac{Y^2Z^2}{2S^2}\le0            \tag{2}
$$
for a sufficiently large threshold. In fact $Y^2+Z^2=2w-w^2+d$, $C_N=Z^2-d$, so $|C_N YZ|\le C(w^2+d)$ and $N_1 S\le d$ in this regime. The correction to $\log D$ is bounded. Applying (2) from each threshold crossing, and permuting indices with their shear coordinates, bounds all pair products. The constraint then bounds every $N_i$ and $|\Sigma|$. This proves the uniform bound and global forward existence.

## 2. The logarithmic path of an empirical limit

Fix an orbit tending to the Mixmaster attractor and any subsequential limit of its empirical measures as $T\to\infty$. Compactness from §1 also gives convergence in $W_1$. This limit is invariant by the usual translation of the averaging interval. It is supported on the Kasner circle. Indeed the attractor consists of that circle and the type II connections. On a connection with only $N_k\ne0$, $p_k'=(1+p_k)N_k^2>0$ by (1), so every such point is nonrecurrent on that invariant stratum. Invariance and recurrence exclude all three strata.

Pass to a further subsequence so the joint measures of
$$
             (t,\text{state at time }Tt),\qquad 0\le t\le1
$$
with uniform $dt$ converge. Disintegrate the limit as $dt\,\mu_t(dp)$ in Kasner coordinates, possible because its spatial marginal is the empirical limit above. At the same time
$$
 z_i^T(t)=-\frac{\log N_i(Tt)}{3T}\ \longrightarrow\ z_i(t)
$$
uniformly after extraction, by the uniform Lipschitz bound from (1). The initial logarithms are fixed on this orbit. The uniform upper bound on $N_i$ and the differential equation give
$$
 z(0)=0,\quad z_i\ge0,\quad z'(t)=\int_{\mathcal K}p\,d\mu_t(p)
 \text{ a.e.},\qquad \sum z_i(t)=t .                             \tag{3}
$$
For the derivative use (1) tested against functions of $t$ and $|\Sigma|=1$ on the limiting support. In particular $|z'|\le1$.

Write $\tau_0(x)=\sum x_i$ and use the Lorentz form
$$
 L(x)=\tau_0(x)^2-|x|^2,\qquad
 [x,y]=\tau_0(x)\tau_0(y)-x\cdot y .
$$
The function $F(t)=L(z(t))$ is nonnegative and nondecreasing, since $F'=2(t-z\cdot z')\ge0$. Fix a small number $0<\delta<1$. Let $a$ be the first time $F=\delta$, or $1$ if there is none.

**Initial portion.** Choose $k$ maximizing $z_k(a)$. The occupation law for $0\le t\le a$ may be replaced by mass $a$ at the Taub point $e_k$ at $W_1$ cost $O(\delta^{1/4})$. In fact
$$
 \int_0^a\!\int|p-e_k|^2d\mu_t\,dt=2(a-z_k(a)),\quad
 a-z_k(a)\le\min\{a,\delta/a\}\le\sqrt\delta,
$$
because $|z(a)|^2\le a z_k(a)$. Use Cauchy–Schwarz and the fixed affine coordinate change.

## 3. Exact reflections on the remaining portion

Suppose $a<1$. Throughout $[a,1]$, at least two components of $z$ are at least $\delta/4$. Indeed $F\le2t(t-\max z_i)\le4t\,z_{\rm second}$. On any short closed interval on which $z_i,z_j\ge\delta/8$, the corresponding $N_i,N_j$ are exponentially small in $T$ uniformly. Let $k$ be the remaining index. Equation (1) now gives, with derivatives in original time,
$$
       (1-p_b)'=N_k^2(1-p_b)+O(e^{-c_\delta T}),
             \qquad b=i,j .                                      \tag{4}
$$
Here $p$ is evaluated on the actual orbit. The sum $(1-p_i)+(1-p_j)=1+p_k$ is bounded above and away from zero for large $T$, since $|\Sigma|^2\le1+O(e^{-c_\delta T})$. Dividing its derivative by itself and integrating shows that $\int N_k^2\,d\tau$ over this interval of original time is uniformly bounded. Consequently the two quantities in (4) are their initial values times the **same** bounded nondecreasing factor $\exp(\int N_k^2\,d\tau)$, up to a uniformly vanishing error.

Take a subsequence for the initial values and use monotone subsequence compactness for that factor in rescaled time. We obtain pointwise convergence of $p$ almost everywhere on this interval. Thus $\mu_t$ is a point mass a.e. there and the limiting velocity lies in $\mathcal K$ on an affine line with monotone parameter. The line is nonconstant in the parameter since $1+p_k$ is bounded below. It meets the circle in at most two points. Hence the velocity is constant or switches once. A switch can occur only where $z_k=0$, since otherwise $N_k$ is exponentially small too.

A nontrivial switch has incoming $p_k<0$ and outgoing $p_k>0$. Indeed contact requires weak versions of these signs, and $1+p_k$ increases. The two distinct circle intersections are related by
$$
 p^{\rm out}=\frac{R_kp^{\rm in}}{\tau_0(R_kp^{\rm in})},
 \qquad (R_kx)_k=-x_k,\quad (R_kx)_b=x_b+2x_k\quad(b\ne k).        \tag{5}
$$
To verify this, $R_k$ preserves $L$, fixes the wall $x_k=0$ and changes $\tau_0(p)$ to $1+2p_k>0$. Both $1-p_b$ for $b\ne k$ scale by $(1+2p_k)^{-1}$ after normalization. When $p_k=0$ the intersection is tangent, as also follows by substituting the line in $\sum p_i^2=1$. Thus there is no nontrivial switch with zero normal velocity.

A cover by $O(1/\delta)$ overlapping intervals of length comparable to $\delta$ suffices by (3). It can be chosen with two such positive components on each interval, including neighborhoods of all interior partition points. This proves that on $[a,1]$ the limiting path is polygonal with $O(1/\delta)$ switches and the law is its velocity occupation. There is no assumption of a billiard approximation for the original orbits. The reflection rule was derived only after passage to the empirical limit.

## 4. Unfolding and counting

Let $x=z(a)$ and let $p$ be its initial right velocity on the remaining interval. Unfold the path to the single ray $y=x+s p$, $s\ge0$. On each segment
$$
 z=Qy,\qquad t=\tau_0(Qy),\qquad z'=Qp/\tau_0(Qp).
$$
Start with $Q=I$ and update $Q\leftarrow R_k Q$ at a switch. This works by (5) and because $R_k$ fixes the contact point. The parameter $s$ increases, since each reflection preserves the future null cone. These are integer matrices.

Crucially, every such matrix satisfies
$$
                            \|Q\|\le C\delta^{-2}.                 \tag{6}
$$
In fact $L(y)=\delta+2s[x,p]=F(t)\le1$, while
$$
 [x,p]\ge a-|x|=\delta/(a+|x|)\ge\delta/2 .
$$
So $|y|\le C/\delta$ and $|Qy|=|z|\le1$. For a future timelike vector $y$ the elementary Lorentz estimate is
$$
                    \|Q\|\le C\,|Qy|\,|y|/L(y).
$$
For completeness, in fixed linear coordinates $L=b^2-|u|^2$ a boost taking $(1,0)$ to $(b,u)$ of unit Lorentz norm has blocks $b,u^t,u,I+uu^t/(1+b)$, and its inverse replaces $u$ by $-u$. Both norms are bounded by a constant times the Euclidean norm of $(b,u)$. Use these boosts for $y/\sqrt{L(y)}$ and $Qy/\sqrt{L(y)}$. Between them the remaining transformation fixes $(1,0)$ and is spatially orthogonal. This proves (6). Thus the entire list of possible matrices has polynomial size in $1/\delta$.

Take a uniform grid of mesh at most $\delta^2$ in $t$ with $O(\delta^{-2})$ cells. Replace the early part by $e_k$ as above and use the right-hand velocity at each grid left endpoint on the later part. Quantize each velocity component in bins of size at most $\delta$. The extra $W_1$ error is $O(\delta)$ since the cells containing a switch or $a$ have total length $O(\delta)$. For a bin meeting the Kasner circle take an actual point of the circle in the bin.

We show that the number of resulting grid records is polynomial. It is important here to avoid exponentiating the number of possible switches. For any listed $Q$ and grid time $t$ set $d_Q=\tau_0(Qp)$ and consider the signs of
$$
 \begin{split}
 &t-\tau_0(x),\qquad d_Q,\qquad (Qp)_i,\qquad (Qp)_i-c\,d_Q,\\
 &d_Q(Qx)_i+\big(t-\tau_0(Qx)\big)(Qp)_i ,
 \end{split}                                                     \tag{7}
$$
where $i=1,2,3$ and $c$ runs over the bin endpoints. Include the three choices of early Taub point and the case of an entirely early path separately.

These signs determine the entire grid record. For $t\ge a$ start at $I$. In the current segment the only possible next wall is the coordinate with negative velocity, unique if it exists on the Kasner circle. Evaluate the extrapolated position there at $t$ by the last sign in (7), whose positive denominator is $d_Q$. If negative or zero, that switch has occurred by $t$, so update the matrix and repeat. Otherwise use the current velocity, quantized by the first line. With no negative coordinate there is no further switch. This procedure is only applied to records actually realized by such a path, and terminates by §3. No ambiguity occurs at a genuine switch because we use right velocities and $F>0$ excludes two simultaneous walls. We never require a right velocity at $t=1$.

The list (7) contains only polynomially many polynomials of degree at most two in the six real variables $(x,p)$. Lift to the fixed-dimensional vector of all monomials of degree at most two. The signs are then signs of linear forms. An arrangement of $n$ hyperplanes in fixed dimension has only polynomially many sign patterns, including zeros. For example, choose a maximal independent subset of the vanishing equations in at most a fixed power of $n$ ways. On their common subspace count full-dimensional chambers by adding hyperplanes successively, using the usual recurrence $C(n,d)\le C(n-1,d)+C(n-1,d-1)$. This proves the polynomial count.

## 5. Emergence

The grid records furnish a single finite family of probability measures of cardinality $\delta^{-O(1)}$ within $C\delta^{1/4}$ of every empirical accumulation measure of every attractor-approaching type IX orbit. All representatives above are on the limiting Kasner circle. If representatives in the positive type IX stratum are desired, replace each circle atom by a nearby point there by taking $N_i$ all small and equal and adjusting $|\Sigma|$ by the constraint. This costs arbitrarily little.

For each such orbit, compactness implies that the limsup of the nearest-representative distance is bounded by the same error. Otherwise take a converging subsequence witnessing a larger distance. By §1 the distances are uniformly bounded on the given bounded initial region. Reverse Fatou therefore gives the same bound for the limsup of the **mean** nearest-representative error. The attractor hypothesis is enough, and the classical Bianchi IX attractor theorem, stated in [Brehm, Theorem 1](https://arxiv.org/pdf/1606.08058), also supplies it outside the exceptional Taub set of smooth volume zero. Taking $\delta$ a sufficiently small constant times $\varepsilon^4$ proves the asserted polynomial upper bound.

For context see [Berger's discussion of emergence](https://arxiv.org/abs/2609.28264) and [Damour and Lecian on cosmological billiards](https://arxiv.org/abs/1011.5797). The count here concerns continuous normalized time for the exact flow. The limiting reflections and their quantization do not replace the sampling law by the invariant law of a discrete Kasner map.
~~~~~

## Event 14

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Rational checks of the pair estimate, Lorentz form and Kasner reflection."""
from fractions import Fraction as Q
from itertools import product

def reflect(x,k):
    return tuple(-v if i==k else v+2*x[k] for i,v in enumerate(x))

def lorentz(x):
    return sum(x)**2 - sum(v*v for v in x)

count=0
for x in product(range(-3,4),repeat=3):
    for k in range(3):
        y=reflect(x,k)
        assert lorentz(y)==lorentz(x) and reflect(y,k)==x
        count+=1
print("reflection tests",count)
for n in range(1,51):
    u=Q(n,7)
    p=tuple(v/(1+u+u*u) for v in (-u,1+u,u*(1+u)))
    assert sum(p)==1 and lorentz(p)==0
    r=reflect(p,0)
    q=tuple(v/sum(r) for v in r)
    assert q[0]>0 and sum(q)==1 and lorentz(q)==0
    for i in (1,2):
        assert (1-q[i])*(1+2*p[0])==1-p[i]
print("projective Kasner tests",50)
# Use y=sqrt(3)*Y, so the correction Y Z/(2 sqrt(3) S) becomes y Z/(6 S).
for n in range(2,42):
    x=Q(-3,4)
    y=Q(1,n)
    z=Q(1,2)
    S=Q(n+4)
    c=1-x*x-y*y/3
    d=z*z-c
    # Use n1 symbolically in the evolution, with d fixed by the constraint.
    n1=Q(1,n**2)
    alpha=-x*x-y*y/3-x
    yp=c*y-3*(S-n1)*z
    zp=alpha*z+S*y
    Sp=alpha*S+y*z
    direct=alpha+(yp*z+y*zp)/(6*S)-y*z*Sp/(6*S*S)
    rhs=-((1+x)**2+d)/2+n1*z*z/(2*S)+c*y*z/(6*S)-y*y*z*z/(6*S*S)
    assert direct==rhs
print("pair derivative polynomial identities",40)
~~~~~

## Event 15

**Command and output · 06:44:01–06:44:02 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify8376.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 06:44:01 UTC 2026
reflection tests 1029
projective Kasner tests 50
pair derivative polynomial identities 40
Tue Dec 29 06:44:02 UTC 2026
~~~~~
