# PC-14122 · Original research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Varying boost on a fixed interior and the radial repair of the dominant energy condition. [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13379) · [Original files](https://github.com/QingyunQian/OpenProblemHunter/tree/5c97cdb848f05e9983ee31d6ae6da17ba1e72ffa/problems/gravitation/PC-014122-boosted-sandwich) · [Structured excerpts](session.jsonl) · [Dated work log](../log.md)

## Scope and timing

These are excerpts from the Codex sessions that produced the submitted work. The research assistant's shared turn ran from 2026-12-29T05:33:41Z to 2026-12-29T09:17:14Z. It included other tasks. Dates printed by commands are original UTC clock readings. The interface did not provide a separate timestamp for each message or draft. No intermediate timestamps have been interpolated. The index groups related steps, including work in parallel sessions. It is not a clock ordering across sessions.

Messages retain the original Chinese. The file inputs and changes below are working drafts. Follow the original files above for the final arguments. Editorial headings and the guide were added at export. Only the relevant portions of the commands, messages and outputs are shown. Account details, machine paths, transport wrappers, other tasks, third-party page content and private material are omitted. Search records retain query or navigation data, without page results. Shell quoting and paths have been normalized for reading. A file write need not have produced any text output.

The problem lookup retains the title row only. The first saved proof input already contains the main construction. The exposed session items do not supply an earlier line-by-line derivation or a record of every attempted idea. The proof input is included as written at that stage. The research messages concern the shared assignment. The work log gives additional time markers.

- [01 · User message](#event-01)
- [02 · Research assistant message](#event-02)
- [03 · Problem lookup](#event-03)
- [04 · Web · search](#event-04)
- [05 · Web · openPage](#event-05)
- [06 · Problem lookup](#event-06)
- [07 · File input · proof.md](#event-07)
- [08 · File input · verify.py](#event-08)
- [09 · Command and output · 06:12:42–06:12:43 UTC](#event-09)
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
python3 show.py 14116 8410 16203 14122 9560
~~~~~

output

~~~~~text
14122 Does zero spacetime Bartnik mass force Minkowski data in three dimensions?
~~~~~

## Event 04

**Web · search**

query

~~~~~text
2026 spacetime Bartnik mass strict positivity zero Huang Lee pp waves 3D mass counterexample Minkowski rigidity 3 dimensions
~~~~~

## Event 05

**Web · openPage**

query

~~~~~text
https://arxiv.org/abs/2007.00593
~~~~~

## Event 06

**Problem lookup**

command

~~~~~text
python3 show.py 14122
~~~~~

output

~~~~~text
14122 Does zero spacetime Bartnik mass force Minkowski data in three dimensions?
~~~~~

## Event 07

**File input · proof.md**

file

~~~~~text
proof.md
~~~~~

input

~~~~~text
# A non-Minkowski ball of zero spacetime Bartnik mass in three dimensions

**No.** There are fixed three-balls carrying nonzero null dust for which smooth one-ended extensions with the prescribed exclusion have $P=0$ and $E\downarrow0$ along a subsequence. All boundary data match even across an open collar. Both future outward and past outward null expansions of a foliation by spheres stay positive. The example can start arbitrarily close to the Euclidean ball with zero second fundamental form.

A logarithmic transverse potential prevents using a complete asymptotically flat pp-wave slice directly in three dimensions. Instead let the rapidity of a spacelike slice increase with radius while keeping it constant on each sphere. This makes the potential cheap to cut off far away and allows checking expansion signs using a different constant boost on each sphere. The only non-DEC part of the construction before the final correction is a remote cutoff annulus.

## 1. Fixed interior and varying slices

Use $y\in\mathbb R^2$, $\rho=|y|$, and null coordinates $(u,v)$. Take a fixed $0\le\varphi\in C_c^\infty((-1,1))$ positive at zero, a small constant $a>0$ independent of all radii, and a smooth cutoff $0\le\chi\le1$ equal to one up to 1 and zero from 2 on. For arbitrarily large $R$ consider the Lorentzian metric
$$
 ds^2=-2\,du\,dv+|dy|^2 + F_R(u,y)du^2,\qquad
 F_R=-a\varphi(u)\chi(\rho/R)\log(1+\rho^2).
$$
Its Einstein tensor is $-\tfrac12\Delta_y F_R\,du\otimes du$. This follows immediately from the only potentially nonzero Christoffel symbols, $\Gamma^i_{uu}=-F_i/2$, $\Gamma^v_{ui}=-F_i/2$, $\Gamma^v_{uu}=-F_u/2$ and symmetry, for transverse indices $i$. In particular
$$
 -\Delta_yF_R=\frac{4a\varphi(u)}{(1+\rho^2)^2}\quad(\rho\le R).
$$
Use geometric constraint densities $\mu=G(n,n)$, $J=\pm G(n,\cdot)$ restricted to the slice, with $n$ its future unit normal. Thus $2\mu=R_g+(\operatorname{tr}K)^2-|K|^2$, and the sign convention for $K$ does not affect DEC. A nonnegative null square obeys DEC.

Parametrize a spacelike slice by $(y,z)$, $r=(\rho^2+z^2)^{1/2}$, through
$$
 u=e^{-p(r)}z,\qquad v=-e^{p(r)}z/2 .
$$
Choose $p=0$ up to $r=2$, $0\le rp'\le c=3/4$, $rp'=c$ on $4\le r\le R/4$, and $p$ constant for $r\ge R/2$. Such smooth functions result by cutting off the logarithmic derivative. Uniformly,
$$
 e^{-p(r)}\asymp (1+\min\{r,R\})^{-3/4},
 \qquad \epsilon:=e^{-p(R)}\asymp R^{-3/4}.                   \tag{1}
$$
The map is injective since $z$ and its sign are recovered from $uv$ and $u$. The induced metric is
$$
 \bar g=\delta-z^2dp^2+F_R e^{-2p}(dz-z\,dp)^2 .
$$
The first two terms are bounded below by $(1-c^2)\delta$, and the perturbation is $O(a)$ uniformly, by (1) and $\rho\le 2R$ on its support. Thus the slice is spacelike and complete for small $a$. Write $\bar K$ for its second fundamental form.

On $r\le 2$ the data are independent of $R$. Fix $\Omega=\{r\le1\}$ with these induced data. The energy density is strictly positive near the origin since a nonzero null covector cannot annihilate a timelike vector. The Minkowski Gauss and Codazzi equations would give zero constraint densities there. This rules out even a local Minkowski realization of the given pair.

## 2. Sphere expansions before correction

For each $r=s$, compare with the constant-rapidity slice of the **same** spacetime obtained by replacing $p(r)$ everywhere by $p(s)$. The sphere is the very same codimension-two surface in both. The future outgoing and past outgoing null normals for the two slicings agree up to positive factors. Indeed the slices interpolate at the sphere by continuously replacing the radial derivative $p'(s)$ by zero, staying spacelike by the same estimate. Neither null ray can switch. Expansion scales by the same positive factor because the normal is orthogonal to the tangents.

On the constant-rapidity slice, write $b=e^{-p(s)}$ and use coordinates $u=b(t+z),\,v=(t-z)/(2b)$. Its data at $t=0$ have spatial metric $\delta+f dz^2$ with $f=b^2 F_R(bz,y)$. In the spacetime chart the perturbation is $b^2F_R(b(t+z),y)(dt+dz)^2$. Uniformly on $r=s$ we have
$$
 |f| + s|\partial_{t,z,y}(b^2F_R)|_{t=0}\le Ca .               \tag{2}
$$
To see this, the perturbation and its derivatives are supported where $\rho\le2R$ and $|z|\le b^{-1}$. For large $R$ these imply $s\le3R$ and, for large $s$, $\rho\ge s/2$. Then $b\le C s^{-3/4}$. Time and longitudinal derivatives cost at most $Ca b^3\log(2+s)$, transverse ones at most $Ca b^2\log(2+s)/s$ including the cutoff. Bounded $s$ is immediate.

Consequently the constant-slice mean curvature is $(2+O(a))/s$ and $|\operatorname{tr}_{S_s} K|\le Ca/s$. Indeed the metric error multiplies the Euclidean sphere curvature and the connection errors are bounded by first derivatives in (2). Taking $a$ small gives positivity of both expansions $H\pm\operatorname{tr}_{S_s}K$ there, and hence on every sphere of the varying slice. This avoids imposing smallness of $s\,p'(s)$ beyond the spacelikeness condition.

## 3. The small DEC deficit

For $r\ge R/2$ the boost is constant. On this entire outer region, setting
$$
 d_R=R^{-3/2}\log R,\qquad e_R=R^{-5/4}\log R ,
$$
the same estimates yield
$$
 |\bar g-\delta|\le C d_R,\qquad
 |\partial\bar g|+|\bar K|\le C e_R/R .                        \tag{3}
$$
The data are exactly $(\delta,0)$ for $r\ge3R$. The positive deficit $\mathcal E=(|\bar J|_{\bar g}-\bar\mu)_+$ obeys
$$
 \mathcal E\le C d_R/R^2,\qquad
 \operatorname{supp}\mathcal E\subset\{R\le r\le 3R\}.            \tag{4}
$$
In fact a negative null-square coefficient occurs only for $R\le\rho\le2R$, $|z|\le1/\epsilon$, with $|\Delta_y F_R|\le Ca\log R/R^2$. The factor $|du(n)|^2$ is $O(\epsilon^2)$ by the constant-boost spacetime chart and bounded unit normal there. Since the tangential norm of $du$ equals $|du(n)|$, this proves (4). Directly estimating all second coordinate derivatives of the metric would lose this transverse-Laplacian gain.

## 4. Repair while leaving the ball unchanged

Put $g=w^4\bar g$, $K=w^2\bar K$. For $\lambda=2\log w$, direct conformal change gives
$$
 e^{2\lambda}\mu=\bar\mu-2\bar\Delta\lambda-|\bar\nabla\lambda|^2,\qquad
 e^\lambda J=\bar J+2\bar K(\bar\nabla\lambda,\cdot)
$$
for $J=\operatorname{div}K-d\operatorname{tr}K$. Thus it is sufficient that $w>0$ and
$$
 -\bar\Delta w-|\bar K||\bar\nabla w|\ge w\mathcal E/4.           \tag{5}
$$
Use smooth nonnegative cutoffs $h,j$ of $r/R$, with $h$ supported in $(2/3,4)$ and one on $[1,3]$, $j$ supported in $(1/2,4)$ and one on $[2/3,3]$. Set
$$
 B(0)=0,\quad B'=C_1(e_R/R) j(r/R) B+C_2 d_R h(r/R),\qquad
 w(r)=1-\int_0^r t^{-2}B(t)\,dt .
$$
Then $B=0$ through $2R/3$, $0\le B\le B_\infty=O(Rd_R)$ by the integrating factor, and $1\ge w\ge w_\infty=1-O(d_R)>0$ for large $R$. Here constants $C_1,C_2$ can be large but fixed.

For $2R/3\le r\le3R$, (3) gives $|\bar\nabla r|^2=1+O(d_R)$ and $\bar\Delta r=2/r+O(e_R/R)$. Substituting $w'=-B/r^2$ bounds the left side of (5) below by
$$
 r^{-2}\left(B'/2-C(e_R/R)B\right).
$$
Taking $C_1>2C$ then $C_2$ sufficiently large gives (5) by (4). For $r\ge3R$ the left side is simply $B'/r^2\ge0$. Inside $2R/3$ no correction is needed. This gives exact DEC with all data unchanged near $\Omega$.

For $r\ge4R$, $w=w_\infty+B_\infty/r$, $\bar g=\delta$, $K=0$. In normalized coordinates $x'=w_\infty^2(y,z)$ this is a Schwarzschild end with
$$
 P=0,\qquad E=2w_\infty B_\infty=O(R^{-1/2}\log R)\longrightarrow0 .
$$
All falloff and integrability conditions therefore hold for each member.

## 5. Exclusion and conclusion

The inner spheres retain §2. On $r\ge 2R/3$, (3) gives $\bar H\pm\operatorname{tr}_{S_r}\bar K\ge 1/r$ for all large $R$, using flatness beyond $3R$. The transformed expansions are
$$
 w^{-2}\left(\bar H\pm\operatorname{tr}_{S_r}\bar K+4\bar\nu(\log w)\right).
$$
The added term is $O(Rd_R/r^2)=o(1/r)$ uniformly there. Thus the entire exterior is foliated by strictly untrapped spheres.

A forbidden closed outer embedded boundary would touch the sphere of maximum $r$ from inside. On that sheet the outward side points toward larger $r$, since the region of larger radius is connected to infinity. Its mean curvature is at least that of the sphere by the Hessian comparison at the maximum, and its tangential trace of $K$ is identical. This contradicts zero outgoing expansion, also at allowed tangential contact. In fact $H>0$ on the spheres implies strict area outer minimization as well, by integrating the positive divergence of their outward unit normal.

Restrict the smooth data to the exterior. They are admissible and their nonnegative invariant masses tend to zero. The fixed ball has no Minkowski realization by §1. This proves failure of the proposed implication in the infimum case.

The relevant distinctions are between [Huang and Lee's minimizing-data analysis](https://arxiv.org/abs/2007.00593), [rigidity at attained zero mass](https://arxiv.org/abs/2403.15984), and [strict positivity for black-hole domains](https://arxiv.org/abs/2606.07781). None requires compactness of the boosted sequence here. The constructed slices have a Schwarzschild tail for every finite $R$ and the interior has no apparent horizon boundary.
~~~~~

## Event 08

**File input · verify.py**

file

~~~~~text
verify.py
~~~~~

input

~~~~~text
"""Exact algebra checks for the variable-boost construction. Python 3."""
from fractions import Fraction as Q
from itertools import product

# Radius r=1, a radial variation of boost c, and arbitrary variations dz, dr.
for b,c,z,dz,dr in product((Q(1),Q(1,5),Q(1,100)),(Q(0),Q(1,2),Q(3,4)),
                          (Q(-1),Q(2,7),Q(1)),range(-2,3),range(-2,3)):
    du=b*(dz-z*c*dr)
    dv=-(dz+z*c*dr)/(2*b)
    assert -2*du*dv == dz**2-(z*c*dr)**2
    assert 1-(z*c)**2 >= Q(7,16)

# L=-log(1+rho^2) and its transverse radial Laplacian.
for r in (Q(1,12),Q(1),Q(9),Q(54321)):
    dL=-2*r/(1+r*r)
    ddL=2*(r*r-1)/(1+r*r)**2
    assert ddL+dL/r == -4/(1+r*r)**2

# Exponents of R with logarithms suppressed, this is arithmetic not a fit.
c=Q(3,4)
metric=-2*c
scaled_derivative=max(metric,1-3*c)
deficit=metric-2
mass=3+deficit
assert (metric,scaled_derivative,deficit,mass)==(Q(-3,2),Q(-5,4),Q(-7,2),Q(-1,2))
print("boost and transverse Laplacian identities passed")
print("metric, scaled derivative, DEC deficit, mass:",metric,scaled_derivative,deficit,mass)
~~~~~

## Event 09

**Command and output · 06:12:42–06:12:43 UTC**

command

~~~~~text
date -u; nice -n 15 python3 verify14122.py; date -u
~~~~~

output

~~~~~text
Tue Dec 29 06:12:42 UTC 2026
boost and transverse Laplacian identities passed
metric, scaled derivative, DEC deficit, mass: -3/2 -5/4 -7/2 -1/2
Tue Dec 29 06:12:43 UTC 2026
~~~~~

## Event 10

**Coordinating assistant message**

message

~~~~~text
PC-14122 给出了一个三维反例，构造中每个延拓的质量为正，整列质量却趋于零。
~~~~~
