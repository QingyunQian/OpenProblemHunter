# Four joints cannot beat the proposed Michell cantilever threshold

For [Physics Commons issue 1774](https://github.com/OpenRSI-Foundation/physics-commons/issues/1774), every truss with at most four joints has

$$
V\ \ge\ V_* \ >\ 46.04\ >\ \frac{736459}{16000}=46.0286875 .
$$

In fact $`46.041410610247<V_*<46.041410610248`$. This is the exact minimum for real coordinates and the infimum for unrestricted rational coordinates. The rational infimum is unattained. The strict lower bound also covers the checker's finite file and arithmetic budgets. An [admissible rational example](example/truss.json) lies within $10^{-12}$ of the infimum.

The proposed test requires a strict improvement at $k=4$. A valid output with this success flag is impossible. This result concerns only $k=4$. It leaves the published rounding band consistent with the mathematical optimum.

## 1. All bar sets reduce to one scalar

Shift the vertical origin to the height of the applied load. Denote the pins by $`A=(0,-1)`$ and $`B=(0,1)`$ and the loaded point by $`C=(5,0)`$. Both pins are necessary because internal axial forces cancel in pairs in the moment balance, and the load has a nonzero moment about either pin. Every node counts and crossings can only increase the joint count, so there is at most one additional node $`D=(x,y)`$ with $0\le x\le5$ and $`|y|\le2`$.

For a lower bound allow every node pair, ignoring crossings, overlaps and intermediate nodes. Set missing bar densities to zero. The bar $AB$ has no effect on equilibrium at any free node and adds nonnegative volume. With no $D$, equilibrium at $C$ forces densities $-1,+1$ on $AC,BC$ and volume at least 52. If $x=0$, horizontal equilibrium at $D$ forces the density on $CD$ to vanish, giving the same bound.

Suppose $`x>0`$. Write $h=5-x$, $q=5y-h$, $p=5y+h$, and $`z=t_{CD}`$. Horizontal and vertical equilibrium at $C,D$ give

$$
t_{AC}=-1+\frac{qz}{10},\qquad t_{BC}=1-\frac{pz}{10},\qquad
t_{AD}=-\frac{qz}{2x},\qquad t_{BD}=\frac{pz}{2x}.
$$

These four equations solve for the other four densities for every $z$, including collinear cases. The volume is a convex piecewise linear function of $z$ growing to infinity with $`|z|`$ since $C\ne D$. A minimum occurs at a breakpoint, even if a whole interval minimizes. The candidates are $0$, $10/q$ if $q\ne0$, and $10/p$ if $p\ne0$. The first costs 52. The other candidates cost respectively $`N/|q|`$ and $`N/|p|`$, where

$$
N=52h+10(h^2+y^2)+\frac5x\left(
 |q|[x^2+(y+1)^2]+|p|[x^2+(y-1)^2]\right).
$$

The numerator is even in $y$. Put $`u=|y|`$. The larger denominator is $`h+5u>0`$, including when one of $p,q$ vanishes. Thus the least volume in this relaxation is $`\min(52,W)`$, where $`W=N/(h+5u)`$. This argument includes redundant bars, mechanisms and statically indeterminate layouts.

## 2. A sharp scalar bound

At $0\le5u\le h$, expansion gives

$$
W-52=\frac{10(h-5u)(5x+u+1)}{x(h+5u)}\ \ge\ 0 .
$$

At $`5u>h`$ one obtains

$$
W=52-10F,\qquad F=\frac{5u-h}{5u+h}\left(h-\frac{u(u+1)}{x}\right).
$$

Only $`F>0`$ can lower the volume below 52. Then $`u>0`$ and $r=h/u$ obeys $`1/5<r<5`$ since $`rx>u+1`$ and $x\le5$. Substituting $`u=(5-x)/r`$ gives

$$
F=\frac{5-r}{(5+r)r^2}
\left(5r^2+r+10-(1+r^2)x-\frac{5(5+r)}{x}\right).
$$

By the arithmetic-geometric mean inequality,

$$
F\le G(r)=\frac{5-r}{(5+r)r^2}(5r^2+r+10-2\sqrt{D(r)}),
\qquad D(r)=5(5+r)(1+r^2),
$$

with equality at $`x=\sqrt{5(5+r)/(1+r^2)}`$. Rationalizing yields

$$
G(r)=\frac{5-r}{5+r}\frac{(5r-1)^2}{5r^2+r+10+2\sqrt{D(r)}} .
$$

To maximize $G$, define

$$
\begin{aligned}
P(r)&=r^5-505r^4+76r^3-900r^2+75r+13125,\\
A(r)&=49r^3-10r^2+125r+500,\\
B(r)&=5(r+5)(-r^4+15r^3+47r^2+15r+100).
\end{aligned}
$$

Differentiation and polynomial multiplication give

$$
r^3(r+5)^2\sqrt D\,G'(r)=B-A\sqrt D,\qquad
B^2-A^2D=5r^3(r+5)(5r-1)P(r).
$$

Here $`A,B>0`$ on $`(1/5,5)`$, so $G'$ has the sign of $P$. On this interval

$$
P'(r)=r^3(5r-2020)+r(228r-1800)+75<-660r+75<0 .
$$

The rational endpoints $\ell=2.111$ and $b=2.1111$ satisfy $`P(\ell)>0>P(b)`$. Hence the unique maximizer is the root $`r_*`$ between them. In particular $`\sqrt{D(\ell)}>13.928`$ and

$$
G(r_*)<
\frac{5-\ell}{5+\ell}\frac{(5b-1)^2}{5\ell^2+\ell+10+2(13.928)}
<0.596 .
$$

All finite decimals in these comparisons stand for exact rationals. Consequently $`V\ge V_*=52-10G(r_*)>46.04`$ for every design.

## 3. Attainment and the rational restriction

Set $`x_*=\sqrt{5(5+r_*)/(1+r_*^2)}`$ and $`u_*=(5-x_*)/r_*`$. The preceding bracket implies $`2.55<x_*<2.56`$ and $`1.15<u_*<1.17`$. Place $`D=(x_*,-u_*)`$ in the shifted coordinates. Use precisely $AD,BD,BC,CD$, with densities

$$
-\frac5x,\qquad \frac{5(5u-h)}{x(h+5u)},\qquad
\frac{2h}{h+5u},\qquad-\frac{10}{h+5u}
$$

at $`x=x_*,u=u_*`$. This is the breakpoint $`t_{AC}=0`$. All four densities are nonzero. The triangle $BCD$ is nondegenerate, $D$ is strictly below line $AC$ because $`5u>h`$, and $A,B,D$ are noncollinear. The only disjoint-endpoint pair $AD,BC$ lies in the disjoint regions $`y<0`$ and $y\ge0$. Thus there are no overlaps, extra node incidences or crossing joints. Equality holds throughout the bound.

For rational $x,u$ sufficiently close to $`x_*,u_*`$ the same formulas give rational densities and a feasible layout, and volumes approach $`V_*`$ by continuity. Conversely, equality requires $`r=r_*`$, but a rational root of the monic integer polynomial $P$ would be an integer. The bracket excludes integers. No rational layout attains $`V_*`$. The limiting statement uses unrestricted rational precision. The impossibility of beating the proposed threshold needs no limiting construction.

## Reproduction and sources

Run the companion script with Python 3.9 or later.

~~~sh
python3 -IS verify.py
~~~

It checks the scalar identities by exact polynomial comparisons, isolates the root using rational bisection, encloses the optimum by integer square roots, and verifies the example. The derivation of the global bound is above. For an independent feasibility and threshold test, use the [pinned package](https://github.com/yuema137/physics-commons-tasks/tree/df5bca211c435c2e3e1af9bd97708b49a1cb4e97/tasks/michell-joint-limited) by Yue Ma and run its verifier against the example directory.

~~~sh
python3 verifier/check.py /path/to/example
~~~

The official checker reports a valid four-joint truss, zero crossings, the interval $`[46.041410610247,46.041410610248]`$, and a false improvement flag at four joints. The proof establishes that the scored target at four joints is infeasible.

The geometry, load, objective, joint rules and threshold are those of [issue 1774](https://github.com/OpenRSI-Foundation/physics-commons/issues/1774) and its pinned task. The published comparison cited there is H. Fairclough and M. Gilbert, [Layout optimization of simplified trusses using mixed integer linear programming with runtime generation of constraints](https://doi.org/10.1007/s00158-019-02449-7), Table 2. The proof and example here were derived from equilibrium and the problem parameters.
