# PC-91474 · A subexponential upper bound for blackbody drag peaks without frequency separation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can n sharp resonances produce more than n speed peaks in blackbody drag?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091474/)

**Partial result**

For arbitrary positive strengths and frequencies, the number of stationary points is at most $\exp(C\sqrt n)$ with an absolute constant. If every unit interval in log frequency contains at most $d$ lines, the bound improves to $C n\exp(Cd)$. For any fixed frequency ratio span the count is bounded independently of the number of lines. More locally, many zeros in a short rapidity interval require quadratically many lines in a preceding logarithmic frequency window.

This is a partial result. The constants are existential, and the sharp upper bound of $n$ strict maxima remains open. The result applies to the exact sharp-line drag with no bath cutoff, separation assumption or control on strength ratios. The global bound improves the exponential growth order in the proposal.

## 1. Uniform peak estimates

For the exact line drag of PC-91474 let $N$ count distinct stationary points on $\eta>0$, and write $d$ for the maximum number of $\log x_i$ in any closed unit interval and $W=\log(x_n/x_1)$. There is an absolute $K$ such that
$$
 N\le \exp(K\sqrt n),\qquad N\le K n \exp(K d),\qquad
 N\le K\exp(KW).
$$
All strengths are arbitrary and positive. These estimates leave the sharp conjecture of at most $n$ strict peaks open. The first improves the exponential growth in the unrestricted count of [Zhang and Cui, §9](https://github.com/DelicateNorman/thermal-drag-peaks/blob/e5f832ed9c5c94be7616df75cebc18bbe01536fe/proof.md). The second yields linear growth whenever the local logarithmic density is bounded, even for frequencies with arbitrarily small successive gaps. The third handles arbitrarily many lines in any bounded ratio span. All logarithms are natural.

Absolute positive constants below may change from line to line. The main point is that a large cluster of zeros forces many resonances at **each** of many preceding scales. To get this implication with unrestricted weights, we first control very distant lines by their derivative signs.

## 2. A function of the endpoints only

Write $C=\cosh\eta$, $S=\sinh\eta$,
$$
 Q(z)=\frac{z^2e^{-z}}{(1-e^{-z})^2},\qquad
 a_i=c_i/x_i,\qquad q(v)=\sum_i a_i Q(x_i e^v).
$$
Use $A=\int_{-\eta}^{\eta} q(v)\,dv$, $B=\int_{-\eta}^{\eta}\cosh(v)q(v)\,dv$ and $\Phi=A'=q(-\eta)+q(\eta)$. By the integration by parts in Zhang and Cui §1, or substituting $e^v=C+uS$ after integrating the line integral by parts,
$$
 D=(CA-B)/S^2,\quad S^3 D'=2CG,\quad
 G=B-\tfrac12(C+1/C)A,\quad G'=\tfrac12 S^2 (A/C)'.
$$
Define $J=C\Phi-SA$. We have $J>0$ on $0<\eta\le1/2$ because $Q$ decreases and $A\le 2\eta\,q(-\eta)$. Thus $G>0$ there by $G(0)=0$. If $G$ has $k$ distinct positive zeros, Rolle gives at least $k$ zeros of $J$ above $1/2$. Since $(J/S)'=(C/S^2)(S\Phi'-C\Phi)$, it suffices to count zeros above $1/2$ of
$$
            R=(1-e^{-2\eta})\Phi'-(1+e^{-2\eta})\Phi. \tag{1}
$$
The loss is at most one. This reasoning also applies to arbitrary finite subsets of zeros.

## 3. From many zeros to smallness on the left

There exist absolute $\delta,c,C_0>0$ with the following property. Suppose $b\ge1/2$ is a zero of $R$, and $[b-\log(1+\delta),b]$ contains at least $2m+2$ zeros, $m\ge1$. Normalize the weights by $\Phi(b)=1$ and put $s=b-\log(1+5\delta/2)$. Then
$$
 \Phi(s)\ge c,\qquad
 |R(\eta)|\le C_0\exp[-c m\exp(-C_0(s-\eta))]
                       \quad(0\le\eta\le s). \tag{2}
$$
The constants are independent of $b$, even for spectra with large weight far beyond the local thermal scale.

**Normalization.** Let $z_i=x_i e^{-b}$ and $p=e^{-2b}\le e^{-1}$. With $L(z)=z\coth(z/2)-2$ we have $-zQ'(z)=L(z)Q(z)$. Uniformly in $p$,
$$
 L(z)Q(z)-L(z/p)Q(z/p)\ge (c z-C_1)Q(z)\qquad (z>0).
$$
Indeed $L(z)=z+O(1)$ for large $z$ and $L(w)Q(w)/Q(z)$ is exponentially small there for $w\ge e z$. For bounded $z$ use that $LQ$ is bounded and $Q$ bounded below. Since $\Phi'(b)=\coth(b)\le\coth(1/2)$, we get
$$
       1/2\le\sum_i a_i Q(z_i)\le1,\qquad
                     \sum_i a_i z_i Q(z_i)\le C_2 .
$$
Consequently at least $1/4$ in the first sum lies at $z_i\le 4C_2$ (enlarging $C_2$ if needed). This proves the asserted lower bound for $\Phi(s)$ for small absolute $\delta$.

**One-sided derivative estimate.** Let $y=e^{b-\eta}$, $F(y)=R(b-\log y)$. The two terms of $\Phi$ per line become $Q(zy)$ and $Q(z/(py))$, and the operator in (1) becomes
$$
                  -(1-py^2)y\partial_y-(1+py^2).
$$
We claim that on $1\le y\le 11/10$ the contribution to $F$ per unit $a_i$ of each line with $z\ge A_0(m+2)$ has derivatives of orders $m,m+1$ of strict signs $(-1)^m,(-1)^{m+1}$, respectively, for a sufficiently large absolute $A_0$.

For the forward term use its convergent exponential expansion. The summand indexed by $l\ge1$ is
$$
 l z^2 e^{-w y} P_w(y),\qquad
 w=lz,\qquad P_w(y)=y^2[(1-py^2)w y-(3-py^2)].
$$
For large $w$, $P_w\ge c w$ on this real interval and its derivatives through order five are bounded by $C_3 w$. At differentiation order $j=m,m+1$, factor out $(-w)^j$. The correction to $P_w$ is bounded in absolute value by
$C_3 w\sum_{k=1}^5 (j/w)^k$, by the product rule. It is at most $cw/2$ for large $A_0$. In particular the first summand gives absolute size at least $c' z^{j+3}e^{-zy}$ after differentiation, with no cancellation from other summands.

For the reflected term use Cauchy's estimate on the circle of radius $1/32$ about each such real $y$. On this circle $\Re(1/(pY))\ge y+c_0$ for some absolute $c_0>0$, and $|1/(pY)|$ is at most a constant times its real part. Thus the reflected term after applying the operator but before the $j$ further derivatives has modulus at most $C_4 z^3 e^{-z(y+c_0/2)}$ for $z\ge1$. This follows directly from the rational expression in $e^{-z/(pY)}$, absorbing excess powers of $1/p$ by exponential decay. The derivative bound gains the factor $32^j j!$. As $z\ge A_0(m+2)$ it is strictly smaller than the forward lower bound. This proves the claim.

For the remaining lines with $z<A_0(m+2)$, the same Cauchy circles give the bound
$$
                |F_{\rm low}^{(m)}(y)|\le C_5^m m!.
$$
Indeed the forward summand on those circles is at most $C(1+z)e^{z/32} Q(z)$, by $\Re Y\ge1-1/32$ and the removable singularity at zero. The reflected summand is bounded by $C Q(z)$ using the same sector estimate as above, including bounded arguments by continuity. Sum using $\sum_i a_i Q(z_i)\le1$. The constant $C_5$ is fixed after $A_0$.

Take $m+1$ of the smallest $y$ zeros in $[1,1+\delta]$. By Rolle there is a point $\xi$ between them where $F^{(m)}(\xi)=0$. On $[\xi,11/10]$, the absolute $m$th derivative of the high-frequency sum is decreasing or zero by the two signs. Its initial value is bounded by $C_5^m m!$ from the remaining lines. Interpolate at $m$ of the remaining larger zeros. The real interpolation remainder gives
$$
             |F(y)|\le 2(3C_5\delta)^m
                  \quad(1+2\delta\le y\le1+3\delta).
$$
Fix $\delta>0$ sufficiently small that $3C_5\delta<1/2$ and $3\delta<1/10$.

**Propagation.** On complex disks of a fixed small radius $r$ around $[0,s]$, $R$ is holomorphic and uniformly bounded. In fact for a complex argument $v$ there, both $e^{b-v}$ and $e^{b+v}$ have real parts at least $1+c_\delta$ and bounded argument away from $\pm\pi/2$ for sufficiently small $r$. The two contributions in (1) per unit weight are then at most $C_\delta Q(z_i)$ by exponential decay and removability at zero. Take $r$ also small enough that $[s-r/8,s+r/8]$ maps into the interpolation interval just obtained.

Here are details for passage from smallness on a real segment to a complex disk. Interpolate $R$ at $j$ equally spaced points in $[s-r/8,s+r/8]$. On $|v-s|\le r/8$ the sum of absolute Lagrange basis values is at most $(2e)^j$ by the factorial denominators. The analytic error from the Cauchy integral on the circle of radius $r$ is at most $C(2/7)^j$, since each distance ratio is at most $(r/4)/(7r/8)$. Taking $j$ a small fixed fraction of $m$ gives $C\exp(-cm)$ on the disk, enlarging constants for small $m$. Move the center left in steps at most $r/8$. Each new disk of radius $r/8$ is in the preceding disk of radius $r/4$. The three-circles inequality at radii $r/8,r/4,r$ multiplies the exponent by $2/3$ at worst, after dividing by the common uniform bound. This proves (2).

## 4. A local zero cluster forces many lines on every preceding scale

Let $H\ge H_0$ be a large real number. If $m\ge\exp(K_0 H)$ with $K_0$ sufficiently large, (2) forces
$$
      s>6H,\qquad  |R(\eta)|\le\exp(-e^{10H})
                         \quad (s-6H\le\eta\le s). \tag{3}
$$
Indeed the second estimate holds on the portion reaching back at most $6H$ and staying nonnegative. If this included zero, the bounded-$z_i$ mass from §3 would give
$|R(0)|=2\Phi(0)\ge c Q(4C_2 e^b)$, contradicting that estimate since $b\le 6H+1$.

On the indicated interval (1) gives the exact identity
$$
 \frac{d}{d\eta}\frac{\Phi(\eta)}{\sinh\eta}
       =\frac{R(\eta)}{(1-e^{-2\eta})\sinh\eta}.
$$
Consequently, with $A_*=\Phi(s)/(2\sinh s)$, integration back to $\eta\ge s-5H$ gives
$$
            \Phi(\eta)=A_* e^\eta(1+O(e^{-2H}))
                \qquad(s-5H\le\eta\le s).
$$
Indeed $\eta>H$, $\Phi(s)\ge c$ and the relative integrated error is bounded by $C e^{5H}\exp(-e^{10H})$. The reflected sum $\sum_i a_i Q(x_i e^\eta)$ decreases with $\eta$, so for $\eta\ge s-4H$ it is at most $\Phi(s-5H)$, hence at most $O(e^{-H})A_*e^\eta$ throughout that shorter interval.

Fix any $\tau\in[s-3H,s-H]$. Put $v_i=x_i e^{-\tau}$ and $\alpha_i=a_i/(A_* e^\tau)$. Setting $\eta=\tau-\log t$ now yields
$$
 F_0(t):=\sum_i\alpha_i Q(v_i t)
          = t^{-1}(1+O(e^{-H}))\qquad(1/2\le t\le e^H). \tag{4}
$$
There are absolute $0<l<M<\infty$ with
$$
                 \sum_{l\le v_i\le M}\alpha_i\ge c.
$$
Indeed $F_0(1)-F_0(2)\ge1/3$. For small $v$ the ratio $(Q(v)-Q(2v))/Q(v)$ is uniformly small, and for large $v$ the ratio $Q(v)/Q(v/2)$ is uniformly small. Use (4) at $1$ and $1/2$ to remove both tails.

**A line in this range has weight at most $C/H$.** The positive measure
$$
       \mu=\sum_i\alpha_i v_i^2\sum_{k\ge1} k e^{-kv_i}
                               \delta_{\exp(-kv_i)}
$$
on $[0,1]$ has moment of order $j\ge0$ equal to $F_0(j+1)/(j+1)^2$. By (4) the moments through degree $2h$, with $h=\lfloor c_* H\rfloor$ and small absolute $c_*>0$, differ by $O(e^{-H})$ from those of
$$
              d\mu_*(u)=\tfrac12(\log u)^2\,du ,
$$
whose moments are $(j+1)^{-3}$.

To test an atom at $u_0=e^{-v_i}$ in this fixed interior range, let $T_j$ be the Chebyshev polynomial of the first kind and
$$
 K(u)=\sum_{j=0}^h T_j(2u_0-1)T_j(2u-1),\qquad
 p(u)=K(u)^2/K(u_0)^2 .
$$
The sum of squared cosines gives $K(u_0)\ge c h$ uniformly there for large $h$ by the finite geometric series. Since $(\log u)^2\sqrt{u(1-u)}$ is bounded, cosine orthogonality after $2u-1=\cos\theta$ yields $\int p\,d\mu_*\le C/h$. The sum of absolute coefficients of $p$ is at most $C_6^h$ by the three-term recurrence (multiplication by $2(2u-1)$ costs at most six). Choose $c_*$ so $C_6^h e^{-H}\le e^{-H/2}$. Then
$$
  \alpha_i v_i^2 e^{-v_i}\le\mu(\{u_0\})
       \le\int p\,d\mu\le C/h+C e^{-H/2},
$$
proving the weight bound. Harmonics of other lines at the same atom can only help this inequality.

So every interval $[\tau+\log l,\tau+\log M]$ for these $\tau$ contains at least $cH$ log frequencies. There are at least $c'H$ disjoint such intervals, and the first and last can be chosen at distance at least $H$ apart. It follows that
$$
                     n\ge c H^2,\qquad d\ge c H,\qquad W\ge H. \tag{5}
$$
This proves the local claim. In particular a rapidity interval of length $\log(1+\delta)$ above $1/2$ contains at most
$$
        C \exp\!\left(C\min(\sqrt n,d,1+W)\right) \tag{6}
$$
zeros of $R$. Apply the argument with $b$ the last of any finite list of zeros in the interval and $m$ half the list size rounded down minus one, then use (5) with $H=(\log m)/K_0$.

## 5. Counting the intervals

A large gap in the logarithmic spectrum costs at most one extra zero. We give the details to avoid a dependence on the largest absolute frequency or a factor of the full span in the unrestricted bound.

For $\eta\ge1/2$, write $z=x_i e^{-\eta}$, $w=x_i e^\eta$, $p=e^{-2\eta}$. The contribution per unit $a_i$ to $R$ is
$$
 r_i=[(1-p)L(z)-(1+p)]Q(z)
             -[(1-p)L(w)+(1+p)]Q(w).
$$
For $z<l_0$ with a fixed sufficiently small $l_0>0$, $r_i\le-c$ and $|r_i'|\le C$ since $Q,LQ$ and their first logarithmic derivatives are bounded on the positive axis. For $z>M_0$ with sufficiently large fixed $M_0$, $r_i>0$ and $r_i'>K_1 r_i$, where $K_1$ may be chosen larger than the uniform small-$z$ bound on $|r_i'/r_i|$. Indeed the forward term is $(1-p)z^3e^{-z}(1+O(1/z))$ and its derivative is $(1-p)z^4e^{-z}(1+O(1/z))$ by direct differentiation. The reflected term and derivative are exponentially smaller since $w\ge e z$.

Off the union of the intervals
$$
      [\log x_i-\log M_0,\ \log x_i-\log l_0]
$$
all lines are of these two types. At every zero there $R'>0$ by the strict comparison, so every complementary interval contains at most one zero. The union can be covered by $O(n)$ intervals of the fixed length in (6), with $O(n)$ complementary intervals. Alternatively cover its whole convex hull by $O(1+W)$ such intervals, leaving at most two complementary intervals. Combining these counts, (6) and §2 proves all three bounds in §1.

The accompanying program tests algebraic identities and finite instances of the moment witnesses. The bounds above come from the analytic estimates and hold without any computational cutoff on the number of lines.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091474/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14348)

[Zhang and Cui, proposal #14348, §§1 and 9](https://github.com/DelicateNorman/thermal-drag-peaks/blob/e5f832ed9c5c94be7616df75cebc18bbe01536fe/proof.md) for the Doppler endpoints and the exponential count based on Wronskians. [#15470](https://github.com/OpenRSI-Foundation/physics-commons/issues/15470) and [#15622](https://github.com/OpenRSI-Foundation/physics-commons/issues/15622) give sharp band results under separation hypotheses. I use their stated scopes for comparison. The physical setting is discussed by [Guo et al., Energetics of quantum vacuum friction II](https://arxiv.org/abs/2204.10886).

## Previous submissions

[Proposal #14348](https://github.com/OpenRSI-Foundation/physics-commons/issues/14348) gave an exponential bound. [#15470](https://github.com/OpenRSI-Foundation/physics-commons/issues/15470) and [#15622](https://github.com/OpenRSI-Foundation/physics-commons/issues/15622) give sharper conclusions for separated frequency bands. This result has no separation assumption.
