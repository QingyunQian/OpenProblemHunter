# Tail variance and a sharper depolarizing exclusion at 0.153355

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** The [preceding entropy and rate inequalities](../proof.md) hold throughout $0<p\le 153355/10^6$ with the same $\eta=10^{-8}(2/5)^{w-1}$. In particular, $p_c\ge0.153355$. This is a partial result. It leaves the actual transition, equality there and the general Pauli classification open.

We use the notation, hypotheses and dependencies of the [preceding proof](../proof.md). Start at the new $p$, switch at $v=1.96301$ and change only the choice of $\theta,\Delta$ on $1.30\le v<1.90$ and the mesh. The old high-region controls remain within the same allowed starting and switching cells. The proof uses three more estimates.

## Keeping the variance of the lighter letters

Write $m_1,m_2,m_3$ for the three lighter prior weights,
$$
 e=\sum_i m_i^2/B^2,\qquad t=e-1/3,\qquad 0\le t\le2/3,
 \qquad q=(3-s)/(3+s).
$$
As before a point mass costs zero and may be omitted. With $k=2b^2(\lambda-x)/F$ let $\kappa=1+z^2-k>0$. We claim
$$
 -\mathcal E_b/B\ \ge\ s\,W(s)+F\kappa t,\qquad
 W(s)=\frac{2F}{3(3+s)}\,\frac{D_0(q)}{(1-q)^2}.                \tag{6}
$$
Here $D_0(q)$ is the equal-tail function defined immediately before (3). The new term is the cost of uneven tails.

In the [tail equalization of Shi, round 26](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0026/sharp-prior/report.md) specialize the tangent parameter to zero. For the lightest and heaviest of the three lighter coordinates $l\le h$ the derivative difference of $U=\mathcal E_b/F$ is bounded below by
$$
 U_l-U_h\ge2\int_0^{(h-l)/(h+l)}
 \left[\frac{1}{1-u^2}+\frac{z^2}{1-z^2u^2}
                  -\frac{k}{1-b^2u^2}\right]du
 \ge 2\kappa\frac{h-l}{h+l}.
$$
The first inequality uses the mixed-derivative sign in that proof to lower the other two coordinates to $l,h$ after differentiation. The second retains the constant coefficient, using $kb^2<1$ for the remaining coefficients. Integrating until the pair is equal increases $U$ by at least $\kappa(h-l)^2/(2(h+l))$. The sum of squares decreases by $(h-l)^2/2$. Since $h+l\le B$, iteration to equal tails increases $U$ by at least $\kappa B(e-1/3)$. We may keep the original largest coordinate fixed throughout and use continuity for zero weights. Substitution of the equal-tail value proves (6).

## Integrating the second derivative

Set $Q(q)=D_0(q)/(1-q)^2$. For clarity, Taylor integration from the vertex $1$ uses the identity
$$
 Q(q)=\int_0^1 u\,D_0''(q+(1-q)u)\,du
     =\int_0^1(1-u)D_0''(1-u(1-q))\,du .                        \tag{7}
$$
This follows from $D_0(1)=D_0'(1)=0$. The displayed integral in the cited round 26 pairs the weight of the second expression with the argument of the first. The correction preserves the convexity conclusion there, since $D_0''$ is convex and the weight is nonnegative. Also $Q'(0)=3Q(0)/2>0$, so $Q$ is increasing and $W(s)$ decreases.

The same one-variable formula in round 26 gives
$$
 D_0''(u)=\frac{2}{1+u}+\frac{(1-3z)^2}{2(2+(3z-1)u)}
 +\frac{3(1+z)^2}{2(2-(1+z)u)}
 -\frac{3k}{1-b^2u^2}.
$$
Apply Jensen separately on each quarter of the first integral in (7), under its linear weight. We obtain
$$
 Q(q)\ge \sum_{j=0}^3\frac{2j+1}{32}
 D_0''\left(q+(1-q)\frac{2(3j^2+3j+1)}{12(2j+1)}\right).        \tag{8}
$$

## Two upper bounds on the signed correction

Write $a_0=v^2$ and keep $M_j,\rho_j$ from the preceding proof. In the negative-output calculation there, the sum of squared opposite numerators across all intact signs is exactly
$$
 2B^2\left[a_0+(a_0^2-a_0+1)e\right].
$$
Similarly the three dominant binary pairs use $\sum m_i^2=e B^2$. Keeping these quantities and dropping the nonpositive linear binary term as before gives
$$
 (R+8zB)/B\le (c_0+c_1e)s,
$$
where
$$
 c_0=\frac{12a_0}{a_0+3},\qquad
 c_1=\frac{12(a_0^2-a_0+1)}{a_0+3}
                    +\sum_{j=1}^2\frac{6M_j\rho_j^2}{1+\rho_j}.
$$

We also have $\phi(X)\le3(1+X)/8$ and $|\phi(X)|\le8/15$ on $[-1,1]$. For the first, on the positive half use $X(1-X)\le1/4$ after factoring $1+X$. For the second, the positive maximum has $X^2=(6-\sqrt{21})/5$ between $.282$ and $.285$, so its square is at most $.285(1-.282)^2(3-.282)^2/4<(8/15)^2$. Each intact posterior sign has unconditional mean $z$. Each binary letter appears in three pairs. With the previous absolute bounds we conclude
$$
 (R+8zB)/B\le N(s)=8z+
 \min\left(8,\frac{9(1+z)(1+s)}{8s}\right)
 +(M_1+M_2)\min\left(6,\frac{8(1+s)}{5s}\right).
$$

## Selecting a common price

The new [integer certificate](check.py) uses prior cells $s\in[l,r]=[(h-1)/100,h/100]$, $1\le h\le300$. After dividing by $Bs$, conditions (6) and the two sign bounds imply it suffices to have
$$
 \theta\min\{c_0+c_1/3+c_1t,\,N(l)/l\}
 \le W(r)+\frac{F\kappa}{r}t \qquad(0\le t\le2/3).              \tag{9}
$$
Drop the second alternative if $l=0$. The certificate bounds the first affine expression and the cap from above, and the right hand affine expression from below. If the cap binds at $t=0$ check that point alone. Otherwise check $0$ and the earlier of $2/3$ and the point where the upper affine bound reaches the upper cap. This suffices by affinity before the crossing and monotonicity of the right hand side thereafter. At the second point round $t$ down in the right side and use the smaller of the two upper bounds at $2/3$ on the left. Minimize over cells to give one common $\theta<1/10$.

Apply (5) with this $\theta$, retaining only $\Delta\le 8z\theta/(3x)$ and the birth-ratio bound $u/a\le1.45$. The previous $3x\Delta B$ bound and (9) give (2). All sign comparisons apply to the mixture of live binary sites of the **actual** new schedule via the same two history bounds. No comparison of the signed remainder for two different trajectories is needed.

## Numerical comparison

The integration mesh has denominator $10^6$ and the price mesh denominator $4000$. All other rounding rules are in the [preceding verification note](../certificate.md). For each price cell use both endpoint bounds for $z,b,\lambda,T,d,F$ and $x$. Round $k$ up and $\kappa$ down. The upper bounds for $c_0,c_1$ use increasing functions of $a_0\ge1$ and the right endpoint. For (8) evaluate at the lower $q$ coming from $s=r$, and bracket each argument of $D_0''$ by adjacent grid values of spacing $10^{-17}$. Bound the three positive terms down and the magnitude of the last term up. An interval containing $1-3z=0$ gives zero for that numerator's lower bound. Only $Q$ needs monotonicity for this step. To cap $\Delta$ use the lower bound $\tanh(1.45a)\ge(v^{2.75}-1)/(v^{2.75}+1)$ with nested integer square roots.

The [reproduction procedure](../certificate.md) applies. Its wrapper runs both integrations. See also [the local-weight penalty](../penalty.md) for stronger constants at this same endpoint. In the temporary directory containing the checked schedule run the Python command with the absolute path to this directory's [check.py](check.py). The high-region schedule is unchanged.


On a remote CPU, an initial test of $0.153355$ at switch $1.96310$ left the line comparison short by $8813540493$ units of $10^{-17}$. The final switch $1.96301$ gave the [certified integers](checked.txt) at the same scale. In particular
$$
 P\le .43309786579157524,\qquad
 J\le .09085550837487756,\qquad
 m_*-P-J\ge .00000080023052888,\qquad
 d_*-2P-3J\ge .00000292150977492 .
$$
The history bound $J<.091$ and both margins for the $10^{-8}$ promotion hold. This proves the new endpoint by the same promotion and degradation argument. The gain over [Shi's endpoint](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/proof.md) is $0.00000326$ in total error probability.

We also replayed [Shi's round 26 sign certificate](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0026/sharp-prior/check.py) on the remote CPU. All five printed lower bounds agreed with [the recorded output](https://github.com/shiy1022/pc90483-depolarizing/blob/32e36a3cfa630e470a7671759de48cf1d97a43eb/submission/rounds/0026/sharp-prior/output.txt). The imported comparisons and their dependencies remain as specified in the preceding proof.
