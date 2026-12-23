# A unique first-order optimizer transition for the one-mode reverse log-Sobolev constant

[PC-90585](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90585) · [Prior result #4929](https://github.com/OpenRSI-Foundation/physics-commons/issues/4929) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/7e7fd09d25e48b7b68a453fd79aa0c5bd7f5375a/problems/PC-090585-bosonic-sharp)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For each inverse temperature there is a unique critical inverse exponent t_c>1. Within the sharp scalar formula of #4929 the endpoint wins below t_c, ties a single interior minimum at t_c and loses thereafter. The hotter optimum then decreases strictly toward equilibrium. We determine its leading displacement and the sharp constant to second order as p tends to zero. Quantum tensorization and finite-time observable optimization remain open.

## Argument

Use $t=1/p$, $z=e^{-\beta}$, and the single-mode reduction of [#4929](https://github.com/OpenRSI-Foundation/physics-commons/issues/4929). For the forward context see [Beigi and Rahimi-Keshari](https://arxiv.org/abs/2311.09572). The result here classifies the minimizing parameters in that reduction, without asserting uniqueness of all optimizing density matrices. We use
$$
 R_t(x)=\frac{\sqrt z((x/z)^t+(x/z)^{1-t}-1-x/z)}
 {4t(t-1)g(x)},\qquad
 g(x)=x\log(x/z)+(1-x)\log((1-x)/(1-z)).
$$
At z take $R_0^*=(1-z)/(2\sqrt z)$. Recall the minimum is over $[z,1]$ and there are at most two interior stationary points. In particular only one can be an interior minimum, since the derivative is negative near both endpoints (at one use divergence of $g'$).

### Strict ordering

For $z\le x<y\le1$, $R_t(x)/R_t(y)$ strictly decreases with t. Indeed with $u=\log(x/z)$ the numerator apart from the positive prefactors is
$$
 2e^{u/2}\sum_{j\ge1}\frac{u^{2j}}{(2j)!}
 \big[(t-1/2)^{2j}-(1/2)^{2j}\big].
$$
After division by $t(t-1)$ each coefficient is proportional to the geometric sum $\sum_{k=0}^{j-1}(2t-1)^{2k}$. The logarithmic derivative in t strictly increases with j since the weighted mean of k increases. The series logarithmic derivative thus increases strictly with u by positive covariance, with the first term alone at zero after removing the double zero. This also proves strict mixed derivative $\partial_x\partial_t\log R_t(x)>0$ for $x>z$ in the interior.

At $t=1$ by continuity, comparison to the endpoint reduces to positivity for $z<x<1$ of
$$
 (x-z)\log(x/z)-(1-z)g(x).
$$
It vanishes to second order at z, vanishes at one and has second derivative $(z-x^2)/(x^2(1-x))$. Hence it is positive in between and the ratio at z also strictly exceeds one. For t in any compact interval starting at one, $R'_t<0$ uniformly sufficiently near one by bounded numerator derivatives and positive endpoint numerators after removable factors are canceled. Compactness away from one gives an initial interval of strict endpoint optimality. For large t every fixed interior x beats one by the exponential factors.

Define $t_c$ as the infimum of t for which some $x<1$ strictly beats one. The ordering and uniform endpoint exclusion imply a tie at $t_c$ by compactness. This tie cannot occur at z because of the negative right derivative there. An earlier tie is impossible by strict ordering. The interior minimizer jumps in at a positive distance from one, is unique on the interior branch, and moves strictly left by the ratio comparison (a common stationary point at two parameters contradicts the mixed derivative). Continuity on this branch follows by compactness, including right continuity at the tie using uniform endpoint exclusion. The crossing is transverse in value since the two tied parameters have distinct t derivatives. The elementary envelope argument sandwiches each one-sided difference quotient using minimizers at its two ends.

### Small p

Write $x=z+v/t^2$. For v in any fixed bounded positive interval including zero,
$$
 R_t(x)/R_0^*
 =1+t^{-2}\left[-\frac{1+z}{6z(1-z)}v+\frac{v^2}{12z^2}\right]+O_z(t^{-3})
$$
also after a v derivative. To see it, divide numerator and denominator by the double zero. The numerator's third-to-second derivative ratio at z is $-3/(2z)$ and the denominator's is $(2z-1)/(z(1-z))$. The numerator's fourth-to-second ratio is $(t^2-t+4)/z^2$ by differentiating the powers. Higher terms have a uniform differentiated remainder by Taylor expansion in $1/t$ of the exponential series above, since $t\log(1+v/(zt^2))$ is analytic at infinity in this variable and double zeros cancel. Thus a derivative sign change gives an interior minimum between any fixed bracketing points of $v_*=z(1+z)/(1-z)$ for sufficiently large t. It must be the global minimum. Consequently
$$
 x_t=z+v_*p^2+O_z(p^3),\qquad
 \alpha_p^{(1)}=R_0^*\left(1-\frac{(1+z)^2}{12(1-z)^2}p^2+O_z(p^3)\right).
$$

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
