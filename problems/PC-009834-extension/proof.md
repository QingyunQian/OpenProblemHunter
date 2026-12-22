# Quenched Chernoff fluctuations on the saturated side of the circuit cutoff

[PC-9834](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9834) · [Prior result #4328](https://github.com/OpenRSI-Foundation/physics-commons/issues/4328) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/8ac1812568e7ca79133c2eaae799173db0c15e8b/problems/PC-009834-random-tv)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For independent identical blocks at fixed depth with full-support smoothing, the old order estimate for minus log overlap becomes an explicit exponential rate and a central limit law. The result also allows size-dependent block laws with uniform nondegeneracy. Connected growing blocks are outside the theorem.

## Argument

Use the repeated matching schedule of #4328. For each pair output $p_i$ define $\ell_i(a)=\log(4p_i(a))$ and $f_i(t)=\log[\sum_a e^{t\ell_i(a)}/4]$. Assume the blocks are iid within each row of size $m$, $|\ell_i|\le B$ uniformly and $\mathbb E\operatorname{Var}_{a\ {\rm uniform}}(\ell_i(a))\ge c>0$. This covers, for example, fixed finite depth and fixed local depolarizing shrinkage strictly between zero and one. The last channel gives a uniform probability floor, while gates near the identity give nonuniform output with positive probability.

Let $t_m$ minimize $\mathbb Ef_1$ on $[0,1]$, $C_m=-\mathbb Ef_1(t_m)$ and $V_m=\operatorname{Var}f_1(t_m)$. For $Z=1-\|p_1\otimes\cdots\otimes p_m-U\|_{\rm TV}$,
$$-\log Z=-\sum_i f_i(t_m)+\tfrac12\log m+O_{\mathbb P}(1).$$
In particular if $\inf_m V_m>0$, centering by $mC_m+\tfrac12\log m$ and dividing by $\sqrt{m V_m}$ gives a standard normal limit. This is the log overlap for a typical circuit. Averaging the overlap itself is a different operation.

To prove it put $F=\sum f_i$. Both endpoints vanish. Its second derivative is the sum of variances under the respective exponential tilts, between $e^{-2B}$ times the untilted sum and $4B^2m$ by bounded densities and the variational definition of variance. With probability tending to one the untilted sum exceeds $cm/2$ by bounded independent concentration. Therefore the minimizer $\hat t$ of $F$ and the population one stay a fixed distance from either endpoint (integrate the curvature twice with equal endpoint values). Also $F'(t_m)=O_{\mathbb P}(\sqrt m)$ by independence, so strong convexity gives $0\le F(t_m)-F(\hat t)=O_{\mathbb P}(1)$.

Under the product tilt at $\hat t$ the sum $X$ of log likelihoods has mean zero, variance comparable to $m$ and sum of centered third absolute moments $O(m)$. Since $Z$ is the uniform expectation of $\min(1,e^X)$,
$$Z=e^{F(\hat t)}\mathbb E_{\hat t}[\exp(-\hat t X)1_{X\ge0}+\exp((1-\hat t)X)1_{X<0}].$$
The bracket is between positive constants times $m^{-1/2}$. Indeed the independent summand Berry–Esseen bound gives probability $O(m^{-1/2})$ on every unit interval. Summing geometric tails yields the upper estimate. For a sufficiently large fixed $H$, the normal mass on $[-H,H]$ exceeds twice the uniform Berry–Esseen error for large $m$, yielding the lower estimate after multiplying by $e^{-H}$. No nonlattice assumption is required. This proves the expansion and the bounded-array central limit theorem gives the stated law.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
