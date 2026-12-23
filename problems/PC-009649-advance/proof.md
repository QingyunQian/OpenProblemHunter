# A positive PPT irreversibility gap at every fixed isotropic fidelity in high dimension

[PC-9649](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9649) · [Prior result #4221](https://github.com/OpenRSI-Foundation/physics-commons/issues/4221) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/37aeadbf21f614cb9e0e220781df0245c6181c53/problems/PC-009649-ppt-irreversibility)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

In nats, for every fixed 0<F<1 the PPT yield of isotropic states is F ln d − h(F) + O(1/d). The liminf of cost minus yield is at least F ln 2 − [(1+F)ln(1+F)+(1−F)ln(1−F)]/2, strictly positive. We give a finite-dimension test as well. This treats fixed interior fidelities, not just vanishing noise. It does not classify arbitrary states.

## Argument

Fix $P=\Phi_d$, $F=\operatorname{Tr}P\rho$, $q=1-F$. Rates here are in nats, divide by $\ln 2$ for ebits. We build on the polynomial method of [#4221](https://github.com/OpenRSI-Foundation/physics-commons/issues/4221) and the equal-modulus circle and dual argument of [#5288](https://github.com/OpenRSI-Foundation/physics-commons/issues/5288) for two qubits (see [review #5316](https://github.com/OpenRSI-Foundation/physics-commons/issues/5316)). The new ingredients are a shrinking arcsine certificate in arbitrary dimension, its optimized limit and a two-sided high-dimensional distillation calculation. For PPT distillation background see [Lami](https://arxiv.org/abs/2610.12454).

## Cost for any state with the specified overlap

For any $a>0$ define
$$
 B_d(a)=\ln(2d/a)+\tfrac12\ln(1+4a^2/d^2).
$$
We claim that
$$
 C\ge \ln d-\ln((1+\sqrt{1+a^2})/2)-q B_d(a).
$$
Suppose a completely PPT-preserving channel converts rank M maximal entanglement to $\omega$ close in trace distance to $\rho^{\otimes n}$. Put $G(z)=\operatorname{Tr}\omega[P+z(I-P)]^{\otimes n}$. This has nonnegative coefficients summing to one and $G'(1)/n\to q$ by the bounded fractional count observable. The partially transposed output has trace norm at most M by trace-norm contraction. For $s=i(1+z)/(1-z)=x+i$ we have $z=x/(x+2i)$, and the transposed local test has eigenvalues $(x\pm2i/d)/(x+2i)$. Thus on this line
$$
 u(z)=-n^{-1}\ln|G(z)|\ge \tfrac12\ln((x^2+4)/(x^2+4/d^2))-(\ln M)/n .
$$

Use the arcsine probability law $\mu$ of $x=(2a/d)\cos\theta$ for $\theta$ uniform on $[0,\pi]$. Its half-plane Green potential with sources at $x+i$ is
$$
 V(s)=\int\ln|(s-x+i)/(s-x-i)|\,d\mu(x).
$$
On the support, at $s=y+i$, the log numerator is at most $\ln2+\tfrac12\ln(1+4a^2/d^2)$ and the integrated log denominator equals $\ln(a/d)$. This last equality is the arcsine log potential identity, obtained by factoring $\cos\phi-\cos\theta$ into two sines and integrating. Thus $V\le B_d(a)\operatorname{Im}s$ there and throughout the upper half-plane by the maximum principle. The potential is continuous even at the endpoints since intervals of length l have mass $O_a(\sqrt{dl})$, and it tends to zero at infinity.

In disk coordinates the Green kernel is $\ln|(1-\bar w z)/(z-w)|$ and $\operatorname{Im}s=(1-|z|^2)/|1-z|^2$. Factor G into its interior Blaschke factors and the zero-free remainder. Then u is the sum of interior Green kernels divided by n and a nonnegative harmonic function H. For a zero w the radial slope at 1 of its kernel is $(1-|w|^2)/|1-w|^2$, hence the integral of that kernel against the pulled-back law is bounded by this slope times $B_d(a)$ by symmetry. For H use its positive Poisson representation. Each boundary Poisson kernel at $\zeta\ne1$ satisfies the same integral bound with slope $2/|1-\zeta|^2$, by taking limits of Green kernels with source tending radially to $\zeta$ and dividing by distance to the circle. The law has compact interior support. An atom at 1 is excluded by finite slope. Fatou bounds the integrated slopes by the radial slope of H, where slope means the limit of value at r divided by $1-r$. Consequently $\int u\,d\mu\le B_d(a)G'(1)/n$. Finally the log-ratio lower bound integrates to at least $\ln d-\ln((1+\sqrt{1+a^2})/2)-(\ln M)/n$, using the average of $\ln|1+ia\cos\theta|$ (factor into a constant times two linear circle factors of root modulus greater than one). This proves the claim.

## Yield on the isotropic line

Let $\rho=FP+q(I-P)/(d^2-1)$ and $F>1/d$. The same state with F replaced by $1/d$ is PPT. Binary testing against it at the output and data processing give
$$
 D\le F\ln d-h(F)-q\ln(1-1/d)
$$
since a PPT state passes the rank M Bell test with probability at most $1/M$. Here h denotes binary entropy in nats.

For a lower bound let T project onto strings of local tests $P,I-P$ with at least $n(F-\delta)$ successes. Its acceptance tends to one. The channel measuring T and preparing $\Phi_M$ on success and $(I-\Phi_M)/(M^2-1)$ otherwise is completely PPT-preserving whenever $\|T^\Gamma\|_\infty\le1/M$. Indeed taking the two swap sectors after conjugating by partial transpose gives positive measurement coefficients proportional to $I\pm M T^\Gamma$. By the triangle inequality
$$
 \|T^\Gamma\|_\infty\le\sum_{k\ge n(F-\delta)}
 \binom nk d^{-k}(1+1/d)^{n-k}.
$$
The type exponent decreases above $1/(d+2)$. Sending $\delta$ to zero therefore gives $D\ge F\ln d-h(F)-q\ln(1+1/d)$, with negative rates replaced by zero.

## Strict gap

Take $a=\sqrt{1-F^2}/F$. Subtracting the upper yield bound from the cost lower bound gives exactly the advertised limiting lower bound plus
$$
 q\ln(1-1/d)-\tfrac q2\ln(1+4a^2/d^2).
$$
The limiting expression vanishes at 0 and 1 and has second derivative $-1/(1-F^2)$. This proves strict irreversibility for all sufficiently large d uniformly on compact interior F intervals. For example F equal to one half already gives a positive finite certificate at d equal to 8. These are independent asymptotics in dimension after taking each operational blocklength limit.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
