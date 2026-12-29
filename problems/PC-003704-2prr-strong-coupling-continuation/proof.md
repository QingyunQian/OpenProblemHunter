# PC-3704 · Conditional logarithmic-mean transparency from a fixed elastic-strip energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3704) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12311#issuecomment-8178851251) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9d4fd3b56809820c14e8916f37490715f43c14d5/problems/PC-003704-2prr-strong-coupling-continuation)

## Conditional answer to the UV question

Here is a different argument. It uses a single fixed energy in the elastic strip and no fixed-angle scaling equation. In particular it needs neither a density of one sign, nor the discarded lemma about integrability with measure $du/u$, nor a left-cut principal-value interchange.

Use mass one and the 2PRR conventions of [Sec. 2.1](https://arxiv.org/abs/2601.22145). Write $T_t$ for the $t$ discontinuity divided by $2i$, and $\rho$ for the double discontinuity divided by $(2i)^2$. Assume the once-subtracted representation with its finite-energy discontinuity formula and the Mandelstam equation, real analyticity, crossing, and partial-wave unitarity. In detail we use
$$
 A(t):=T_t(0,t)=16\pi\sum_{J\ {\rm even}}(2J+1)\operatorname{Im}f_J(t),\qquad
 2\operatorname{Im}f_J(t)\ge\sqrt{1-4/t}\,|f_J(t)|^2.
$$
We require convergence at the forward point (or the same positivity lower bounds by a forward limit). In addition assume:

1. $A$ is bounded for large $t$. Choose one $s\in(4,16)$ such that $F(t)=T_t(s+i0,t)$ is locally bounded for $t\ge4$, including at threshold.
2. For this fixed $s$, $\int_4^\infty|\rho(x,t)|dx/x^2\to0$ as $t\to\infty$. On some closed neighborhood $I=[s-d,s+d]\subset(4,16)$ the $C^\alpha(I)$ norm of $\rho(\cdot,t)$ also tends to zero for some $0<\alpha<1$.

These are extra uniform conditions, stronger than convergence at each finite $t$. For example the integral condition follows from pointwise decay and a common integrable majorant with the indicated weight. We do not know that all strong-coupling solutions satisfy them.

**Result.** $A$ has zero logarithmic Cesàro mean at large $t$. In particular every fixed even $J$ has vanishing logarithmic mean square $|f_J|^2$, with simultaneous transparency along a subsequence. If in addition $f_0(t)$ has a limit (the convergence part of the former H3), then it is zero. A nonconvergent ultraviolet amplitude is not excluded.

## The fixed-energy comparison

Subtract the discontinuity dispersion formula at 0 from that at $s+i0$ (the subtraction constants cancel). Then
$$
 F(t)-A(t)=i\rho(s,t)+\frac1\pi {\rm PV}\int_4^\infty \rho(x,t)
 \left[\frac{s}{x(x-s)}-\frac{s}{(x+t-4)(x+t+s-4)}\right]dx .
$$
Off $I$ the kernel is bounded by $C_s/x^2$ uniformly in $t\ge4$. The second term has this bound everywhere. In $I$ write the first as $1/(x-s)-1/x$, subtract the value of the density at $s$ in the singular term, and bound the remainder by $2d^\alpha[\rho]_\alpha/\alpha$. Thus $F=A+o(1)$ and $F$ is bounded. Also $\rho_{\rm el}(s,t)=\rho(s,t)=o(1)$ by the elastic-strip support of the crossed term and absence of an independent multiparticle density in this model. There is no use of a pointwise bound inferred from integrability.

## A positive convolution in rapidity

Set $t(a)=(s-4)(\cosh a-1)/2$, $a_0=\operatorname{arcosh}(1+8/(s-4))$, $f(a)=F(t(a))$, $g(a)=A(t(a))$. For $a,b\ge a_0$ and $a+b<X$, define
$$
 H_X(a,b)=\frac{\sinh a\sinh b}
 {\sqrt{(\cosh X-\cosh(a+b))(\cosh X-\cosh(a-b))}}.
$$
Equation (2.3) in the source becomes
$$
 \frac{16\pi^2}{\sqrt{1-4/s}}\rho_{\rm el}(s,t(X))=
 \iint_{a+b<X}H_X(a,b)\operatorname{Re}(f(a)\overline{f(b)})\,da\,db .
$$
The integration always has the lower cutoffs just stated. Writing $h(y)=e^{-y}/\sqrt{1-e^{-y}}$ for $y>0$, one has $c h(X-a-b)\le H_X\le C h(X-a-b)$ with constants depending only on $a_0$. Indeed
$$
 2(\cosh X-\cosh u)=e^X(1-e^{u-X})(1-e^{-u-X}),
$$
and $X-|a-b|\ge 2a_0$, $a,b\ge a_0>0$. Also $\int_0^\infty h=2$. Hence the full mass of $H_X$ is $O(X)$, while the region $\min(a,b)\le B$ for fixed $B$ has mass $O_B(1)$. Above $B$, $f-g$ is uniformly small for $B$ sufficiently large. To avoid any low-energy assumption on $A$, replace $g$ by zero below a fixed sufficiently large cutoff. The boundedness of $f,g$ and these mass bounds then give
$$
 0\le\iint H_X(a,b)g(a)g(b)\,da\,db=o(X).
$$
This step replaces an oscillatory complex product only after controlling the endpoint strips. Integrate in $X$ up to $2L+2$. For every $a,b\le L$ the interval $X\in[a+b+1,a+b+2]$ contributes at least $c\int_1^2 h>0$. Positivity and Tonelli therefore imply
$$
 \left(\int_{a_0}^{L}g(a)\,da\right)^2=o(L^2).
$$
Since $d\log t(a)/da=\coth(a/2)$ is bounded and tends to one, the asserted logarithmic mean follows, starting at any sufficiently large fixed energy. Unitarity now bounds $(2J+1)|f_J|^2$ by $A/(8\pi\sqrt{1-4/t})$. Choose a sequence where $A\to0$ to get the simultaneous result, or use convergence of a given wave to conclude its full limit is zero.

## Numerical correction and unresolved continuation

The original Suite 6 sampled elastic Heine discrepancies are 0.00150 to 0.0166 relative, including 0.00827 and 0.0166 at $c_0=40\pi$. The inelastic rows range from $1.76\times10^{-16}$ to $4.44\times10^{-9}$. The separate kernel identity test has different inputs. None certifies a UV limit. The original finite-cutoff continuation and estimated termination value are not used as cutoff-independent evidence here. Existence above $44\pi$ and an exact endpoint remain open in this revision.


## Scope of the conclusion

Conditional progress on question 2. The ultraviolet regularity and existence of the limit for strong-coupling solutions are unproved. Nonconvergent behavior and the cutoff-independent continuation problem are open.

[Sources and reproduction](README.md)
