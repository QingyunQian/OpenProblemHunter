# Strict gain at every finite chain length

I prove $L_n^{\rm f}<L_n^{\rm a}$ for every $n\ge2$ and give an explicit descent direction at **every** aligned optimum. In fact a common infinitesimal shift of a symmetric pair of reflection roots toward lower energy works. This is a statement about reflection roots; the corresponding site potentials are obtained by synthesis. It leaves the asymptotic rate open.

## Reduction and existence

I use the polynomial reduction of [Zhang and Cui, ``3–4](https://github.com/DelicateNorman/aligned-dot-thermoelectric/blob/316a523bb9822cc161f0112658dea8905b44fd32/proof.pdf). For precision, the inputs from that work are realization of any real polynomial $p$ of degree exactly $n$ by $T=1/(1+p^2)$ and aligned realization for parity $n$. General chains give the analogous modulus square, even for aligned transmission. The root replacement in their `3 moves roots into $[-1,1]$ while improving transmission inside and decreasing it outside, preserving parity for the aligned problem. Thus minimize in the aligned family using real roots in this interval and positive leading scale. Up to a constant the loss is
$$
 -\int_{\mathbb R} w(x)/(1+p(x)^2)\,dx .
$$
There is a minimizer of exact degree. If the leading scale goes to infinity, compactness of the root list and dominated convergence give zero score $\int wT$ along a subsequence. If the scale tends to zero the score tends to $\int w<0$. Indeed the Fermi integrals relative to the zero-temperature step at energy zero are $\mu$ and $\mu^2/2+\pi^2 T^2/6$ for the zeroth and first moments (split at $\mu$ and expand the decaying tail). Hence the hot minus cold moments are $-1$ and $\pi^2/2-1/2$. On the other hand $p(x)=A x^n$ gives positive score for large $A$ by the central interval of width $A^{-1/n}$ and exterior loss of order $A^{-2}$. This confines maximizing sequences to compact parameters.

By realization one may differentiate at the minimizer in **all** parity-preserving polynomial directions up to degree $n$, without imposing root constraints in the differentiation. With
$$
 d\mu(x)=\frac{(w(x)+w(-x))p(x)^2}{(1+p(x)^2)^2}\,dx,\quad x>0,
$$
the scaling direction gives $\int d\mu=0$. This is a signed measure positive inside 1 and negative beyond, except at isolated zeros. If a pair of roots is $\pm\sqrt u$, the direction $p/(x^2-u)$ gives $\int d\mu/(x^2-u)=0$. In particular $u=1$ is impossible by the sign. The same argument at a double zero $u=0$ excludes it: subtract $\int d\mu$ from $\int d\mu/x^2$ to obtain a strictly positive integral. Hence for $n\ge2$ there is a pair with $0<u<1$.

## A one-sided divided difference

Define the removable quotients
$$
 g(x)=\frac{\operatorname{sinhc}((1+x)/4)}
 {\cosh((x+3)/4)\cosh((x+2)/2)},\qquad
 D(s)=\sqrt s\,\frac{g(-\sqrt s)-g(\sqrt s)}{g(-\sqrt s)+g(\sqrt s)} .
$$
Here $\operatorname{sinhc}(x)=\sinh x/x$. Direct subtraction gives $w(x)=(1-x^2)g(x)/32$. The following three inequalities suffice:
$$
 D''(s)<0\ (0\le s\le9),\qquad D(1)>0.45,\qquad D'(1)>0.4 .
$$
Their rational verification is given below. For $s\ge9$, $D(s)<\sqrt s<0.45+0.4(s-1)$, since the latter comparison holds at 9 and the line is steeper thereafter. Thus $D$ is below the tangent at 1 for all larger $s$. For each $0<u<1$ it follows that
$$
 H_u(s)=\frac{D(s)-D(u)}{s-u}
$$
is strictly above $H_u(1)$ for $s<1$ and strictly below it for $s>1$: use strict concavity up to 9 and the extension of the secant through $u,1$ above the tangent to the right.

Now take the admissible parity-breaking perturbation $p+\delta q$ with $q=xp/(x^2-u)$. Its loss derivative at zero is
$$
 2\int w\,p q/(1+p^2)^2
 =-2\int D(x^2)\frac{d\mu(x)}{x^2-u}
 =-2\int [H_u(x^2)-H_u(1)]\,d\mu(x)<0 .
$$
Both subtractions use the aligned stationarity equations. This proves the strict comparison. The pair factor becomes $x^2+\delta x-u$, whose two roots each have derivative $-1/2$. Even an infinitesimal common displacement suffices. Quantitatively if the negative derivative is $-d_0$, then the gain is at least $d_0^2/(4\int |w|q^2)$ by Taylor's bound $|(1/(1+y^2))''|\le2$. This is computable at an optimum but not uniform on the requested scale.

## Certificate for the Fermi weight

Set $A(x)=\operatorname{sinhc}((1-x)/4)\cosh((x+3)/4)\cosh((x+2)/2)$ with coefficients $a_j$. Then $D=C/B$ for
$B(s)=\sum a_{2j}s^j$ and $C(s)=\sum a_{2j+1}s^{j+1}$. For $0\le s\le9$ the denominator is at least one. The [checker](verify.py) multiplies the three series through Taylor order 100 in each argument, keeps powers of $x$ through 80 and rounds coefficients toward zero in units $10^{-55}$. Here are absolute error details.

On the complex circle $|x|=4$ the three arguments have moduli at most 1.25, 1.75 and 3. The product truncation error there is below $3e^6\,3^{101}/101!<10^{-103}$ by the exponential series. Cauchy bounds the errors on retained coefficients by the same bound. For the true omitted powers, write the factors as averages of real exponentials (uniform on $[-1,1]$ for sinhc and fair signs for cosh). The constant in the exponent has modulus at most 2 and the coefficient of $x$ at most 1. Thus $|a_j|\le e^2/j!$. The errors for $B,C$ and their first two derivatives on $[0,9]$ are each below $10^{-9}$: one can sum
$$
 \sum_{j=0}^{80} 2\cdot10^{-55}(j+2)^2 3^{j+1}
 +\sum_{j>80}e^2(j+2)^2 3^{j+1}/j!.
$$
For the polynomial sign comparison use the sharper bound $10^{-11}$ obtained by replacing $(j+2)^2$ in the first sum with 25, valid as the actual derivative factors on $[0,9]$ are bounded by $\max(1,40/9,40\cdot39/81)$ times the undifferentiated monomial bound. For size bounds each of the six exact quantities is below 1000 by $e^2\sum_{j\ge0}3^{j+1}/j!$ for the values, and the same series with a factor $(j+2)/9$ or $(j+2)^2/81$ for derivatives.

The checker forms $C''B^2-C B''B-2C'BB'+2C(B')^2$, the numerator of $D''$. It bounds this polynomial on each unit interval by translating and adding only positive higher coefficients to the constant. All upper bounds are below $-0.001$ after rescaling, and the two tests at 1 have slack above $0.001$ in the cleared inequalities. The cubic error is below $18(1001)^2\,10^{-11}<0.001$, and the linear and quadratic errors are smaller. This proves the comparisons with exact rational arithmetic and an analytic tail estimate.

The strict gain for each chain length is compatible with a vanishing scaled limit. Establishing a positive finite limit of $n^5(L_n^{\rm a}-L_n^{\rm f})$ still requires asymptotic control.
