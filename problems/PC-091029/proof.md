# An exact finite ring thermometer with all six parameters free

## Result

For the periodic three-spin Ising model at inverse temperature one,

$$
1.705834422156 < \mathcal C_3=\mathcal U_3 < 1.705834422157 .
$$

There are exactly eight maximizing parameter vectors. They are the independent spin reversals of the uniform vector with **equal positive field and bond** \(h=J=t_*/2\), where \(0.496064706168<t_*/2<0.496064706169\). Here \(t_*\) is the unique critical point in \((0.8,1.15)\) of

$$
 K(t)=\frac{t^2(36e^{-3t}+48e^{-4t}+12e^{-7t})}
 {(1+4e^{-3t}+3e^{-4t})^2}.
$$

The optimum also has a quadratic deficit in the distance to this orbit, locally in all six parameters. We give a proof and a short exact-arithmetic check of the numerical inequalities. This settles the first allowed size in [#9177](https://github.com/OpenRSI-Foundation/physics-commons/issues/9177), complementing its large-size argument. The question for all sizes remains open here.

## 1. Log weights and compactification

Write \(s_\sigma=\sigma_1\sigma_2\sigma_3\). The log weights of a three-cycle have exactly one linear constraint

$$
 \sum_\sigma s_\sigma\log p_\sigma=0 .
$$

Indeed the constant, three spins, and three bonds are the seven other mutually orthogonal Walsh functions. Thus every positive probability vector with equal products in the two parity classes occurs. In the closure inside the probability simplex the product identity persists. A boundary distribution therefore has support at most six. The variance of log probability extends continuously, since \(p\log^j p\to0\) as \(p\downarrow0\) for \(j=1,2\).

Here is the dimension estimate we use, included to make the comparisons self-contained. For a probability vector let

$$
 x_i=\log p_i-\sum p_j\log p_j,\quad C=\sum p_ix_i^2,\quad
 f(x)=e^x(x^2+2x-C).
$$

Differentiating the softmax with respect to the unconstrained log weights gives the gradient \(p_i(x_i^2+2x_i-C)\). At an unrestricted positive maximum on its support, there are at most two distinct levels since the gradient vanishes. With \(g\) upper and \(k\) lower levels of log spacing \(t>0\), the variance is \(t^2 b/(1+b)^2\) with \(b=(k/g)e^{-t}\). Differentiation at the positive maximum gives

$$
 t>2,\quad e^t(t-2)/(t+2)=k/g,\quad C=t^2/4-1 .
$$

The left side increases strictly. On at most \(D\) states take \(k/g\le D-1\), including boundary supports (one-level variance is zero). The resulting upper bounds for six and eight states are respectively \(1.45\) and \(1.78\), strictly, by testing \(3.13\) and \(3.334\) for \(t\).

Taking uniform \(h=J=t/2\) gives one top weight, four at gap \(3t\), and three at gap \(4t\). The variance is \(K(t)\) by the pairwise variance formula, and \(K(1)>1.70\). The maximum in the compact closure is therefore achieved in the interior. Below, at this maximum,

$$
 1.70<C<1.78,\qquad 1.64<d:=\sqrt{1+C}<1.67.
$$

## 2. A single top level

Stationarity on the log-weight hyperplane gives \(f(x_i)=\lambda s_i\) after absorbing a common positive factor. Name the two classes so that the multiplier is nonnegative. Set \(y=-1-d\) and \(z=-1+d\). The roots of \(f=0\) are \(y,z\). Since \(\sum_i x_i e^{x_i}=0\), two entries at least \(0.64\) are impossible by \(2(0.64)e^{0.64}>6/e\). The case \(\lambda=0\) would require exactly one entry at \(z\), contradicting equality of the class sums of \(x\).

Now the negative class lies in \((y,z)\). The positive class must contain an entry above \(z\) by equality of sums, hence exactly one, denoted \(r\). Its three other entries are below \(y\). At each of them write \(x=y-v\) and set

$$
 g(v)=e^{-v}v(2d+v),\qquad
 \lambda=e^y g(v),\qquad
 g(v)\le 2d/e+4/e^2<1.78 .
$$

In particular \(\lambda<0.13\). Since \(f(0.7)>0.13\) and \(f\) increases above \(z\), we have \(r<0.7\).

On \((y,z)\), \(f\) decreases then increases, turning at \(-2+\sqrt{1+d^2}\). The increasing-branch solution of \(f(x)=-\lambda\) is above \(0.58\), since \(f(0.58)<-0.13\). Such a second high entry is impossible by \(0.64e^{0.64}+0.58e^{0.58}>6/e\). Thus **all four negative-class levels coincide** at \(y+w\) on the decreasing branch. In particular

$$
 0<w<0.6,\quad e^w w(2d-w)=g(v).
$$

For the upper bound use \(0.6e^{0.6}(2d-0.6)>1.78\) and monotonicity from zero to \(0.6\).

## 3. Excluding a split low triplet

This step is needed because there can be two distinct sub-\(y\) solutions. Let \(a\le b\) be the two positive solutions of \(g(v)=\lambda e^{-y}\), using equality for a double root. The function peaks at

$$
 u=1-d+\sqrt{1+d^2}>1.25 .
$$

We have \(a+b\ge 2u\). Indeed \(\log g(v)=\log v+\log(2d+v)-v\) has positive third derivative. Integrating its derivative, which is convex and zero at \(u\), over \([u-\delta,u+\delta]\) shows \(g(u+\delta)\ge g(u-\delta)\) for \(0<\delta<u\). Use \(\delta=u-a\) and the decreasing branch.

The product identity is exactly

$$
 \sum_{i=1}^3 v_i +4w=r-y<3.37 .
$$

If even one \(v_i=b\), the left side is at least \(b+2a+4w\).

* When \(a\le0.25\), \(g(a)\le g(0.25)<0.71\) and \(g(3.45)>0.73\). Thus \(b>3.45\).
* When \(a>0.25\), \(g(a)>g(0.25)>0.68\), whereas \(0.175e^{0.175}(2d-0.175)<0.67\). Consequently \(w>0.175\) and \(b+2a+4w>2.5+0.25+0.7=3.45\).

Both are impossible. The lower three levels therefore coincide at \(y-a\), strictly on the increasing branch of \(g\).

## 4. Identification, uniqueness and stability

Relabel spins by local reversals so the unique top state is \(+++\). The three other states of its parity have common gap \(4t\) and the opposite parity has gap \(3t\), since the class sums agree. These are exactly the uniform weights with \(h=J=t/2\). Walsh orthogonality gives uniqueness of the six coefficients given these weights. Furthermore \(3t=r-y-w\) implies \(0.8<t<1.15\).

In this interval \(\log K\) is strictly concave. Its second derivative is \(-2/t^2\) plus the variance of the exponents \(3,4,7\) with weights proportional to the three numerator exponentials including coefficients, minus twice the exponent variance in the denominator's base sum. The positive variance is at most the second moment about 3, bounded by

$$
 (4/3)e^{-t}+(16/3)e^{-4t}<1.
$$

This proves uniqueness. The eight choices of top spin configuration give the entire orbit, with fields \(h_i=\epsilon_i t_*/2\) and bonds \(J_i=\epsilon_i\epsilon_{i+1}t_*/2\). Bisection with rational enclosures gives the displayed values.

Finally decompose the log-weight tangent space modulo constants into the uniform line above and two within-group zero-sum spaces of dimensions two and three. This follows by taking averages in the three groups and imposing the parity constraint. For a zero-sum perturbation supported in one tied group, the first variations of the normalizer, mean log probability and \(C\) all vanish. The gradient derivative on that group is diagonal with coefficient \(p_i e^{-x_i} f'(x_i)<0\), and vanishes off that group. Both signs are strict by the two branch exclusions. The remaining line has negative second derivative by strict log concavity at \(t_*\). This gives the claimed quadratic deficit by Taylor expansion and the injective linear map from coefficients to log weights modulo constants. Compactness and the boundary gap also force every maximizing sequence to approach this orbit.

## Verification and scope

[verify.py](verify.py) uses rational Taylor enclosures for exponentials (degree 80 and a geometric upper bound for the omitted terms), checks the bounds at the indicated worst endpoints in \(d\), and isolates \(t_*\) by the sign of \(K'\). No floating optimization enters the proof. The normalization and parity arguments permit all finite real couplings and fields and unbounded optimizing sequences. For longer cycles, non-neighbor Walsh coefficients are also constrained, so this one-multiplier argument does not extend directly. See [Abiuso et al.](https://arxiv.org/abs/2211.01934) for the numerical periodic comparison.
