# PC-90581 · The dissipation bound for every finite Markov ring

Qingyun Qian and Huai-Ming Yu

**Theorem.** Let a continuous-time Markov chain have only nearest-neighbour jumps on a ring of $L\ge3$ states, with positive rates in both directions on every edge. Suppose the slowest nonstationary decay is realized by an eigenvalue $-\lambda_R-i\lambda_I$ with $\lambda_I\ge\lambda_R>0$. Then the stationary entropy production satisfies

$$
\sigma > \lambda_I^2/\lambda_R .
$$

In particular this proves all three milestones of [PC-90581](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90581), [proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4196). No uniformity of rates, stationary probabilities or escape rates is assumed.

The key step is to interpolate a ring eigenvector in the coordinate given by **stationary edge affinities**. The derivative jumps then carry the stationary probability masses. A particular combination of the radial and angular logarithmic derivatives has no jumps at all. Its variation around one turn leads to a scalar integral inequality. We prove this inequality with analytic estimates and a reproducible interval computation in three real variables, independent of $L$.

The argument uses only one cycle. It gives no bound for general multicyclic chains, higher winding, or $\lambda_I<\lambda_R$. See Section 7 for the relation to earlier work.

## 1. Current normalization and one turn

Write $\pi_i$ for stationary probabilities and $Q$ for the backward generator on functions. The stationary current $J=\pi_i k_i^+-\pi_{i+1}k_i^-$ is independent of the edge. It cannot vanish, because detailed balance would give real spectrum. Reverse the labelling if necessary to make $J>0$. Set

$$
a_i=\log\frac{\pi_i k_i^+}{\pi_{i+1}k_i^-}>0,\quad
A=\sum_i a_i,\quad R=\lambda_R/J,\quad I=\lambda_I/J,\quad r=R/I.
$$

The stationary factors telescope, giving $\sigma=JA$. We must show $rA>I$ for $0<r\le1$.

Take $Q f=-J(R+iI)f$. The complex polygon through successive $f_i$ winds once in absolute value. This is the slowest-mode case of [Kolchinsky, Ohga and Ito, Theorem 2](https://arxiv.org/pdf/2605.15884). We include an argument to make the use of the spectral ordering explicit.

The real columns $\mathbf 1,\Re f,\Im f$ are independent. Their exterior product is an eigenvector of the third **additive** compound of $Q$ with eigenvalue $-2JR$. The additive compound acts by applying $Q$ to one factor at a time and summing. Its eigenvalues are sums from three distinct index positions of the spectrum with multiplicity, by triangularization. Thus this eigenvalue has maximal real part, even allowing ties in the premise.

In the ordered triple basis, off-diagonal entries are nonnegative. A nearest-neighbour replacement either hits another occupied site and vanishes, crosses no other index, or crosses two indices at the wrap. The graph of triples is connected since adjacent moves on the path alone can assemble any triple into the first three positions. For $L=3$ the compound is one-dimensional. By Perron–Frobenius after a scalar shift, all the ordered three-row minors have one strict sign. Every directed polygon edge therefore has every other vertex strictly on the same side, including the wrap by cyclic permutation. This gives a strictly convex polygon in boundary order. The identity $\sum_i\pi_i f_i=0$ places the origin in its interior.

## 2. Interpolation and a continuous scalar

On the circle of circumference $A$ mark vertices $x_i$ spaced by $a_i$. Interpolate $f_i$ continuously and periodically by $f''+f'=0$ on each open interval. This traverses each straight polygon edge monotonically. The right endpoint derivative of the preceding interval and the left endpoint derivative of the next interval give

$$
[f']_i=\frac{f_{i+1}-f_i}{1-e^{-a_i}}
       -\frac{f_i-f_{i-1}}{e^{a_{i-1}}-1}
     =\frac{\pi_i}{J}(Qf)_i=-(R+iI)\pi_i f_i ,
$$

where brackets denote right minus left. Define $y=e^{x/2}f$, so $y''=y/4$ between vertices and $y(x+A)=e^{A/2}y(x)$. It never vanishes. Write

$$
y'/y=\alpha-i\beta .
$$

The quantity $\Im(y'\overline y)$ is constant on the open intervals, jumps by $-I\pi_i |y_i|^2$ and multiplies by $e^A$ over a turn. It must be strictly negative. Thus $\beta>0$ on every interval including its one-sided limits, and the increasing clockwise angle $\theta$ satisfies $\theta'=\beta$ with total increment $2\pi$. We also have $\int_0^A\alpha\,dx=A/2$.

The jumps are $[\alpha]_i=-R\pi_i$, $[\beta]_i=I\pi_i$. With $d=1+r^2$, the function $g=\alpha+r\beta-1/2$ is continuous and periodic. The Riccati equation between vertices gives

$$
g'=d\beta^2-g-g^2,\qquad \beta'=-2\alpha\beta .
$$

It follows that

$$
\int_0^A g\,dx=2\pi r,\qquad I=2\int_0^A\alpha\beta\,dx .
$$

The second identity sums the jumps using periodicity. The positive mean gives a point with $g>0$. A first subsequent zero is impossible since the left derivative there would be strictly positive, even at a vertex. Hence $g>0$ everywhere. It cannot be constant, since this would fix $\beta$ to one positive value on every edge, contradicting its nonzero jumps.

## 3. Reducing the question to an integral over a periodic profile

Use $\theta$ as independent variable, denoting its derivatives by dots. Put

$$
g=\sinh^2 z,\quad q=\tanh z,\quad k=\frac{r}{\sqrt d},\quad
S=\sqrt{1+\frac{\dot q^2}{d(1-q^2)^2}} .
$$

Thus $0<q<1$, $0<k\le1/\sqrt2$ and $d=1/(1-k^2)$. The profile is continuous, nonconstant, piecewise smooth and $2\pi$-periodic. Solving the first Riccati equation as a quadratic in the positive speed gives

$$
\beta=\frac{q}{1-q^2}\frac{\sqrt{d+\dot z^2}+\dot z}{d},\qquad
\frac1\beta=\frac{1-q^2}{q}(\sqrt{d+\dot z^2}-\dot z).
$$

Let $E$ denote the average over $\theta$. All terms of the form $F(z)\dot z$ with continuous $F$ on the range have zero integral. Substitution into $\int g\,dx=2\pi r$ and $rA-I=\int(r/\beta-2\alpha)\,d\theta$ now yields

$$
E(q S)=k,\qquad
\frac{rA-I}{2\pi}=E[B_0(q)S-H(q)],
$$

$$
B_0(q)=\frac{2kq}{1-q^2}+kd(1/q-q),\qquad
H(q)=\frac{1+q^2}{1-q^2}.
$$

Write $u=\min q$ and $h=\max q$. Then $u<k$. If $h\le k$, the cost is positive on average because

$$
F(q):=B_0(q)-H(q)=kd(1/q-q)-1+\frac{2q(k-q)}{1-q^2}
$$

is positive below $k$ and vanishes at $k$. We may assume $u<k<h$. A useful range restriction follows from the total variation of $-\log(1-q^2)/2$ on the two arcs between a minimum and a maximum,

$$
\log\frac{1-u^2}{1-h^2}\le \int_0^{2\pi}\frac{q|\dot q|}{1-q^2}\,d\theta
\le 2\pi k\sqrt d = 2\pi r .
$$

## 4. A secant and the cost of traversing its interval

For $0<l\le k\le h<1$ set

$$
p=\frac{1-k}{(1-l)(1-h)},\quad
m=\frac{1+k}{(1+l)(1+h)},\quad c=\frac{kd}{lh},
\qquad C=kd+p-m+c .
$$

Define

$$
G(q)=\frac p{1-q}+\frac m{1+q}-\frac c q,\qquad
B(q)=B_0(q)+Cq=\frac{kd}q+\frac{2kq}{1-q^2}+q(p-m+c).
$$

Here $p>m$ since $l+h>k(1+lh)$. In particular $C,B>0$. The function $qG(q)$ is strictly increasing. From the partial fractions

$$
F(q)=1+kd(1/q-q)-\frac{1-k}{1-q}-\frac{1+k}{1+q}
$$

we obtain, with $D=(k-l)(h-k)G(k)$ and $U(q)=(q-l)(h-q)G(q)$,

$$
F(q)+C(q-k)=U(q)-D. \tag{1}
$$

Indeed $-C$ is the secant slope, $U$ the difference from the secant, and $F(k)=0$. Coincident endpoints use the tangent by continuity.

**Choosing the left endpoint.** In this paragraph write $G_{l,h}$ to show its parameter dependence. If $G_{k,h}(k)\le0$, use the tangent choice $(l,h_{\rm aux})=(k,k)$ in (1). Then $G_{k,k}(h)=G_{k,h}(k)\le0$ by symmetry of the three denominators in each term. Thus $G_{k,k}(q)\le0$ on the range and $U(q)=-(q-k)^2G_{k,k}(q)\ge0$. Equation (1), $E(qS)=k$ and $B>0$ imply strict positivity on averaging because $S>1$ on a set of positive measure.

Otherwise choose $l=u$ if $G_{u,h}(u)\ge0$. If this fails, continuity gives some $u<l<k$ with $G_{l,h}(l)=0$. In both cases $G(l)\ge0$ and $U\ge0$ throughout the range, including below $l$ in the second case. In particular $D>0$.

**Traversal estimate.** By (1),

$$
B(q)-U(q)=H(q)+Ck-D=B(l)+H(q)-H(l).
$$

On $[l,h]$ this is positive and at most $B(q)$. For $w=|\dot q|/(\sqrt d(1-q^2))$, the two-dimensional Cauchy inequality gives

$$
B(q)\sqrt{1+w^2}-(B(q)-U(q))\ \ge\
w\sqrt{U(q)(2B(q)-U(q))}.
$$

Below $l$ the left side is still nonnegative by $U\ge0$. Integrate on the two arcs, using $\int f(q)|\dot q|\,d\theta\ge|\int f(q)\dot q\,d\theta|$ for a nonnegative weight, restricted to $[l,h]$. We find

$$
E[B_0 S-H]+D \ \ge\
\frac{1}{\pi}\int_l^h \sqrt{(q-l)(h-q)}\,\mathcal J(q)\,dq ,
\qquad
\mathcal J(q)=\frac{\sqrt{G(q)(2B(q)-U(q))/d}}{1-q^2}.
$$

Put $t=(h-l)/2$, $v=((h+l)/2-k)/t$ and $q(x)=(l+h)/2+tx$. For the probability weight $d\omega=(2/\pi)\sqrt{1-x^2}\,dx$ on $[-1,1]$, it therefore suffices to prove

$$
\Phi=\int\mathcal J(q(x))\,d\omega(x)-2(1-v^2)G(k)>0. \tag{2}
$$

Indeed the lower bound above is $t^2/2$ times the integral in (2) and $D=t^2(1-v^2)G(k)$. No ring parameters other than $k,l,h$ remain.

## 5. Proving the scalar inequality

Here are the domain, two limiting estimates and the verification of the remaining compact set. [The code guide](verification.md) details the interval formulas and stopping rules.

### A bounded domain

We only need $G(l)\ge0$ and $G_{k,h}(k)>0$ from Section 4. The latter is equivalent to

$$
2kh(1+kh)+h^2>1 .
$$

If $k\le1/8$, then $r\le1/\sqrt{63}<0.13$. The variation bound of Section 3 gives $h^2<1-(63/64)/3$, since $\exp(2\pi r)<3$. This contradicts the last inequality even using $h\le1$ in its first term. Also $\exp(2\pi)<600$ and $u\le l\le k$ give $600(1-h^2)\ge1-l^2\ge1/2$, so $h<1-1/4096$. Finally, if $l<1/256$ the negative term $kd/(l^2h)$ in $G(l)$ exceeds 8192 while the two positive terms together are below $(256/255)^2\,4096+2$. Thus we can use

$$
1/8\le k\le 1/\sqrt2,\quad 1/256\le l\le k\le h\le 1-1/4096.
$$

All constants here can be checked with [constants.py](constants.py).

### Short intervals with small $G(k)$

Suppose $2t\le1/8$, $k\ge3/8$ and $0<G(k)\le1/4096$. Write $P(q)=qG(q)$. On $[l,h]$ its positive derivative $p/(1-q)^2+m/(1+q)^2$ has minimum at least a quarter of its maximum. Indeed $(1-h)/(1-l)\ge1-(1/8)/(1-0.71)>1/2$, and $(1+l)/(1+h)>1/2$. Each summand separately has the stated comparison. Since $P(l)\ge0$, on the upper half of the interval $P(q)\ge P(h)/8\ge P(k)/8$. There $G(q)\ge G(k)/16$ by $k/h\ge1/2$. Also $2B-U\ge B\ge kd/q\ge1/2$, using $p>m$. Consequently $\mathcal J\ge\sqrt{G(k)/64}$ on that half. Its weight is $1/2$, so the integral exceeds $2G(k)$, proving (2).

### The coalescing endpoints at $k=1/\sqrt2$

The estimates must also work as $t$ and $v$ both go to zero. In this paragraph let $G_0$ be $G(k)$ at $l=h=k$, and $\mathcal J_0$ the corresponding value at $q=k$. Direct simplification gives

$$
G_0=d^2(2k^2+3-1/k^2),\qquad
\mathcal J_0^2-4G_0^2=4G_0d^2(1/k^2-2).
$$

Thus where $G_0>0$ the constant term of $\Phi$ as a function of $t$ is at least $2G_0 v^2$. Use $l=k+t(v-1)$, $h=k+t(v+1)$ and $q=k+t(v+x)$. At zero, the opposing contributions from the endpoint derivatives cancel by symmetry in $l,h$ and the first-order term in $x$ integrates to zero. Therefore the first derivative is $v B_1$, where $B_1$ is the derivative of the expression in (2) obtained by shifting both endpoints and the evaluation point of $\mathcal J$ together at speed one while holding $k,v$ fixed. In the right-hand term $G(k)$ only the endpoints move.

[near.h](near.h) encloses this derivative coefficient and the second Taylor coefficient over $0\le t\le2^{-16}$, $|v|\le2^{-12}$ and the last $2^{-16}$ of the $k$ range, up to rounding of the upper endpoint. With $A_1=2G_0$ and $C_1$ enclosing half the second derivative throughout the parameter interval, it checks

$$
\Phi\ge A_1 v^2+B_1 vt+C_1 t^2,\qquad A_1>0,\qquad 4A_1C_1-B_1^2>0
$$

in the sense of lower bounds on the Taylor remainder. The checked margin $C_1-B_1^2/(4A_1)$ exceeds 2.5. Because $t>0$ for a nonconstant profile in this case, this proves (2) right up to the limiting configuration.

### Remaining parameters

[verify.cpp](verify.cpp) covers short intervals using $(k,t,v)$ with $0\le t\le1/16$ and $|v|\le1$. It covers long intervals using $(k,l,h)$ with $h-l\ge1/8$. In each closed box it proves an exclusion, applies one of the preceding two estimates, checks (2) with interval bounds, or subdivides. In particular it never accepts a small unverified box. Every bound used for a panel of the integral is uniform for that whole panel. The [primary run](primary.txt) completed all 20 initial boxes in 93,042 search nodes. An [alternative run](alternate.txt) using different cuts and standard-library adjacent floating-point values completed the cover in 84,966 nodes. This finishes the proof of (2).

## 6. Conclusion and sharpness

We have $rA>I$, hence $\sigma=JA>JI/r=\lambda_I^2/\lambda_R$. The constant cannot be increased uniformly. On a homogeneous ring take rates $e^{a/2},e^{-a/2}$ with $a=L^{-1/2}$. The slow pair has decay $(e^{a/2}+e^{-a/2})(1-\cos(2\pi/L))$ and frequency $(e^{a/2}-e^{-a/2})\sin(2\pi/L)$. Its frequency-to-decay ratio tends to infinity, while

$$
\frac{\sigma\lambda_R}{\lambda_I^2}
=\frac{a\coth(a/2)}{1+\cos(2\pi/L)}\longrightarrow 1 .
$$

## 7. Scope, sources and reproduction

[Oberreiter, Seifert and Barato](https://arxiv.org/abs/2112.01607) proposed the spectral cost relation. [Shiraishi](https://arxiv.org/abs/2609.34352) gave a counterexample for general networks. [Gu](https://arxiv.org/pdf/2606.05498) obtained a bound involving mode localization and treated the translation-invariant ring. [Kolchinsky, Ohga and Ito](https://arxiv.org/pdf/2605.15884) established the winding theorem used in Section 1. The new part here bounds the entropy production itself for arbitrary positive rates on a single ring under the spectral condition in the question.

Run these commands in this directory on a system with standard Python 3 and a C++20 compiler supporting the indicated GCC flags. The first two commands suffice for the proof.

```sh
python3 constants.py
sh check.sh
sh check.sh -DOTHER_CUTS -DLIB_NEXT -fsanitize=undefined -fno-sanitize-recover=undefined
```

As an optional algebra audit, `python3 identities.py` with SymPy 1.14.0 verifies 20 identities, including the secant decomposition, the diagonal factorization and the panel antiderivatives. The main verification uses no symbolic algebra package.

The [timestamped development record](trace/events.jsonl) includes the early tests of nonuniform profiles, the variational and secant reductions, unsuccessful interval subdivisions, and the final checks. The exploratory numerical optimization is not a premise. The two production runs share the analytic proof and core interval formulas. No official checker or external expert review is claimed.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
