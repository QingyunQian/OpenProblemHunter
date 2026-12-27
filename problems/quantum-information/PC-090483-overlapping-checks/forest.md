# A hashing converse for forests of overlapping Pauli checks

All logarithms and entropies in this note are in nats. Write
$P_p=(1-p,p/3,p/3,p/3)$ for the single-site Pauli law,
$\lambda_p=1-4p/3$, and
$\beta_p=2\sqrt{(1-p)p/3}+2p/3$.
Let $p_b$ be the crossing $\beta_p=\lambda_p^2$ in $(0,1/4)$.
Below, $\lambda=\lambda_{p_b}$ and $\beta=\beta_{p_b}$.
Substituting $p_b=3(1-\lambda)/4$ and squaring gives
$\lambda^3+\lambda^2=1$. The positive solution satisfies the original
equation, and the left side is strictly increasing for positive arguments.
In particular
$$
 \beta=\lambda^2,\qquad \beta+(1-\beta)\lambda^3=\lambda .
$$

**Theorem.** Let $g_1,\ldots,g_r$ be an independent basis of a qubit
stabilizer space $S$, with weights $w_i\ge4$. Suppose
$|\operatorname{supp}g_i\cap\operatorname{supp}g_j|\le1$ whenever
$i\ne j$, and the simple graph joining intersecting
supports is a forest. For iid errors $E\sim P_p^{\otimes n}$, put
$$
 Y_i=[E,g_i],\quad D=r\ln2-H(Y),\quad K=H(E\mid E+S).
$$
For every $0\le p\le p_b$,
$$
 D-K\ \ge\ 10^{-3}\sum_{i=1}^r\beta^{w_i}.
$$
In particular no such finite block has positive hashing gain. The estimate
has no rank or maximum-weight cutoff. At a fixed maximum weight it gives
a penalty linear in the rank.

At any site at most two generators act, since three would give a triangle.
Two generators sharing one site act with the same Pauli there, by
commutation. This lets us use ordinary binary sums on their shared sites.

## Two views of the noise

Take independent fair bits $X_i$ and form the observation
$O=E+\sum_i X_i g_i$. Given $O$, the posterior of $E$ is its original
law conditioned on the indicated coset, and $E$ then determines $X$
bijectively. Thus $K=H(X\mid O)$. Increasing $p$ up to $p_b$ adds
independent Pauli noise to $O$, since the nontrivial Fourier coefficients
multiply. This increases $K$ and adds independent noise to $Y$, decreasing
$D$. We prove the bound at $p_b$.

Root each nonsingleton component at a leaf. The receiver bound uses the
chain rule with parents before children. A syndrome bit has sign mean
$\lambda^{w_i}$, so its entropy deficit is at least $\beta^{w_i}/2$
by Pinsker's inequality. For child $i$ and parent of weight $W$, the
mean of the product of their signs is $\lambda^{w_i+W-2}$, since the
common letter cancels. The covariance is
$(1-\beta)\lambda^{w_i+W-2}$. The total variation distance from the
product of the two marginals is at least half the absolute covariance,
by testing against the product of signs. A second application of Pinsker
therefore gives
$$
 D\ge \sum_i\frac{\beta^{w_i}}2+
 \sum_{i\text{ nonroot}}\frac{\beta^{w_i}}2(1-\beta)^2\beta^{W-2}. \tag{1}
$$

## Pure observations and one uncertain parity

At a site with known other contributions, observing a fair bit added along
a fixed Pauli direction gives a binary channel $V$. Put
$a=1-p_b,\ b=p_b/3$. With probability $2b$ the output is
uninformative. Otherwise it reports the bit through a binary symmetric
channel of reliability $B=(a-b)/(a+b)=2\lambda/(1+\lambda)$.
The output tells us which case occurred. Here $B^2<3/4$.
Write $K_m$ for the conditional entropy of one fair bit after $m$
independent observations through $V$. We use the bounds
$$
 K_3<0.438\beta^3,\qquad K_m<0.406\beta^m\quad(m\ge4). \tag{2}
$$
A proof and rational bounds appear below.

For any observation of a fair bit let $c$ be the absolute posterior
sign mean and let $Z=\mathbb E\sqrt{1-c^2}$. Equivalently this is the
Bhattacharyya coefficient of the two conditional output laws, obtained
by summing the geometric means of their probabilities. In particular
$Z(V)=\beta$. Independent observations conditional on the same input
bit multiply their coefficients. When two independent fair bits are
observed separately, the posterior reliability of their parity is the
product of the two reliabilities. Its coefficient is at most
$Z_1+Z_2-Z_1Z_2$, since for $x,y\in[0,1]$
$$
 \sqrt{x^2+y^2-x^2y^2}\le x+y-xy
$$
by squaring. Apply this with $x,y$ the two posterior square roots,
then average using independence.

Suppose a bit has $m$ pure observations. One further observation through
$V$ concerns its sum with an independent fair bit, about which separate
side information has coefficient $z$. All noises and the side channel
are conditionally independent. Then the new conditional entropy is at most
$$
 (1-z)K_{m+1}+zK_m . \tag{3}
$$
Indeed condition on the pure observations and the side information,
writing $u,c$ for the respective posterior reliabilities. In the
informative case of the extra observation the resulting entropy, averaged
over its binary output, equals
$h(u)+h(Bc)-h(uBc)$, where $h(x)$ is binary entropy at
$(1-x)/2$. This follows by subtracting the output entropy from the joint
entropy. The expression is convex in $s=\sqrt{1-c^2}$.
To see this, the nonconstant part is
$$
 -\sum_{j\ge1}
 \frac{B^{2j}(1-u^{2j})(1-s^2)^j}{2j(2j-1)} .
$$
Termwise differentiation twice is justified by $B<1$. The coefficient
of $(1-s^2)^k$ in that derivative is
$$
 B^{2k+2}\left[(1-u^{2k+2})
 -\frac{2k+2}{2k+3} B^2 (1-u^{2k+4})\right]\ge0.
$$
Indeed $(1-u^{2k+4})/(1-u^{2k+2})\le(k+2)/(k+1)$ for $u<1$,
and $(2k+3)/(2k+4)\ge3/4$. For $u=1$ it vanishes. In the uninformative
case the entropy is constant. Bound this convex function above by its
endpoint chord and average. The two endpoints correspond to knowing the
second bit perfectly and to having no information about it. Independence
of the initial two observations yields (3).

## The tree estimate

Use the chain rule for $K=H(X\mid O)$ in depth-first postorder, choosing
independent uniform permutations of the children. This is an average of
exact chain rules. Fix the order first. Condition on earlier bits and
subtract all their contributions. The unknown bits remain independent
fair bits before looking at $O$. In the term for $i$, all children
of $i$ are already known. For a root there are $w_i$ pure observations.
For a nonroot there are $w_i-1$ pure observations, plus the observation
shared with its unknown parent. The portion of the remaining tree on
the parent's side of that edge supplies independent side information on
the parent. Denote its coefficient by $z_i$. Dropping any observations
outside these sets only increases conditional entropy. Thus (3) applies
with $m=w_i-1$.

Here is the bound on side information in either direction of any remaining
edge. After removing the edge observation, consider the component on one
side, rooted at the incident vertex of weight $W$. Each of its $W-1$
other site observations, together with the branch reached through that
site, gives a channel on the root bit. Conditional on that bit the channels
are independent, because branches use disjoint remaining bits and sites.
For a pure site the coefficient is $\beta\le\lambda$. At a shared site,
if the neighboring branch estimates its own bit with coefficient at most
$\lambda^3$, the parity bound gives a coefficient at most
$\beta+(1-\beta)\lambda^3=\lambda$. Here the observed parity before
noise and the neighboring bit are independent fair bits, and the root
bit is their sum. Multiplication gives at most
$\lambda^{W-1}\le\lambda^3$. This proves the claim inductively from
the leaves, including the case of sites made pure by earlier conditioning.

Now let the parent of $i$ have $d$ children and weight $W$. If it is
not the component root, then $d\le W-1$. If $k$ siblings preceded
$i$, the parent's other $W-1$ sites include $k$ sites made pure
by those siblings, $W-1-d$ intrinsically pure sites, $d-1-k$ sites
shared with later siblings, and one site shared with its own parent.
The corresponding product bound is
$$
 z_i\le\beta^{W-1-d+k}\lambda^{d-k}
 =\lambda^{W-1}\lambda^{W-1-d+k}.
$$
The child's position makes $k$ uniform on $0,\ldots,d-1$, giving
$$
 \mathbb E z_i\le
 \lambda^{W-1}\frac1d\sum_{k=0}^{d-1}\lambda^{W-1-d+k}
 \le \lambda^{W-1}\frac{1+\lambda+\cdots+\lambda^{W-2}}{W-1}. \tag{4}
$$
The first average is over the last $d$ entries of a decreasing sequence
of length $W-1$, so it increases with $d$. When the parent is the
component root, it has just one child and $W-1$ pure sites, giving
$z_i=\beta^{W-1}$, also within (4). The final expression decreases with
$W$ because both factors do. It is at most $0.334$ for $W=4$
and at most $0.225$ for $W\ge5$.

By (2) and (3) the nonroot contribution to $K$, divided by
$\beta^{w_i}$, is bounded by
$$
 0.406+(0.438/\beta-0.406)\,\mathbb E z_i.
$$
For $W=4$ this is less than $0.528$, while the corresponding
coefficient in (1) exceeds $0.529$. For $W\ge5$ the upper bound is
less than $0.489$, and (1) gives at least $0.5$. At roots the
corresponding comparison is $0.406$ against $0.5$. This proves the
theorem.

## The one-bit constants

We spell out the walk calculation of [Theorem IV.6 and Corollary IV.7
of *On the Low-Noise Quantum Capacity of the Depolarizing Channel*](https://arxiv.org/pdf/2612.27233#page=8).
For $t=\sqrt{b/a}$, $y=-\ln t$, let $S_m$ be a sum of independent
steps with mass $l=2b/\beta$ at zero and $(1-l)/2$ at each of
$\pm1$. Then
$$
 K_m=\beta^m c_m,\quad c_m=\mathbb E F(y S_m),\quad
 F(x)=\cosh x\ln(2\cosh x)-x\sinh x.
$$
Indeed the half log-likelihood ratio is a sum of increments
$0,\pm y$. Weighting each output by the geometric mean of the two
input-conditional probabilities gives the indicated step law times
$\beta$. The fair-input output probability is the geometric mean
times the hyperbolic cosine of the half log-likelihood ratio. Multiplying
by the posterior entropy gives the displayed $F$.

The function satisfies $F-F''=\operatorname{sech}$. Both $F$ and
$F''$ decay exponentially up to a linear factor. With Fourier convention
$\widehat F(k)=\int F(x)e^{-ikx}\,dx$, the transform is
$\pi/[(1+k^2)\cosh(\pi k/2)]$, which is positive and integrable.
The transform of the hyperbolic secant follows by substituting
$v=e^{2x}$ and using the beta integral. Fourier inversion expresses
$c_m$ as an integral against this positive density divided by $2\pi$
of $[l+(1-l)\cos(ky)]^m$. For $m\ge4$ the integrand factor is at
most its fourth power, hence $c_m\le c_4$.

For clarity the following finite rational comparisons certify the constants.
Here $F(0)=\ln2$. For positive $j$ use
$$
 F(jy)=\tfrac12(t^j+t^{-j})\ln(1+t^{2j})+jy t^j.
$$
The cubic alternating truncation bounds $\ln(1+x)$ above on $[0,1]$.
For the two other logarithm bounds the positive Taylor polynomial for
the exponential is a lower bound. All decimals in this check are exact.

```python
from fractions import Fraction as Q
from math import factorial
from itertools import product

L, U = Q("0.754877"), Q("0.754878")
assert L**3 + L**2 < 1 < U**3 + U**2
assert Q("0.569") < L**2 < U**2 < Q("0.571")
assert (2*U/(1+U))**2 < Q(3,4)
T, V = Q("0.27395"), Q("0.27405")
assert T**2 < (1-U)/(1+3*U) < (1-L)/(1+3*L) < V**2
Y, F0 = Q("1.296"), Q("0.693148")
def exp_lower(x):
    return sum(x**k/factorial(k) for k in range(18))
assert exp_lower(Y)*T > 1 and exp_lower(F0) > 2
def f_upper(j):
    if j == 0:
        return F0
    x = V**(2*j)
    return (V**j + T**(-j))*(x-x*x/2+x**3/3)/2 + j*Y*V**j
l_lo, l_hi = (1-U)/(2*U**2), (1-L)/(2*L**2)
def c_upper(m):
    total = 0
    for s in product((-1,0,1), repeat=m):
        j = s.count(0)
        total += l_hi**j * ((1-l_lo)/2)**(m-j) * f_upper(abs(sum(s)))
    return total
assert c_upper(3) < Q("0.438") and c_upper(4) < Q("0.406")
for W, z, cap in [(4, Q("0.334"), Q("0.528")),
                  (5, Q("0.225"), Q("0.489"))]:
    assert U**(W-1)*sum(U**j for j in range(W-1))/(W-1) < z
    assert Q("0.406")*(1-z)+Q("0.438")*z/L**2 < cap
assert (1 + (1-U**2)**2 * L**4)/2 > Q("0.529")
```
