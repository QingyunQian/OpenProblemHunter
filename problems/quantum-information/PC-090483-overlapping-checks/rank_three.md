# Excluding every commuting rank-three stabilizer

Let $S$ be a binary commuting Pauli subspace, with phases suppressed. Write
$E$ for the independent depolarizing error, with probabilities
$(1-p,p/3,p/3,p/3)$ at each site, and $Y_S$ for its syndrome. Use nats and set

$$
 K_p(S)=H(E\mid E\bmod S),\qquad
 D_p(S)=(\dim S)\log 2-H(Y_S).
$$

Let $p_b$ be the noise at which $\lambda=1-4p_b/3$ satisfies
$\lambda^3+\lambda^2=1$. We prove $D_p(S)>K_p(S)$ for every rank-three $S$
and $0\le p\le p_b$. This excludes an advantage over hashing for the
corresponding normalized stabilizer projectors. The result concerns the
dimension of the stabilizer subspace, regardless of the number of physical qubits.

## Endpoint and increments

It suffices to work at $p_b$. Increasing the noise up to $3/4$ amounts to adding
an independent error. This increases syndrome entropy. For a uniform $U$ on $S$
independent of $E$, one has $K_p(S)=H(U\mid U+E)$ by grouping errors by coset,
so data processing makes $K_p(S)$ nondecreasing. All finite comparisons below
therefore use the rational upper endpoint $p_+=183842/10^6>p_b$. The analytic
tail estimates use $\lambda$ at $p_b$, with $0<\lambda<0.755$ and
$\beta=\lambda^2<0.570$, as checked in the rank-two verification.

Write $w(x)$ for Pauli weight, $K_p(w)$ for the value on a single nonzero
direction of weight $w$, and $R_x(e)=\Pr(E=e+x)/\Pr(E=e)$. At positive noise,

$$
 K_p(S)=\mathbb E\log\left(\sum_{x\in S}R_x(E)\right).
$$

For $H<S$ the summand from $H$ includes $R_0=1$. The product of $1+R_x$
over the remaining directions dominates one plus their sum. Consequently

$$
 K_p(S)-K_p(H)\le\sum_{x\in S\setminus H}K_p(w(x)).
$$

By the endpoint walk representation and the even-power comparison in
[Khodaiemehr and Feng, Theorem IV.6 and Corollary IV.7](https://arxiv.org/pdf/2612.27233),
for every $w\ge6$,

$$
 K_{p_b}(w)\le \beta^w K_{p_b}(6)/\beta^6 < 0.357\,\beta^w.
$$

The finite check uses $K_{p_+}(6)$ in the numerator and $(1-4p_+/3)^{12}$
in the denominator. In the walk argument the characteristic function lies
in $[-1,1]$, so its $w$th power is bounded above by its sixth power.

For $S=H+\langle v\rangle$ with $v\notin H$, set $r=\dim H$. At $p_b$,
$P(y)=\Pr(Y_H=y)$ and the difference $Q(y)$ of the two joint probabilities
for the added syndrome bit have Walsh expansions

$$
 P(y)=2^{-r}\sum_{x\in H}(-1)^{y(x)}\lambda^{w(x)},\qquad
 Q(y)=2^{-r}\sum_{x\in H}(-1)^{y(x)}\lambda^{w(v+x)}.
$$

Indeed the expected commutation sign is $\lambda$ at each nontrivial site.
The binary deficit at bias $t$ is at least $t^2/2$ by its power series.
Applying this at $Q(y)/P(y)$ and using Parseval gives

$$
 D_{p_b}(S)-D_{p_b}(H)\ge
 \frac12\sum_y\frac{Q(y)^2}{P(y)}
 \ge \frac{\sum_{x\in v+H}\beta^{w(x)}}
 {2\big(1+\sum_{0\ne x\in H}\lambda^{w(x)}\big)}.
$$

## Reducing the tail to bounded basis weights

Choose a minimum-weight nonzero direction, then a minimum-weight direction
outside its span, then a minimum-weight direction outside the resulting plane.
Call their weights $a\le b\le c$. If $a=1$, all elements commute with that
one-site Pauli and hence their restrictions there are zero or that same Pauli.
Clearing this site splits off a rank-one direct factor. Both deficits and
ambiguities add, so the rank-one and rank-two conclusions apply.

Suppose $a\ge2$. Use $l=0.755$, $z=0.570$, $u=0.357$ and let
$[x]_+=\max(x,0)$.

* If $a\ge6$, the three successive lower coefficients in the deficit estimate
  are at least $0.500,0.421,0.321$. Subtracting the ambiguity bounds yields
  at least $0.143\beta^a+0.064\beta^b-4(0.036)\beta^c>0$. In the second
  coset it suffices to keep the contribution of its minimum-weight member.
* For $2\le a\le5$ and $b\ge7$, the last two cosets can reduce the first
  margin by at most
  $$
  z^7\left(2\left[u-\frac1{2(1+l^a)}\right]_+
  +4\left[u-\frac1{2(1+l^a+2l^7)}\right]_+\right).
  $$
  For each of the four choices of $a$, the script compares this to the
  single-direction margin evaluated at $p_+$.
* For $2\le a\le b\le6$ and $c\ge9$, the plane has weights
  $a,b,d$ with $b\le d\le a+b$ and $a+b+d$ even. The rank-two site
  enumeration gives a margin of at least $0.010032436561$ at $p_+$.
  The final coset can cost at most
  $4z^9[u-1/(2(1+3l^2))]_+<0.004382591598$.

This leaves $2\le a\le b\le6$ and $b\le c\le8$.

## Seven weights and their rank-two sections

Identify the chosen basis with the binary masks $1,2,4$, using XOR for vector
addition. List the weights in mask order as
$(0,a,b,d,c,e,f,g)$. By minimality and subadditivity,
$b\le d\le a+b$, $c\le e\le a+c$, $c\le f\le b+c$, and
$c\le g\le\min(c+d,b+e,a+f)$. The weight sum on every triple
$\{i,j,i+j\}$ of distinct nonzero directions is even. A site contributes
zero, two or three, and the sites contributing three are precisely the
local anticommutations of $i,j$.

Every nonzero site restriction on $\mathbb F_2^3$ has rank one or two.
Write $b_h(i)=h\cdot i\bmod2$ as a zero-one number. A rank-one site
contributes $b_h(i)$ for a nonzero $h$. A rank-two site with kernel
$\langle x\rangle$ contributes $\frac12\sum_{0\ne h\perp x} b_h(i)$,
since exactly two terms are one off the kernel. Hence for $h\ne0$,

$$
 t_h=-\tfrac12\sum_{i=1}^7(-1)^{h\cdot i}w_i
     =2r_h+\sum_{x\ne0,\,h\perp x}s_x,
$$

where $r_h,s_x$ are the respective site multiplicities. All $t_h$ must be
nonnegative. These necessary tests leave 1,830 weight tuples with the stated
loop bounds. The list may include unrealizable tuples.

The syndrome deficit follows from the weights alone by Walsh inversion.
At $p_+$, with $L=1-4p_+/3$, its value is
$2^{-3}\sum_y v_y\log v_y$, where
$v_y=\sum_i(-1)^{y\cdot i}L^{w_i}$. All $v_y$ used in the computation are
checked positive. The sum of seven single-direction ambiguity bounds suffices
for 1,574 tuples.

For a fixed nonzero direction $j$, the three two-dimensional subspaces
through $j$ partition the remaining directions outside $\langle j\rangle$.
Write $A=1+R_j$ and let $B_1,B_2,B_3$ be the sums of ratios over the three
disjoint pairs. Since $1+\sum B_i/A\le\prod(1+B_i/A)$,

$$
 K_p(S)\le \sum_{F\ni j,\,\dim F=2} K_p(F)-2K_p(w_j).
$$

Each plane is bounded above by the largest ambiguity over its commuting
rank-two site profiles with the specified three weights. For weights $u,v,w$
a profile with $t$ full-rank sites has $(u+v+w-t)/2$ active sites, and its
three rank-one multiplicities equal this length minus $u,v,w$, respectively.
The script tries the even $t$ with nonnegative integral counts. The subtracted
single-direction term uses a lower bound at the same $p_+$. Trying the seven
choices of $j$ handles another 240 tuples.

For the remaining 16 tuples, enumerate $s_x\ge0$ by subtracting one unit from
each of the three $t_h$ with $h\perp x$ per rank-two site. At the end every
residual must be nonnegative and even, uniquely giving $r_h$. This enumerates
26 profiles in total, counting occurrences across tuples. For a rank-two site,
any two distinct nonzero functionals in $x^\perp$ specify its two Pauli
coordinates. Changing this basis permutes the three nonidentity Paulis and
preserves the error law. The same invariance allows a fixed nonzero Pauli at
each rank-one site. The script evaluates the ambiguity of each resulting
profile directly. All finite-case margins are at least $0.000063119729$ nats.

## Integer verification

The script [verify_rank_three.py](verify_rank_three.py) imports the rational
input and rank-two site constructor from [verify_rank_two.py](verify_rank_two.py).
It uses integer units of $10^{-12}$ nats. To bound $\log x$, first extract an
integer power of two so the mantissa lies in $[1,2]$. For this mantissa let
$t=(x-1)/(x+1)$. The series $2\sum_{j=1,3,\ldots,35}t^j/j$ has tail bounded
by $2/(37\cdot3^{37}(1-1/9))<10^{-12}$. The eighteen downward roundings and
this tail require at most nineteen units of outward adjustment. Negative
exponents of two reverse the interval endpoints for that term.

For each site the ambiguity computation updates the vector of weight differences
$w(E+x)-w(E)$ for all nonzero directions. Integer masses use denominator
$(3\cdot10^6)^n$ over $n$ active sites. At the end $R_x$ equals the error-to-identity
probability ratio raised to the corresponding difference. Summing the log
intervals with these exact masses and rounding outwards verifies the comparisons.
Run on a remote CPU with Python 3.10 or newer.

```sh
python3 verify_rank_three.py
```
