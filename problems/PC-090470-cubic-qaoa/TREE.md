# Global maximum on the depth-three cubic tree

Angular certificate for [PC-90470](https://github.com/OpenRSI-Foundation/physics-commons/issues/3694). The [graph argument](SOLUTION.md) uses this same optimizer. All angles below use $v_j=2\beta_j$.

**Result.** The strict interior maximizer in the radius $5\cdot10^{-8}$ ball in [PROOF.md](PROOF.md) is a global maximizer. Every maximizer is equivalent to it under the symmetries below. The best tree value lies strictly between $0.792398428763$ and $0.792398428764$.

## Reduction

Each mixer variable has period $\pi$ for the objective since the additional global bit flip commutes with cost, mixers and the final observable. Each cost angle can be shifted by $\pi$ if one negates all mixer angles starting at that layer. Indeed the extra cost phase is the product of $Z$ over the odd-degree vertices, which here are all vertices including the leaves. Move it to the end. Simultaneous negation of all variables conjugates the circuit. It therefore suffices to take
$$
 0\le g=\gamma_1\le\pi/2,\qquad |h|,|u|,|v|,|k|\le\pi/2,
 \quad (h,u,v,k)=(\gamma_2,v_1,v_2,\gamma_3).
$$
The same symmetries preserve each edge expectation on a cubic graph.

Before the final mixer write $M$ for the real symmetric two by two matrix of edge correlations in the $Z,Y$ plane, with off-diagonal $(\langle ZY\rangle+\langle YZ\rangle)/2$. At final variable $s=v_3$, the cut expectation is $(1-p^t M p)/2$ for $p=(\cos s,\sin s)$. As the exact rational center has tree value above $0.792398428763$, it suffices to exclude boxes where
$$
                     M+0.584796857526 I\succ0.                 \tag{1}
$$

## Computing the three entries

The history rules in [PROOF.md](PROOF.md) apply. Here are details for the faster evaluation in angle.hpp. Index mismatches by masks, with bits $1,2,4$ denoting ket and bra disagreement at costs $g,h,k$. For the first two bits use $p\in\{0,1,2,3\}$, $x=(x_0,x_1)\in\{\pm1\}^2$ the ket spins, $z=x_0x_1$, and $c_a=\cos a,\ s_a=\sin a$. Write
$$
 W_p(x)=
 \begin{cases}1+c_u z&\text{bits equal},\\i s_u z&\text{bits unequal}.\end{cases}
$$
Let $E_{pq}(x,y)$ be the product over differing bits $j$ of $c_a+i s_a x_j y_j$ with $a=g,h$ respectively. The following normalized overlap of a depth-two subtree is obtained by summing the last diagonal spin and the first spin pair, with each of its two children contributing $1$ or $c_g$ according to the first mismatch. Put $(a,b)=(1,i s_u c_g^2)$ if the low bit is clear, $(a,b)=(c_g,c_u)$ otherwise. Then
$$
 H_p(x)=
 \begin{cases}a&\text{second bit clear},\\c_h a-s_g s_h z b&\text{second bit set}.\end{cases}
$$
For the next subtree define
$$
 D_j(p,x)=\tfrac14\sum_{q:\lfloor q/2\rfloor=j}\sum_y E_{pq}(x,y) W_q(y) H_q(y)^2 y_1.
$$
By simultaneous spin inversion fix the root's third ket spin to $+1$. For a clear third bit the overlap of the attached branch is again $H_p(x)$, by cancellation of the last common cost and the preceding mixer. For a set third bit it is
$$
 H'_p(x)=c_k H_p(x)+i s_k(c_v D_0+i s_v D_1).
$$
Indeed summing the final diagonal branch spin with a spin insertion gives $y_1 c_v$ or $i y_1 s_v$ according to the second bit. Both $H$ and $H'$ have modulus at most one. They are inner products of unit vectors obtained by evolving the attached subtree with the two prescribed boundary-spin histories, since each prescribed spin only adds a unitary one-site phase.

For a three-bit mask $P$ with low bits $p$, form the weight $W_p(x)/4$ times the analogous numerator of the $v$ transition (second and third bits, spin product $x_1$), times $H^2$ or $(H')^2$ respectively. Include another factor $i$ for a set third bit. The factor of two from fixing the third spin cancels the initial $1/2$. For each odd subset $S$ of the three bits, let $X_{P,S}$ be the sum of this weight times the corresponding spin character on $(x_0,x_1,1)$. Even subsets vanish in the original unrestricted sum by spin inversion with a final spin insertion. The sum of absolute prefactors over $x$ for fixed $P$ is at most one, by changing variables to $(x_0 x_1,x_1)$. Thus $|X_{P,S}|\le1$.

For each $P<Q$, expand the central edge over odd subsets $S$ of $P\mathbin{\rm xor} Q$. The term is the real part of
$$
 X_{P,S} X_{Q,S} i^{|S|}\prod_{j\in S} s_{\gamma_j}
                 \prod_{j\in (P\mathbin{\rm xor} Q)\setminus S} c_{\gamma_j}.
$$
Double this for equal final bits and add to the corresponding diagonal. For unequal final bits add it once to the off-diagonal. This is exactly the odd-character transform and the last loop in angle.hpp. The pointwise check in test-angle.py compares this scheme to the direct path sum and is supplementary.

## Uniform tensor interpolation

For any fixed unit $p$, each mixed derivative of $p^t M p$ is bounded by multiplying the corresponding generator widths as in [PROOF.md](PROOF.md), now using a norm-one spin observable. In the five-variable order above they are $(29,13,14,6,5)$. For an $N$th derivative in $g$ we can replace $29^N$ by $d_1^N$, with $d_1$ given by interpolation.py. Indeed on the initial plus state the cut cost has the binomial distribution with 29 independent fair bits, since on a tree a root spin and all edge differences are independent. Write $\mu_l$ for its centered moment of order $l$. The product rule for the initial bra and ket and weighted Cauchy-Schwarz give a factor at most
$$
 \sum_{j=0}^N {N\choose j}\sqrt{\mu_{2j}\mu_{2N-2j}}
 \le \left(2^N\sum_{j=0}^N {N\choose j}\mu_{2j}\mu_{2N-2j}\right)^{1/2}
 \le d_1^N.
$$
The other derivatives act on the later observable and so are compatible with this improvement.

On each box use the tensor product of degree $N-1$ Lagrange interpolants on the rational nodes in interpolation.py. Let $L_j$ interpolate one coordinate and $R_j=I-L_j$. On width $\Delta_j$, the one-dimensional pointwise interpolation error is bounded by $\Delta_j^N$ times the supremum of the $N$th derivative times
$$
 \epsilon_N=\max_{0\le t\le1}\left|\prod_i(t-t_i)\right|/N!.
$$
The script bounds the maximum from above by expressing the nodal polynomial in the Bernstein basis, subdividing eight times at midpoints and taking the largest absolute control coefficient. All operations up to the final outward allowance are rational. Expand $I-\prod_j(I-R_j)$ over nonempty subsets. Applying the one-dimensional error formula successively is valid since each derivative commutes with the other coordinate interpolants. Hence the matrix error in operator norm is at most
$$
                \prod_j (1+\epsilon_N(d_j\Delta_j)^N)-1.          \tag{2}
$$
Here $d=(d_1,13,14,6,5)$. There is no need to multiply by interpolation Lebesgue constants.

The same script gives the rational change-of-basis matrices from nodal values to Bernstein coefficients. For the monomial $t^j$ the coefficient at index $i$ of degree $n$ is $\binom i j/\binom n j$ with zero for $i<j$. A positive definite test at every matrix coefficient with the error subtracted implies (1) by nonnegative partition of unity. Upon failure, global.cpp subdivides the interpolant by the midpoint de Casteljau rule in each of the five directions, trying the test after each split. The bound (2) stays fixed for these subtests. At the end of a full round only surviving subboxes receive fresh samples.


## Arithmetic budget

The certificate uses round-to-nearest binary long double with at least 64 significand bits, without reassociation or contraction. Take $u_0=6\cdot10^{-20}$. In the following error accounting a number in the error column means an **absolute** error in units of $u_0$. Roundoff of any ordinary real operation is bounded by $u_0$ times the magnitude of its result, with an additive $10^{-100}$ allowed throughout for tiny results. The generous upward rounding in the bounds below absorbs these additive terms.

Interpret the endpoints in real arithmetic using the exact decimal $1.570796326794897>\pi/2$ (for example by the alternating series in Machin's formula). The integer subdivisions and halvings never create gaps in these ideal boxes. Allowing the initial constant conversion, division, multiplication, subtraction, up to fourteen endpoint additions and interpolation-node formation costs less than $60u_0$ per coordinate. The dyadic steps after the initial division are exact. The Taylor recurrences in trig use cosine through degree 28 and sine through 29. For $|x|\le1.58$ the discarded tail is below $10^{-26}$. Each absolute monomial is affected by at most $4\cdot14+2$ roundings in its expanded recurrence, counting instances of the squared argument with multiplicity. More precisely the sum of the individual error bounds is at most
$$
 1.01 u_0 \sum_{j\ge0}(4j+3)
 \left(\frac{1.58^{2j}}{(2j)!}+\frac{1.58^{2j+1}}{(2j+1)!}\right)<60u_0.
$$
For a term with $j$ factors, include $j$ squared-argument roundings, $j$ multiplications, $j$ divisions, at most $j+1$ additions and a possible final multiplication. This leaves ample room for using error 200 for either trigonometric function, including the node displacement.

For clarity, the following bounds use complex modulus. The roundoff on a complex multiplication of computed numbers $a,b$ is at most $5u_0 |a||b|$ plus the tiny absolute allowance, by expanding the two real components. For addition use $u_0(|a|+|b|)$. To propagate operand errors $e_a,e_b$ through multiplication, add $|a|e_b+|b|e_a+u_0 e_a e_b$ in error units, with exact operand magnitudes in this expression.

| Quantity | Exact magnitude bound | Absolute error units |
|---|---:|---:|
| One edge phase | 1 | 400 |
| One transition numerator | 2 | 210 |
| $H$ | 1 | 1,500 |
| Each summand of $D_j$, including the quarter | 1/2 | 2,100 |
| $D_j$ (eight terms) | 4 | 17,000 |
| $i(c_v D_0+i s_v D_1)$ | 8 | 36,000 |
| $H'$ | 1 | 40,000 |
| Root prefactor, before the overlap square | 1 | 230 |
| A transformed weight $X_{P,S}$ | 1 | 85,000 |

For example the first term of $H$ costs at most 410, the second at most 1,040. In a summand of $D_j$ the two edge factors and two overlaps contribute at most $(800+3000)/2$ before arithmetic and transition errors. For the last row, use the sum of absolute prefactors at most one, so the first-order errors from the two overlap factors total at most 80,000. Four prefactor errors and the arithmetic fit in the remaining 5,000. The trigonometric product in the central edge has error at most 620. Each undoubled odd-character contribution thus costs at most 172,000. In a diagonal entry there are eight contributions counted twice. In the off-diagonal there are $4(1+2+2+4)=36$. Including summation, the largest matrix row sum of errors is below $10^7 u_0=6\cdot10^{-13}$.

Write $L$ for the integer upper bound on the change-of-basis row norm in weights.hpp. The generated fractions have numerator and denominator precisely representable as integers, checked in interpolation.py. One division supplies each coefficient. Scale each stage of the basis transform by its accumulated norm bound $L^j$ for this analysis. The exact input matrices have norm at most one. Thus per stage the scaled rounding error is at most $100u_0$ in row-sum norm, by at most six products and additions per entry, and the preceding scaled error is propagated with multiplier at most one. The midpoint splits are convex combinations with at most 25 successive averages on a path, at a further scaled cost below $200u_0$. The implementation uses a larger allowance of $2\cdot10^{-12}L^5$. This also covers the final test. In detail, entries at a control point are bounded by $2L^5$. Rounding each diagonal shift and the two products in the determinant check can be modeled by perturbations of the three entries of size at most $100u_0 L^5$ (absorb the product rounding by scaling a diagonal or taking the square root of the relative factor on the squared off-diagonal). The positive $10^{-16}$ increment cannot weaken the test and covers tiny absolute underflows. Finally (2) is evaluated with outward slack in the generated error constant, a further factor $1.00001$ and additive $10^{-14}$, more than the rounding losses from fewer than 100 operations on quantities of magnitude below two in the final product of factors. Powers in each factor are evaluated starting from the small coefficient. This proves that a successful positive-minor test implies (1) on the ideal box.

## Joining the global search to the stationary point

There are $4\cdot10\cdot11\cdot5\cdot4=8800$ initial boxes. The program returns zero unresolved boxes. The only bypass of test (1) is a box whose farthest corner in the first five coordinates is within $0.00026$ of the decimal target vector in global.cpp. Endpoint and distance roundoff together are below $10^{-12}$ in this distance test (one may compare squared distances with this same slack). The rational half-angle center $x_0$ differs from the decimal target by less than $10^{-9}$ per coordinate by the alternating arctangent series in near.py. Consequently each such box lies within $r=0.00027$ of the first five coordinates of $x_0$.

Use the final-angle basis rotated by the last coordinate of $x_0$, writing $a,b$ for the diagonal entries and $c$ for the off-diagonal. At the center, $c=-\partial_6 t$ and $b-a=-\partial_6^2 t$. By stationary.py and near.py at the center,
$$
 |c|<2\cdot10^{-11},\quad b-a>0.72,\quad \|\nabla_{1:5}c\|<1/2,\quad \|\nabla^3 t\|_F<8.
$$
For the last estimate, use three consecutive central differences including repeated directions. With $h=10^{-12}$ and displacement $2\arctan(h/2)$, the box-average error plus scaling error is at most $3h\,29^4+29^3 h^2/4$. Rounding the final rational estimates at $10^{-20}$ keeps the entry error below $10^{-5}$.

The vector of six generator widths has Euclidean norm below 36. The off-diagonal of $M$ satisfies the same derivative bounds as its quadratic forms by polarization. Hence over the remaining five-dimensional ball
$$
 b-a>0.72-72r>0.70,\qquad
 |c|\le 2\cdot10^{-11}+r/2+36^2 r^2/2<0.000184.
$$
The minimizing eigenvector therefore has final angle displacement at most $|c|/(b-a)<0.00027$ modulo $\pi$, by the double-angle formula. This places every possible optimizer within Euclidean distance $R=0.0004$ in **six** dimensions. Over this whole ball the operator variation of the Hessian of $t$ is at most
$$
                 8 R + 36^4 R^2/2 < 0.14
$$
by the third derivative estimate at the center and the global fourth derivative bound. The center negative Hessian dominates $0.19994 I$ by stationary.py. Thus the ball is strictly concave. The interior stationary point already certified in the radius $5\cdot10^{-8}$ ball is the only possibility. The upper numerical bound on $t_*$ follows from the rational center bound in stationary.py plus $2\cdot10^{-11}\cdot5\cdot10^{-8}$ by concavity.

## Reproduction

On a remote x86-64 Linux CPU with GCC and ordinary Python 3, keep these sources with the original spin-history modules. Use the default nearest rounding mode. The full run is in [tree-cert.log](tree-cert.log), and the tightened upper check on the center is in [center.log](center.log).

~~~sh
python3 stationary.py
python3 near.py
g++ -O3 -std=c++17 -ffp-contract=off checkangle.cpp -o checkangle
python3 test-angle.py
python3 interpolation.py > weights.hpp
g++ -O3 -std=c++17 -ffp-contract=off -fopenmp global.cpp -o glcert
OMP_NUM_THREADS=4 ./glcert
~~~

The comparison of 61 angle choices is a diagnostic. The proof relies on the uniform error, full box coverage and the rational derivative checks. The 73 subboxes deferred to local concavity do not represent distinct maxima.

