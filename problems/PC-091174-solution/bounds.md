# A two-component rearrangement bound and a higher-moment plate

For the normalization of PC-91174 I obtain

```math
\boxed{10.03603 < D_* < 10.392745.}
```

These finite certificates complement the characterization in [the main proof](proof.md). They need no grid search. The first inequality applies to **all** the admissible plates. The second uses just one explicitly specified plate. I make no optimality claim for that example.

Zhang and Cui gave the dual force and projection identities and strict bounds in [the proposal](https://github.com/DelicateNorman/edgewise-stokes-plates/blob/3ad4479aa9d69cbdf2722df4ea08124925962465/proof.md). Subsequently to my [original characterization](https://github.com/QingyunQian/OpenProblemHunter/tree/8460cf2e0d792eeb851c063786add5e9868ec56c/problems/PC-091174-solution), Denis Titov gave a deterministic selection and $`9.814891<D_*<10.393151`$ in [submission 11085](https://github.com/OpenRSI-Foundation/physics-commons/issues/11085). The upper certificate here extends [his Section 5](https://github.com/DTitovAI/physics-commons-research/blob/c3933bb2dfee276358bc442380f822d8071e756d/pc-91174/proof.md) from the second to the twelfth moment and changes the shape. For the lower side I work on the velocity trace, combining two anisotropic rearrangement inequalities through a frequency-dependent matrix comparison.

## 1. A scalar lemma on the plane

Use angular means $`\langle\cdot\rangle`$, $`n=(\cos\phi,\sin\phi)`$, $`\xi=|\xi|n`$, and $`A=2I-nn^\top`$. For a scalar or matrix weight $`W`$ use

```math
{\cal E}_W(g)=\frac1{(2\pi)^3}\int_{\mathbb R^2}
 |\xi|\,\widehat g(\xi)^* W(\phi)\widehat g(\xi)\,d\xi.
```

Here $`g`$ is in the real homogeneous Sobolev space $`\dot H^{1/2}(\mathbb R^2)`$, realized in $`L^4`$ by fractional Sobolev embedding, componentwise when needed. In this normalization,

```math
\frac{D(K)}{8\pi}=\min_{g=e_1\ {\rm a.e.\ on}\ K}{\cal E}_{A^{-1}}(g),
 \qquad A^{-1}=(I+nn^\top)/2. \tag{B1}
```

Indeed, the dual squared norm of the pairing with a smooth force is precisely (8) of the main proof, by Plancherel with factor $`(2\pi)^{-2}`$. The constraints are equivalent to all such pairings on the interior since the boundary is null. They are feasible by a smooth cutoff and closed. Projection onto the closed span of the test representers gives (7), proving (B1).

For any bounded, nonnegative, $`\pi`$-periodic angular density $`k`$ define

```math
Tk(\phi)=\frac14\int_0^{2\pi}|\cos(\phi-\theta)|\,k(\theta)\,d\theta,\qquad
 c(k)=\langle k^{2/3}\rangle^{3/2}.
```

If $`g`$ is scalar and equals one a.e. on $`K`$, then

```math
{\cal E}_{Tk}(g)\ \ge\ \frac2\pi c(k). \tag{B2}
```


To prove this, write $`J(x)=k(\arg x)/|x|^3`$. The form is a positive universal constant times

```math
\iint (g(x)-g(y))^2 J(x-y)\,dx\,dy.
```

Indeed, Plancherel on increments gives the factor $`2(1-\cos(\xi\cdot(x-y)))`$, and the radial integral of $`(1-\cos(ar))/r^2`$ is proportional to $`|a|`$. The normalization $`T1=1`$ fixes the comparison with the isotropic form. This identity holds first for smooth functions of compact support and extends by density, since $`k`$ is bounded. Convergence in $`L^4`$ identifies the limit of the increments.

Clip $`g`$ to $`[0,1]`$ and take the positive part after subtracting $`\epsilon\in(0,1)`$. The resulting $`w`$ has no larger energy by the pointwise contraction. It is bounded with support of finite measure since $`g\in L^4`$. For $`M>0`$, let $`J_M=\min(J,M)`$, an integrable kernel. Its symmetric decreasing rearrangement is

```math
J_M^*(x)=\min(c(k)|x|^{-3},M),
```

since for $`0<s<M`$ the measure of the superlevel set is $`\pi s^{-2/3}\langle k^{2/3}\rangle`$. In the double integral for $`w,J_M`$, the two diagonal terms are unchanged by rearrangement. The integral of $`w(x)w(y)J_M(x-y)`$ can only increase by the three-function [Riesz rearrangement inequality, Theorem 4.1](https://www.math.utoronto.ca/almut/rearrange.pdf). Thus the double integral can only decrease upon rearranging both $`w`$ and $`J_M`$. Pass to $`M\to\infty`$ by monotone convergence of the nonnegative squared differences.

The rearranged $`w^*`$ equals $`1-\epsilon`$ a.e. on the unit disk by the area constraint. For $`c(k)>0`$ it has finite isotropic energy, and belongs to $`\dot H^{1/2}`$ by the increment identity for $`L^2`$ functions. The scalar isotropic minimum for value one on that disk is $`2/\pi`$. In fact the corresponding test norm in (8) uses $`1/|\xi|`$. Its square is one half the angular integral of the squared $`L^2`$ norms of the line projections. At unit mass this is at least $`\pi/2`$ by Cauchy–Schwarz on intervals of length two. Projecting uniform probability on the unit sphere realizes the bound in the limit, by truncation and interior approximation as in Section 2 of the main proof. Scalar duality as in (B1) gives the reciprocal. We obtain (B2) by letting $`\epsilon`$ decrease to zero. The case $`c(k)=0`$ is immediate.

## 2. Couple two scalar traces

The input integers in [bounds.py](bounds.py) specify

```math
q(x)=\frac{999999}{10^6}\frac{1}{10^{10}}
 \left(\sum_{j=0}^{18} a_j\cos(jx)+\sum_{j=1}^{18} b_j\sin(jx)\right),
 \qquad r=5958624352/10^{10}.
```

Here $`a,b`$ are `A_NUM` and `B_NUM`, respectively. The constant coefficient dominates the sum of the absolute values of all other coefficients. Put

```math
p_\pm=(1,\pm r)^\top,\qquad k_\pm(\theta)=\tfrac12 q(\pm2\theta)^3.
```

The key test is the matrix inequality for **every** $`\phi`$

```math
A^{-1}\succeq (Tk_+)p_+p_+^\top+(Tk_-)p_-p_-^\top . \tag{B3}
```

Given (B3), apply (B2) to $`p_\pm^\top g`$, which both equal one on the plate. Their two weighted energies sum to at most the energy in (B1), with no symmetry condition on $`K`$ or $`g`$. With $`m=\langle q^2\rangle`$ this proves

```math
D(K)\ge16(c(k_+)+c(k_-))=16m^{3/2}>10.03603. \tag{B4}
```

The strict comparison is the rational test $`256m^3>(1003603/100000)^2`$.

For clarity, set $`u=\cos(2\phi)`$ and $`v=\sin(2\phi)`$. Integrating the cosine kernel against the harmonics $`\cos(2j\theta),\sin(2j\theta)`$ gives the common multiplier $`(-1)^j/(1-4j^2)`$. Write

```math
T\{q(2\,\cdot)^3\}(\phi)=E(u)+v O(u)
```

by applying this multiplier after cubing. Under reflection the odd part changes sign. The difference in (B3) is exactly

```math
\begin{pmatrix}
 (3+u)/4-E & v(1/4-rO)\\
 v(1/4-rO)&(3-u)/4-r^2E
 \end{pmatrix}.
```

Its lower right entry and determinant, using $`v^2=1-u^2`$, are positive polynomials on $`[-1,1]`$ of degrees 54 and 108. Section 4 describes two rational verifications. In particular no angular sampling assumption enters the bound.

## 3. One competitor and six vector constraints

For the unscaled plate take the support function

```math
H(\phi)=1+10^{-9}\sum_{\ell=1}^{14} h_\ell\cos(2\ell\phi),
```

with $`h`$ given by `H_NUM`. Its positivity follows by the triangle inequality and $`H+H''>0.17`$ by a polynomial check. Thus $`Hn+H'n^\perp`$ describes a strictly convex boundary with outward normal $`n`$ and speed $`H+H''`$. Indeed its projection on any unit direction is maximal at the matching normal by differentiating. By the area formula the unscaled area is $`\pi d`$ with

```math
d=\langle H(H+H'')\rangle=\frac{1727675133579881323}{2000000000000000000}.
```


For any force test of (7) with total $`F=(1,F_2)^\top`$, its line integral $`g_n(t)`$ is supported in $`[-H,H]`$ by central symmetry of this example. In $`\mathcal I(f)/\pi=\langle\int g_n^\top A g_n\,dt\rangle`$, split $`g_n=F/(2H)+w_n`$ on that interval. The two terms are orthogonal. The constant term contributes at least $`\langle(3-u)/(4H)\rangle`$ since the $`F_2`$ cross term averages to zero and the square has positive coefficient.

Use the following vector trigonometric polynomials, with $`x_{j\ell},y_{j\ell}`$ the two lists in row $`j`$ of `MOMENTS` starting at $`\ell=j+1`$,

```math
P_j=10^{-8}\sum_{\ell=j+1}^{20}
 \begin{pmatrix}x_{j\ell}\cos(2\ell\phi)\\y_{j\ell}\sin(2\ell\phi)\end{pmatrix},
 \qquad V(t,\phi)=\sum_{j=1}^6 P_j\left(t^{2j}-\frac{H^{2j}}{2j+1}\right).
```

Each power moment $`\int t^{2j}g_n(t)\,dt=\int (n\cdot x)^{2j} f(x)\,dx`$ has angular frequencies at most $`2j`$, so its angular pairing with $`P_j`$ vanishes. Also $`V`$ has zero integral in $`t`$ and $`\langle H^{2j}P_{j,2}\rangle=0`$ by parity. Therefore

```math
\left\langle\int V^\top w_n\,dt\right\rangle
 =-\sum_{j=1}^6\left\langle\frac{H^{2j}P_{j,1}}{2j+1}\right\rangle.
```

The square of $`w_n-A^{-1}V`$ in the $`A`$ metric is nonnegative. Integrating the centered powers in $`V^\top A^{-1}V`$ and using $`1/H\ge G=\sum_{\ell=0}^{25}(1-H)^\ell`$ gives

```math
\begin{aligned}
 \frac{\mathcal I(f)}{\pi}&\ge B,\\
 B&=\left\langle\frac{3-u}{4}G
 -2\sum_{j=1}^6\frac{H^{2j}P_{j,1}}{2j+1}
 -2\sum_{i,j=1}^6 L_{ij}H^{2i+2j+1}P_i^\top A^{-1}P_j\right\rangle,\\
 L_{ij}&=\frac{1}{2i+2j+1}-\frac1{(2i+1)(2j+1)} .
 \end{aligned} \tag{B5}
```

The geometric remainder is $`(1-H)^{26}/H\ge0`$. Thus a lower bound on the energy of **every** normalized signed load gives an upper bound on drag by (7), including the possibility of transverse force. Scaling the example by $`d^{-1/2}`$ gives

```math
D_*\le\frac{8}{\sqrt d\, B}<10.392745.
```

The final test verifies $`B>0`$ and $`dB^2(2078549/200000)^2>64`$.

## 4. Two ways to check the constants

All input data are integers or fractions in `bounds.py`. Floating-point optimization was used to find them. The proof uses only rational arithmetic after the data are specified.

* [bounds.py](bounds.py) represents angular functions as $`a(u)+v b(u)`$, expands harmonics by the Chebyshev recurrence and computes means with $`\langle u^{2i}\rangle=4^{-i}\binom{2i}{i}`$. Odd powers of $`u`$ and terms with a single $`v`$ have zero mean. For a degree $`N`$ polynomial in $`u`$ write $`p(2t-1)=\sum c_i t^i`$. Its Bernstein coefficients are $`\sum_{i\le j} c_i\binom{j}{i}/\binom{N}{i}`$ for $`0\le j\le N`$. Strictly positive coefficients certify positivity since the basis is nonnegative and sums to one. Subdivide at the midpoint by repeated adjacent averages when needed. The code clears denominators at each step. Four subintervals suffice for the determinant.
* [laurent.py](laurent.py) uses $`z=\exp(2i\phi)`$, storing each Laurent polynomial multiplied by a known power of $`z`$. It represents a sine series by $`i`$ times that series, so products of two such factors carry a minus sign. It obtains means as constant terms. For an even series of order $`N`$, multiply by $`(1+s)^N`$ where $`s=\tan^2\phi`$. This gives a polynomial because $`\cos(2j\phi)`$ is the real part of $`(1+i\tan\phi)^{2j}/(1+s)^j`$. Check positivity on $`[0,1]`$ for this polynomial and its degree-$`N`$ reversal. On each interval $`[j/16,(j+1)/16]`$ substitute $`s=(j+(j+1)t)/(16(1+t))`$, clear $`(1+t)^N`$ and check all power coefficients positive. This includes the endpoints by the constant and leading coefficients.

Both routes give identical exact rationals $`m,d,B`$. For orientation, $`16m^{3/2}`$ is about $`10.03603892`$ and $`8/(\sqrt d\,B)`$ about $`10.39274419`$. These two numbers are comparison values. The exact answer and its stopping rule are (3)–(4) in [the main proof](proof.md).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
