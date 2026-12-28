# Integer bounds on the two increments

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is the finite part of [the proof](proof.md). The accompanying [program](check.py) uses integer arithmetic and rational numbers with no floating point decisions. It covers center weights $1,\ldots,15$ and gives the base constant for every larger weight.

## Noise and direction of rounding

Write $L=75487766/10^8$ and $U=75487767/10^8$. The signs of $x^3+x^2-1$ give $L<\lambda<U$. Use the slightly noisier law of bias $L$ for every observation and syndrome bound. By (3) and its monotonicity argument this suffices. The selected observations also degrade separately as $L$ decreases. Use $U^{2w}$ to divide a positive lower bound on the difference. For the upper bound on $K_{16}/\beta^{16}$ divide the entropy upper bound by $L^{32}$.

## Finite list of tests

Enumerate all nondecreasing tuples of positive even overlaps summing to at most $w$, including the empty tuple. For each, the following list gives the retained binary side counts and any syndrome signs to condition on. Additional observations or conditioning can be dropped in the directions needed.

* With no neighbors use neither. With one overlap $m$, all $s=W-m$ exterior sites are available. If $s<3$ use this count and condition on that neighbor's syndrome. Otherwise use $\max(3,w-m)$ observations and no neighbor sign.
* With two or more neighbors use $\lceil(w-m_j)/2\rceil$ observations per neighbor and no other syndrome signs except in the next two cases.
* For $w=4$ and overlaps $(2,2)$, use $(2,2)$ if both weights are at least five or the two exterior supports are disjoint. If just one has weight four and the supports meet, use $(1,2)$ with the lighter one first and condition on its syndrome sign. If both weights are four and the supports meet, the exterior supports coincide since they intersect evenly and each has size two. This is the triangle case. Use $(1,1)$ and condition on both signs.
* For $w=6$ and overlaps $(2,4)$, use $(2,1)$ and condition on the second sign if the second weight is six. Otherwise use $(2,2)$ without conditioning.

In the two special cases the counts follow from the disjoint site allocation in the proof. When two exterior sets are disjoint we may retain all desired sites independently.

## Receiver lower bound

For a sign of mean $u$, its deficit from $\ln2$ is bounded below by
$$
              f_{16}(u)=\sum_{j=1}^{16}
                 \frac{u^{2j}}{2j(2j-1)}
$$
by dropping positive terms in the series for $f$. Without conditioning use $u=L^w$. With one neighbor of weight $W$ and overlap $m$, the neighbor sign $v=\pm1$ has probability $(1+vL^W)/2$. Use
$$
        u_v=\frac{L^w+vL^{w+W-m}}{1+vL^W}.
$$
The product of the two signs has mean $L^{w+W-m}$ because distinct Pauli labels never cancel at the overlap. In the triangle each of the three syndrome signs has mean $L^4$. Each pair product and the triple product have mean $L^6$. Thus for the two neighbor signs $v,t$ the probability is $M/4$ and the conditional center mean is
$$
   M=1+(v+t)L^4+vtL^6,\qquad u_{v,t}=(L^4+(v+t+vt)L^6)/M.
$$
Average $f_{16}$ over the retained signs in each case.

## Ambiguity upper bound

Let $A=(1+3L)/4,\ B=(1-L)/4,\ C=(1+L)/2,\ D=(1-L)/2$. A fair input bit is observed in independent blocks after the neighbor bits are averaged. By symmetry compute the posterior surprisal when this input is zero.

In a shared block of $m$ sites, let $i,j,r,t$ count outputs $(0,0),(0,1),(1,0),(1,1)$ respectively. Let $e$ be the number of ones in the $s$ binary observations of the neighbor. Write $P_j=A^j B^{m-j}$, $h=C^{s-e}D^e$ and $g=D^{s-e}C^e$. The two likelihoods of this output for center inputs zero and one are
$$
                  (P_i h+P_j g)/2,\qquad (P_r h+P_t g)/2.
$$
Use the multinomial count times $\binom{s}{e}$ and weight by the first likelihood. For the pure block with $d=w-\sum m_j$ sites use counts $i,j$ of zero and the center shift, with a third category for the two remaining symbols. The first likelihood including this last multiplicity is $A^i B^j(2B)^{d-i-j}$, and the second exchanges $i,j$.

For each output round the base-two log of the ratio of the second likelihood to the first upwards to a multiple of $1/G$. The grids are $G=256$ for $w\le7$, $G=32$ for $8\le w\le15$, and $G=1024$ for the pure weight-16 check. Function `bucket` uses bit lengths of integer quotients of powers. For $n>d$ the bit length of $\lfloor n^G/d^G\rfloor$ is an upper bound on $G\log_2(n/d)$. For $n<d$ use the negative floor of $G\log_2(d/n)$. Accumulate exact rational masses at these integer indices. Independence allows convolution across blocks. At each total index $k$, the function $\ln(1+2^{k/G})$ then bounds the surprisal from above.

For completeness, `upper_powers` brackets $2^{1/G}$ by bisection after scaling by $2^{80}$. Its repeated rounded-up products bound all fractional powers. After splitting off the integer exponent, the logarithm of a rational $x\ge1$ is evaluated by reducing to $1\le y\le2$ and using
$$
 \ln y=2\sum_{j\ge1,\ j\ {\rm odd}}
         \frac{((y-1)/(y+1))^j}{j}.
$$
Every multiplication and division in the series is rounded up on the same scale. The tail after $j=59$ is at most $2(1/3)^{61}/(61(1-1/9))<2^{-80}$. Add one unit for it. The same formula at $y=2$ gives the upper bound on $\ln2$.

The [output](checked.txt) records the smallest certified normalized difference for each weight, rounded down to millionths, and the corresponding test. All 283 bounds exceed $10^{-3}$. The one-bit weight-16 constant is bounded above by $0.246820$, below $0.249$ as required.
