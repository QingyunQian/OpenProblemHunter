# Sharp delivery count for the abstract readout problem

This section separates the number of distinct noisy deliveries from the number of input-output incidences. Consider the no-feedback interface in [the lower bound](feedback.md) with no side register, fixed wiring, and a reliable deterministic readout. For each delivery at most $q$ output functions may read it, where $1\le q\le W$. Count the distinct delivery locations, including repeated deliveries of the same quantity.

Fix $0<p<1$, $0<\epsilon<1$. The smallest possible count to sample $W$ fair signs within TV error $\epsilon$ satisfies

$$
 M_{\min}(W,q)=\Theta_{p,\epsilon}\left(W\max\left\{1,\frac{\log W}{q}\right\}\right).
$$

This holds for independent replacement by arbitrary fixed signs. It also holds for the larger class in which the fault set is sampled independently of the raw bits, obeys the local stochastic bound, and its corruptions can process the hit bits jointly with arbitrary independent randomness. No access to the untouched bits is granted to a corruption. The upper bound uses fresh independent fair bits **before** the noise, and none at decoding. The decoder and its wiring are chosen before the attack.

## Converse

Even without faults the output has support at most $2^M$. Thus $M\ge W+\log_2(1-\epsilon)$. By (3) of [feedback.md](feedback.md), all but $o(W)$ of the individual sets in any fixed readout have size at least $c_p\log W$. Hence $qM\ge\sum_i |S_i|=\Omega_p(W\log W)$. This proves both necessary bounds for arbitrary upstream data. The constants do not depend on $q$.

## Construction

Use binary notation. Take $W\ge2$, $b=\min\{q,\lceil\log_2 W\rceil\}$ and partition the outputs into groups of size at most $b$. For each group of size $h$ take a separate bank of $n$ independent uniform input bits, independent also across groups. Decode by a fixed binary $h\times n$ matrix $A$.

For any fault set $F$, consider the columns outside $F$ in this bank. If they have full row rank, they supply a uniform vector of $h$ output bits independently of everything the corruptions see. Given $F$, if every bank has this property, the full output is uniform, including in the presence of correlations between corrupted bits in different banks. Thus TV error is at most the probability that some matrix loses rank.

A rank loss implies that for some nonzero $u\in\mathbb F_2^h$, all the columns in the support of $u^T A$ have been hit. Its probability is at most

$$
 J(A)=\sum_{u\ne0}p^{\operatorname{wt}(u^T A)}
$$

by a union bound. With iid uniform entries in the matrix,
$\mathbb E_A J(A)=(2^h-1)((1+p)/2)^n$.
Take for all banks

$$
 n=\left\lceil\frac{b\ln 2+2\ln W+\ln(1/\epsilon)}
 {\ln(2/(1+p))}\right\rceil.
$$

Fix a matrix with $J(A)\le\epsilon/W^2$ for each required size. This is a uniform bound over admissible fault laws. Even $W$ groups cost at most $\epsilon/W$ error. Every input is read by at most $b\le q$ outputs. The number of deliveries is $\lceil W/b\rceil n$, giving the claimed order.

One may use any fixed rational upper bound on $p$ strictly below one and a rational error budget strictly below $\epsilon$. For each size, choose columns one by one by conditional expectation. With $t$ columns fixed, the conditional mean equals the partial sum of the same form on these columns times $((1+p)/2)^{n-t}$. Some next column does not increase it. Trying all $2^h$ possible columns against all $2^h-1$ vectors is polynomial in $W$ because $h\le\lceil\log_2 W\rceil$. The smallest sufficient $n$ can be selected by comparing rational powers.

## Consequence and limit

Logarithmic congestion already permits a linear number of distinct deliveries. Conversely, if at most $O(W)$ deliveries are available per tick, the necessary number of ticks is $\Omega(\max\{1,\log W/q\})$ for this family. The construction assumes free, reliable processing **after** the bank. It only addresses the sampling interface. It is neither a reliable implementation of that processing with faulty components nor a compiler for general quantum circuits. The original time-overhead conjecture remains open.
