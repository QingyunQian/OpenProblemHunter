# A four-step obstruction at every real exponent at least five

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let $r>1$ solve $r^3=r^2+r+1$. No symmetric, degree-$p$ homogeneous real function $V$ on nonnegative triples can satisfy
$$
    V(x,y,z+b)+(x+y)^p\le r^p V(x,y,z)+b^p
$$
for all $x,y,z,b\ge0$ when $p\ge5$. Together with [the quartic certificate](power.md), this makes four the largest admissible integer exponent for this particular single-wire estimate. The obstruction does not require $V$ to be polynomial. It leaves open the interval $4<p<5$.

Index the three coordinates from zero. Take the period-four sequence of receiving coordinates $a=(0,0,1,2)$ and injections $b=(10,12,11,9)$. Use the periodic solution
$$
 Y_{t+1}=(Y_t+b_t e_{a_t})/r,\qquad
 Y_t=\sum_{j\ge1}r^{-j} b_{t-j}e_{a_{t-j}} .
$$
Write $z_t$ for the sum of the two coordinates of $Y_t$ other than $a_t$. By symmetry we may always put the receiving coordinate last. By homogeneity the estimate would give $r^p V(Y_{t+1})+z_t^p\le r^p V(Y_t)+b_t^p$. Summing over one period implies $\sum_t z_t^p\le\sum_t b_t^p$.

The geometric series gives
$$
 z_t=\frac{\displaystyle\sum_{1\le j\le3,\ a_{t-j}\ne a_t}
                   b_{t-j} r^{4-j}}{r^4-1}.
$$
Each expression decreases with $r$ by its positive series. Substituting the upper bound $46/25$ for $r$ gives
$$
 z>\frac{(36448100,19808750,48894550,49824900)}{4086831}
    >\frac{(891,484,1196,1219)}{100}.
$$
Sort $q=(891,484,1196,1219)$ and $100b$ separately in descending order, and take their coordinatewise fifth powers. The four prefix sums for the first vector minus those for the second are
$$
 (203329634002099,\ 1039943193937075,\ 601493308502526,\ 37563231293950),
$$
all positive. This contradicts the required power sum inequality at $p=5$.

For $p>5$ set $s=p/5>1$. If sorted nonnegative vectors $u,v$ satisfy all the prefix inequalities in this direction, then $\sum_i(u_i-t)_+\ge\sum_i(v_i-t)_+$ for every $t\ge0$. Indeed each side is the maximum over prefix lengths $k$, including zero, of the prefix sum minus $kt$. Integrate against $s(s-1)t^{s-2}$, using $x^s=s(s-1)\int_0^x(x-t)t^{s-2}\,dt$. Thus the prefix comparison gives $\sum_i q_i^p\ge\sum_i(100 b_i)^p$. Since $100z_i>q_i$, the required inequality again fails.

The restrictions here concern one-wire inequalities with exchanged powers $b^p$ and $(x+y)^p$. They do not give an upper bound on improvements from general two-wire estimates.
