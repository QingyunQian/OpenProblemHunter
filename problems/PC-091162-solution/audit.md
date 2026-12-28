# Independent checks on the error budget

No numerical solution of an instance of the large linear program is used.

## Counting cuts

The fixed-grid alternative fails as a counting argument. Arbitrarily many short disjoint time intervals can map to $`s`$ ranges each straddling a grid line. One can instead charge cuts by integrating over a single translation $`a`$ of the grid. For any $`[u,v]`$ the identity

```math
\int_0^{W/N}\sum_{k\in\mathbb Z} {\bf1}_{(u,v)}(a+kW/N)\,da=v-u
```

shows that only the sum of the separate ranges matters. Seam jumps do not enter. One can avoid the finitely many grid offsets through endpoints when making the average argument. Extra cuts at time boundaries are paid once over the entire aperture.

## Reversed ray order and coincident time stamps

Consider two earlier endpoints with linearized arrival values $`Y_0,Y_1`$ at a later label. They can be oppositely ordered to the two emission values. For fractional position $`v`$ in the earlier untrimmed interval, the affine law gives $`(1-v)Y_0+vY_1`$ exactly. Thus the side test is sufficient in either ordering. If a later interval begins at $`a_l`$, the lower-side test bounds the earlier beam by $`a_l+E`$ before realization. Its separation from the trimmed lower end is at least

```math
\delta^2/2-E =3\delta^2/8.
```

The rational-coefficient and time error consumes at most $`(2L+1)h\le3\delta^2/1000`$ plus a term vanishing with $`N`$. The upper-side case is symmetric. The argument includes $`D_{qjj}=0`$ when two labels agree. Assigning new controls by rescaling the earlier law to fit the shortened interval could invalidate this test. Restricting the original law preserves it.

## Horizontal and vertical capacity

From $`h\le\delta^2/1000`$, $`\delta\le1/100`$, $`T<0.694`$ one gets $`T^+<0.70`$. In particular $`\gamma\alpha^2 T^+ \le (1-4\delta)(T+h)<T`$ and $`\gamma(1+\delta)<1`$. The reserved load is at most $`70\delta`$, all other time losses together have upper limit at most $`6\delta(0.70)+2\delta`$, and the usable interval is at least $`89\delta`$. Its safety margins are macroscopic at fixed $`\delta`$. Ordinary cells have gap at least

```math
\alpha W(1/\gamma-1)/N=40L\alpha/(\gamma N)> 2L/N .
```

So end contacts cannot occur even between the last facet of a cell and the first facet of the next cell. The limits here always send $`N`$ to infinity first.

## Two checks in physical coordinates

For the chronological endpoints of a single job the duration is $`\alpha^2\ell/N`$. The affine trajectory from its prescribed top to its prescribed bottom has slope exactly $`-1`$ in $`s`$ versus $`t`$. The actual trajectory has derivative between $`-1`$ and $`-1+2\lambda/N`$. Hence the discrepancy in physical height is at most $`2\cosh(3)\cdot 2\lambda W/N^2`$ once the motion stays in $`[0,3]`$. It cannot use up a positive constant times $`1/N`$ of angular clearance.

Also the time integrand measured directly in $`x`$ is $`\sqrt{(d+u)^2+(6-f)^2}-(6-f)`$. Its derivative with respect to $`u`$ at fixed point is in $`[0,1]`$. Since $`dx=d\,dt`$ this gives the even smaller error $`2\lambda/N`$ per unit $`t`$ in replacing it by $`g`$.

## Point-target tests

Run `python point.py` with python-flint (tested with 0.9.0). It uses 160-bit Arb balls to evaluate the antiderivative, check the earlier benchmark against the corrected limit and bound the cost of each explicit layout. Strict interval comparisons test positive lengths and both height restrictions. Pairwise clearance follows exactly from the disjoint interiors proved in [point.md](point.md). The four finite layouts are illustrations of the two-facet construction. Neither limiting statement relies on extrapolation.

The $`b=0`$ upper construction also works at all positive widths by aiming at the left endpoint of the receiver. The lower estimate allows the entire width, including nonmonotone targeting within a single facet.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
