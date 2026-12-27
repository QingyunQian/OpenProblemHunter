# A sufficient condition at arbitrary stabilizer rank

Use the notation of [the rank-three argument](rank_three.md). The following
bound also applies at the endpoint $p_b$. For a nontrivial stabilizer space $S$,
put $a_x=\lambda^{w(x)}$ for $x\ne0$, and define

$$
 A=\sum_{x\ne0}a_x^2,\qquad
 C=\sum_{x,y\ne0,\,x\ne y}a_x a_y a_{x+y}.
$$

The second sum uses ordered pairs. Let
$$
 g(t)=\frac{(1+t)\log(1+t)-t}{t^2}
     =\int_0^1\frac{1-s}{1+st}\,ds,\qquad g(0)=\tfrac12.
$$
The integral gives a convex decreasing function for $t>-1$. Write the
syndrome density relative to the uniform measure on the dual space as
$1+\delta$, so that
$\delta(y)=\sum_{x\ne0}a_x(-1)^{y(x)}$. With expectation under the uniform
measure, character orthogonality gives
$\mathbb E\delta=0$, $\mathbb E\delta^2=A$, and $\mathbb E\delta^3=C$.
The density is positive because the physical error law has full support and
the independent syndrome functionals give a surjective map. Jensen's
inequality with probability weight $\delta^2/A$ gives

$$
 D_{p_b}(S)=\mathbb E[\delta^2 g(\delta)]\ge A g(C/A).
$$

Consequently $A g(C/A)>\sum_{x\ne0}K_{p_b}(w(x))$ suffices to exclude
an advantage over hashing throughout $0\le p\le p_b$. For example, the
single-direction bound in [the rank-three argument](rank_three.md) gives
the following sufficient condition at every rank.

$$
 \min_{x\ne0} w(x)\ge6,\qquad C\le\tfrac43 A.
$$

Indeed $K_{p_b}(S)<0.357 A$, while
$g(4/3)=21\log(7/3)/16-3/4>0.357$. The latter comparison follows by
using $2(t+t^3/3+t^5/5)$ at $t=2/5$ as a lower bound for $\log(7/3)$.
By Cauchy–Schwarz, for each fixed $x\ne0$ one has
$\sum_{y\ne0,x}a_y a_{x+y}\le A$. Thus $\sum_{x\ne0}a_x\le4/3$
is a simpler sufficient restriction under the same weight hypothesis.

## An indecomposable family

Take $r$ commuting $X$ generators. Each uses a single common qubit and
its own block of $b$ other qubits. All private blocks are disjoint.
Each generator is support-minimal in the stabilizer space, since its private
block can occur only with its own coefficient and every other generator
adds another private block. In a decomposition on disjoint supports each
such generator must therefore lie in a single factor. All share the common
site, so only one factor can be nontrivial.

Set $q=\lambda^b$, $z=q^2$ and $r=\lfloor 1/(10z)\rfloor$ for sufficiently
large $b$. The stabilizer indexed by a nonempty subset $T$ has weight
$b|T|+(|T|\bmod2)$. The minimum is $b+1$, and $A\ge r\lambda^2 z$.
For the triple sum, dropping the common site from every weight only
increases each summand. The sum including all ordered pairs is then
$(1+3z)^r$, since each generator index is absent from all three masks
or occurs twice. Removing pairs with either mask empty or the two masks
equal gives

$$
 C\le (1+3z)^r-3(1+z)^r+2
 \le \sum_{j\ge2}\frac{(3rz)^j}{j!}
 \le \frac{(3rz)^2}{2(1-3rz)}.
$$

Since $rz\le0.1$ and $\lambda^2>0.569$, it follows that
$C/A\le0.9/(1.4\cdot0.569)<4/3$. The criterion therefore applies even
though $\sum_{x\ne0} a_x\ge r\lambda q$ diverges as $b$ grows.
