# PC-90528 · At least 162 Pauli settings for four-body coverage on 100 qubits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

## Scope

This is a finite lower bound. It improves the endpoint 159 in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721) by using a projection for each column separately. It leaves the optimal value, the three-body problem and the asymptotic constants open. As in that proposal a setting is a row in the ternary alphabet X, Y, Z, and every four columns must display every ordered four-letter word.

Suppose a covering array with at most 161 rows exists. Repeat arbitrary rows to reach exactly 161. Repetition preserves coverage.

## Every pair cell has at least 17 rows

Fix two columns and two prescribed letters. In the rows agreeing with them, every pair of the remaining 98 columns must display all nine ordered pairs. If the cell has at most 16 rows, pad it to 16 by repetition.

Permute the 16 rows uniformly. For any one of the 98 columns, consider the event that one symbol class comes entirely before a different class. Such events in distinct columns are disjoint. Indeed if classes A precede B and C precede D, one row of A intersect D would have to come both before and after a row of B intersect C.

For class sizes a,b,c, the probability of this event is

$$
\sum_{(i,j,k)\in\operatorname{cyc}(a,b,c)}
\left[\frac{2}{\binom{i+j}i}-\frac{2}{\binom{16}k}\right].
$$

To see the correction, first count all separated unordered pairs. Subtract once for each class lying wholly before or wholly after the other two. With two separated pairs the common class is extreme, unless all three pairs are separated. In the latter case there are two extremes and the net count is again one. The sum over cycles counts three terms even if sizes repeat.

The minimum over positive sizes summing to 16 is $139/9009$ at $(6,5,5)$ up to order, as checked by the accompanying short enumeration. Thus the sum over columns is at least $1946/1287>1$, impossible. This recovers the proposal's pair-cell bound.

## A projection estimate that sees the individual marginals

Use the unit vectors $u_X,u_Y,u_Z$ in the plane at mutual angles of 120 degrees. They sum to zero and distinct vectors have dot product $-1/2$. Concatenate the 100 vectors in each row. Let $W$ be the span of these 161 row vectors in $\mathbb R^{200}$ and $P$ its orthogonal projector. Then $\operatorname{tr}P\le161$.

Fix column $i$. If a symbol occurs $s$ times, its joint counts with the three symbols of any other column are each at least 17. Thus the three marginal counts are $51+x,51+y,51+z$ for nonnegative integers with $x+y+z=8$. Denote the corresponding planar vectors by $u,v,w$.

Let $R_u,R_v,R_w\in W$ be the sums of the full rows for the three symbol classes in column $i$. In block $i$ these sums equal $(51+x)u,(51+y)v,(51+z)w$. In each other block the 17 copies of each planar vector cancel. The three sums in that block therefore consist of $x,y,z$ residual unit vectors respectively.

Take the two orthogonal unit vectors $e=w$ and $f=(u-v)/\sqrt 3$ in block $i$, extended by zero elsewhere. For any unit $g$ and nonzero $R\in W$,

$$\langle g,Pg\rangle\ge |\langle g,R\rangle|^2/\|R\|^2.$$

Use $R_w$ for $e$. The 99 other blocks have norm at most $z$ each, hence

$$A(z)=\frac{(51+z)^2}{(51+z)^2+99z^2}\le \langle e,Pe\rangle.$$

Use $R_u-R_v$ for $f$. Its own block has squared components $3(102+x+y)^2/4$ on $f$ and $(x-y)^2/4$ on $e$. In any other block the squared norm of the difference is at most $x^2+y^2+xy$, since each cross dot product is at least $-1/2$. Thus

$$B(x,y)=\frac{3(102+x+y)^2}{3(102+x+y)^2+(x-y)^2+396(x^2+xy+y^2)}
\le \langle f,Pf\rangle.$$

These two tests need not use orthogonal row sums. Only the two directions being tested must be orthogonal. The trace of the diagonal block of $P$ is basis independent, so take the largest $A(z)+B(x,y)$ over the three choices of distinguished symbol. If two offsets vanish, the two corresponding sums lie entirely in block $i$ and are independent. Its block trace then equals 2.

There are ten unordered offset triples. The least resulting bound is $7934/4909$ for $(7,1,0)$ up to permutation. Summing all 100 blocks gives

$$161\ge \operatorname{tr}P\ge 793400/4909>161,$$

a contradiction. Consequently $\mathrm{CAN}(4,100,3)\ge162$.

## Verification

Run `python3 -B verify.py` and `python3 -B independent.py` with the standard library. The first program uses the probability identity and unordered triples. The second counts class words by a recurrence, enumerates the other-block differences directly, and checks all 45 ordered triples. Both compare exact rational numbers. Displayed decimal approximations are for reading only.

The combinatorial model and existing lower bound are from [#3721](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721). See also [Hansenne et al.](https://arxiv.org/abs/2408.05730) for overlapping tomography. Codex assisted with the proof and checks.
