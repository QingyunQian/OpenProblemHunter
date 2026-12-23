# Four compatible boundary factors by a mixed log-ratio estimate

For [PC-7693](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7693) we prove exponential error for a restricted class. Work on the square lattice with normalized virtual pairs, and allow site dependence. Suppose, after scalar normalization, that the local Gram operators satisfy $a I\le E_v\le I$ with $1-a<p_c^{\rm site}(\mathbb Z^2)$. Require that the four boundary Gram matrices are diagonal in consistent product bases of their open legs. This includes diagonal vertex weights. It also permits nondiagonal interior tensors if the four boundaries satisfy the stated condition. A sufficient condition is that every exposed leg label is preserved separately by its site's Gram operator. No assumption on a bulk gap is used. General injective gapped tensors are outside this result.

Take aligned top and bottom arcs with a common horizontal span of length at least $\ell$, at distance at least $\ell$ from the ends of $B$. This includes the central choice. Write $W,H$ for the width of $B$ and the common height. Both requested error types are bounded by

$$
\exp\{C(e^{-c\ell}+H e^{-cW})\}-1.
$$

The constants depend on $a$. In particular the stated polynomial aspect restriction gives an exponential bound in $\ell$.

## A local ratio lemma

Contract a graph of virtual pairs with arbitrary local positive weights between $aI$ and $I$. An exposed leg with a fixed basis label can be compressed onto that vector. These order bounds still hold. Use $Z$ for the resulting positive scalar. Changing a single site's weight from $U$ to $V$ changes $\ln Z$ by

$$
\ln\langle V\rangle-\ln\langle U\rangle,
$$

where each bracket uses identity at this site for the normalizing contraction. Each bracket lies in $[a,1]$. If two backgrounds differ only on a set $Y$ at graph distance $s$ from this site, the difference of the log increments is at most $C e^{-cs}$.

Here is the argument, shared with our estimate for [PC-90577](https://github.com/OpenRSI-Foundation/physics-commons/issues/4154). Expand the common sites except the test site into the choices $aI$ and $E_v-aI$. Terms in the identity-normalized denominator are nonnegative, as positive local operators act on disjoint virtual registers. In either network, after any revealed labels, the chance of the second choice is at most $1-a$ since $E_v\le I$. Explore from $Y$ using a common uniform variable at every new vertex in the two networks. Continue past a vertex when either network takes the second choice. A frontier taking the first choice on both sides disconnects the contractions because identity is a product over legs. All factors on the other side of this frontier then cancel. The conditional expectations agree unless a path reaches the test site, and always remain in $[a,1]$. Averaging recovers the two original expectations by the conditional expectation rule, since the next shared uniform is independent of the joint past. The hit probability is bounded by the probability of a path from a neighbor of the test site to distance $s-2$ in independent site percolation with parameter $1-a$. This decays exponentially by the [subcritical decay theorem](https://www.cambridge.org/core/books/abs/percolation/exponential-decay-and-critical-probabilities-theorems-of-menshikov-and-aizenman-barsky/1F06166D0E0AA9629212C1AC27F339CF). Enlarge the constant for short distances. Logs cost at most $1/a$ by the mean value theorem. This proves the lemma even if the interior operators do not commute on their individual legs.

## Changing the shapes as well as the labels

Let $x$ encode the left contour **and** whether $A$ is present, $y$ the analogous right data, and $z$ the two common arcs. Denote the diagonal entry of the applicable Gram matrix by $Z(x,z,y)$. Use the fixed full rectangle $ABC$ to compare all choices. If $A$ is absent, set all its weights to identity and at the first column of $B$ compress the left leg to the prescribed cut value and tensor back an identity on that leg. Do the corresponding construction on the right. At the outer perimeter compress the prescribed exposed labels at the sites where they belong. Missing parts now give exactly the desired scalar since each unused normalized pair has squared norm one. The replacement weights remain between $aI$ and $I$. This also works with two exposed legs at a corner. If original site scalings were removed, their products separate into a common factor on $B$ and a factor on each optional end.

Fix reference choices $x_0,y_0$ with both ends absent. Telescope $x_0\to x$ by changing one site at a time, using the identical order for $y$ and $y_0$. All right changes are confined to $C$, the last column of $B$ and the portions of the horizontal boundaries to the right of the common arcs. All left changes are confined to the opposite sets. These sets are disjoint. At first and last columns the compression on a cut leg can coexist with the corresponding horizontal label.

To sum the local bounds, let $m$ be the number of columns of $B$ strictly before the common span and $r$ the number strictly after. Let $w=W-m-r\ge\ell$. The changed left sites in $A$ and the first column of $B$ contribute at most $CH e^{-cw}$ if estimated just by horizontal separation. A sharper estimate is needed when $H$ is large. For distance to $C$ and the last column, summing the geometric series over the left columns gives $CH e^{-c(W-1)}$. For distance to the top and bottom right boundary pieces there is also the distance from the row to the nearer horizontal edge. The sum of this second exponential over all rows is bounded independently of $H$, giving $C e^{-cw}$ after summing columns. The remaining changed sites on the two horizontal edges have horizontal distance at least $w$ with a geometric tail as one moves left. Use $e^{-c\min(s,t)}\le e^{-cs}+e^{-ct}$ to combine the bounds. Thus

$$
\left|\ln\frac{Z(x,z,y)Z(x_0,z,y_0)}
{Z(x,z,y_0)Z(x_0,z,y)}\right|
\le C(e^{-c\ell}+H e^{-cW}).
$$

## Factors

Take diagonal left entries $Z(x,z,y_0)/Z(x_0,z,y_0)$ and right entries $Z(x_0,z,y)$. Using the respective present and absent choices defines all four factors at once, with exactly the allowed supports. All entries are positive. The mixed log estimate bounds the relative error in **both** directions, so it also covers the reversed norm convention on $B$. If $W\ge H^b$ for fixed $b>0$, the height term is bounded by a polynomial times $e^{-cW}$.

For the original criterion see [Kastoryano, Lucia and Pérez-García](https://arxiv.org/abs/1709.07691). [Kastoryano's later work](https://arxiv.org/abs/2609.27993) studies a boundary response criterion and Ising and AKLT applications. Here the sufficient hypothesis is a direct order bound and boundary diagonality. The four-contour comparison is distinct from estimating one fixed observable. Run `python3 test.py` for a rational strip calculation including both shape changes and both directions of relative error.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
