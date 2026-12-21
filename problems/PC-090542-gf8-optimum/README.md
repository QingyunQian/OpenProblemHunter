# The exact diagonal T-count of multiplication over GF(8) is 29

This resolves the degree-three milestone in [PC-90542](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90542), in its stated phase-polynomial model. The asymptotic liminf remains open. In particular, a count of 23 cannot hold for this signature under these rules. The proof uses no exhaustive circuit search.

## Prior work and scope

* [Proposal #3753](https://github.com/OpenRSI-Foundation/physics-commons/issues/3753) states the equivalence with a symmetric binary tensor decomposition. We use this formulation throughout. Gates that allow one to leave this model are outside the conclusion.
* [Mazumder, Proposition 84 and Open Problem 10](https://arxiv.org/pdf/2610.01024v2) gives the trace coordinates, the field-line radical and a coding bound, and discusses the reported count 23. [QArena](https://qarena.ai/b/tcount) explains the reproduction discrepancy in the degree-three row. [Hexagon, Theorem 1.3](https://hexagonmath.org/pdf/2612.02456v1) gives the comparison lower bound 21.
* We use the existing 29-column witness in the [proposal calibration](https://github.com/QingyunQian/OpenProblemHunter/blob/827cfb48fa6a3ac1bc36e8f2cb72227a86766c1e/proposals/exact-minimum-t-count-finite-field-multiplication/verify.py) (credited there to AlphaTensor-Quantum / QArena #31). Our contribution is the matching lower bound. It uses both halves of every slice and the geometry of the projected columns.

## Proof

Let $K=\mathbb F_8$, $V=K^3$ considered over the binary field. By identifying the third input with the trace dual of the product register, the symmetric signature is
$$S(x,y,z)=\operatorname{Tr}_{K/\mathbb F_2}\det_K(x,y,z).$$
Indeed signs disappear in characteristic two, giving the six register permutations. Changing bases transports the linear forms bijectively. For $x\ne0$ the slice $S_x$ has radical $L=Kx$ and binary rank six. If $y\notin L$, one can choose $z$ with determinant one, whose trace is one.

Suppose a decomposition of length at most 28 exists. Cancel pairs of identical forms, remove zeros, then add one zero if needed for even length $N\le28$. The remaining forms $a_i\in V^*$ are distinct, including the possible zero. Write
$$S(x,y,z)=\sum_i a_i(x)a_i(y)a_i(z).$$
For fixed $x\ne0$ and either bit $e$, let $B$ send $y$ to the list of $a_i(y)$ on positions with $a_i(x)=e$, and let $w$ be that list's length. We have $B^tB=S_x$ for **both** bits. For bit one this is the defining equation. The sum of the two Gram matrices vanishes because $S(y,y,z)=0$.

Let $r$ be the rank of $B$ on $L$. Since $\ker B\subset L$, the full rank of $B$ is $6+r$. The image of $L$ is orthogonal to the entire image of $B$ by the Gram identity. Thus
$$w\ge 6+2r. \tag{1}$$

### A projection onto eight cells

Fix any field line $L$. Project all forms to $L^*\simeq\mathbb F_2^3$, retaining multiplicities. Each cell has **even** multiplicity. In binary coordinates its indicator is a product of three affine factors. Summing the constant term gives zero modulo two by even length. The degree one and two moments vanish by repeating arguments in $S$, and the cubic vanishes because all arguments belong to $L$.

For any affine plane in this cube there is a nonzero $x\in L$ and a bit $e$ defining it by evaluation at $x$. If it contains $k$ occupied cells, their linear span has dimension at least $\min(k,3)$ for $e=1$, since any three distinct points there are independent. For $e=0$ the plane itself is linear, so this last argument needs care.

### Translating the origin

We may translate **all** $a_i$ by a common linear form $h$. This preserves the tensor, by the same vanishing moments of order zero through two. It preserves distinctness as well. Given the plane under examination, choose $h(x)=1$ if $e=0$ and $h=0$ otherwise. The cells are translated bijectively and the chosen positions now evaluate to one. Applying (1) in this representation gives the uniform rule
$$w\ge 6+2\min(k,3). \tag{2}$$
In particular no plane can be empty. Occupied cells thus span the cube affinely. Write $b$ for their number.

* If $b=4$, they form an affine basis. Each can be isolated by the complement of the plane through the other three. Each weight is at least eight, giving at least 32.
* If $b=5$, the three missing points lie in a plane containing a single occupied point. It has weight at least eight. The opposite plane has four occupied points. Each pair of these four can be cut out alone among the five by an affine plane. Indeed extend the affine function on the full plane selecting the pair by giving it value zero on the isolated point. Each pair weighs at least ten. Summing the six inequalities gives total weight at least 20 on the four. Equality is forced by $N\le28$ and then all four weights are five, contradicting evenness.
* If $b=6$, the two missing points form a line. The three other parallel lines partition the occupied points. Each makes a plane together with the missing line, hence weighs at least ten. This requires at least 30.
* If $b=7$ or $8$, every plane has at least three occupied cells. Both halves of every split therefore weigh at least 12.

### Global contradiction

Every nonzero $x$ belongs to a field line. Consequently $24\le N\le28$ and for $F(x)=\sum_i(-1)^{a_i(x)}$ we have $|F(x)|\le N-24\le4$ for $x\ne0$. Orthogonality of the distinct characters gives
$$512N-N^2=\sum_{x\ne0}|F(x)|^2\le511\cdot16=8176.$$
The left side is at least $24(512-24)=11712$. This proves the lower bound.

## Reproduction

Run `python3 verify.py` (Python 3.10+). For the upper bound it checks every ordered triple, repeated indices included, for the polynomial $X^3+X+1$, and rejects every single-column deletion. For an independent finite check of the plane argument it scans all labelled even multiplicities at lengths 16 through 28 (smaller lengths fail two applications of (2)). At length 28 only 92 assignments survive and all have minimum half weight 12. The proof above also explains why no search is needed.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
