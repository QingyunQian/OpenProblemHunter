# Iterated symplectic restrictions and a positive excess-weight budget at half rate

[PC-90427](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90427) · [Prior result #3988](https://github.com/OpenRSI-Foundation/physics-commons/issues/3988) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/351a61223a14e70eff49013a4f85ffdcc471805c/problems/PC-090427-eight-check-rate)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For stabilizer codes with distance growing faster than log n, check weight at most eight forces limsup rate below 0.49190. At half rate even a vanishing total excess of check weight over eight per physical qubit is impossible. This strengthens 79/159 in #3988. Arbitrary larger bounded weights remain open.

## Argument

Let $n_0,k$ be the original length and encoded qubits, $e=\sum_g(\mathrm{wt}(g)-8)_+$ over any generating presentation. Write
$$a=(\sqrt{59}-7)/2,\quad B=8.5(10.5+a)+3.5(1+a),\quad C=5(9.5+a).$$
We prove
$$B(n_0-k)+(9.5+a)e\ge Cn_0-o(n_0).$$
This is useful in particular for presentations mixing weights eight and nine. No column bound or purity is imposed.

As in #3988 split off all fixed qubits, costing no increase in $e$ and leaving length $n$, stabilizer space $S$ of dimension $m=n-k$ and rank $r$ of its weight-two span. Restrict to positive-rate subsequences. Take a basis beginning with $r$ weight-two elements and completed from the presentation, of total cost at most $8m-6r+e$. There is no weight-one normalizer. We recall the counting step to specify exactly the error term used repeatedly.

For any sitewise Pauli subspace $W$ of dimension $w$, use a subset of the basis giving $h$ independent tests spanning the restricted syndrome. Let $D$ count the nonzero site-test incidences on $W$. Take $U$ to be the direct sum of the local spans of directions with syndrome weight one or two, $u=\dim U$, and $y$ the number of singleton directions. Then
$$2D\ge5w-2u-y,\quad y\le h+r,\quad u\le h+\dim(S\cap W)+o(n).$$
For a single allowed axis check costs one, two and higher separately. For two axes, at least two Pauli labels occur. At cost two the two singleton directions span. At cost three the light directions span, at four at least one is light, and at five or more the estimate is automatic. Singleton directions are independent since at most two occur per site. Equal singleton syndromes give independent differences against one representative per class, all weight-two stabilizers for distance above two.

For the last bound use locally independent light directions as graph edges on the checks with one extra vertex for singletons. Delete an edge from each successive cycle shorter than distance. Every such cycle is a zero-syndrome Pauli in $W$ of weight below distance, hence in $S$, and the deletion order proves independence. The remaining graph has at most $h+o(n)$ edges uniformly. Indeed any linear excess survives pruning leaves and forces a simple core of minimum degree two and mean degree at least $2+\epsilon$. A nonbacktracking walk started at a uniform directed edge stays uniform on directed edges. The conditional entropy of $l$ subsequent steps given that edge is at least $l\log(1+\epsilon)$ by Jensen on $d\log(d-1)$, where $d$ is vertex degree. For $l$ just above $\log(n+1)/\log(1+\epsilon)$, girth greater than $2l+2$ makes endpoints distinct given the start, a contradiction. This uses only superlogarithmic distance.

### Iteration

Start with $W_1$ the full space, $h_1=m$. At step $j$ form $U_j$ as above and take $W_{j+1}=U_j^\perp$ in the symplectic pairing. Orthogonal complements remain sitewise. By nondegeneracy
$$h_{j+1}=m-\dim(S\cap U_j),\qquad
u_j\le m+h_j-h_{j+1}+o(n),$$
since the short cycles actually lie in $U_j$ by construction. The initial pass gives $2u_1\ge10n-17m+11r-2e$, so $h_2\le10.5m-5n-5.5r+e+o(n)$. At every later step $D_j\le8h_j+e$ gives
$$2u_j\ge10n-5u_{j-1}-17h_j-r-2e.$$
Substitution of the upper estimates on both light dimensions now yields
$$h_{j+1}\le 7h_j+2.5h_{j-1}+3.5m-5n+r/2+e+o(n).$$
This iteration does not require nested spaces. All errors can use the same worst graph excess for the given length and distance.

Since $a(7+a)=2.5$, set $z_j=h_j+a h_{j-1}$. This nonnegative sequence satisfies $z_{j+1}\le(7+a)z_j-(5n-3.5m-r/2-e)+o(n)$. Iterating backwards and using $z_j\le(1+a)m$ gives
$$8.5 z_2\ge(1+a)(5n-3.5m-r/2-e)-o(n),$$
using $(6+a)(1+a)=8.5$. Combining with the initial pass gives
$$Bm+(9.5+a)e\ge C n+[8.5\cdot5.5-(1+a)/2]r-o(n).$$
Drop the positive term. Restoring fixed sites costs $B$ on the left and $C<B$ on the right per site. In particular $1-C/B<0.49190$, and at asymptotic rate at least one half the total excess per original site has liminf at least $(C-B/2)/(9.5+a)>0.079$. This counts weight units, not heavy generators if their weights are unbounded.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
