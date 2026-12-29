# Allowing an X preimage to meet several sites of a three-pair block

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Strengthened theorem.** Keep the disjoint blocks, cell stabilizers and projection $\pi$ of the compression theorem. Require only that the projected X space admit a linear generating family of nonzero distinct images of original X stabilizers of weight at most four. There is no further restriction on how the chosen preimages meet the blocks. Then $d^2=O(n)$ for $k>0$.

We use §§1–2 of the compression proof and the path proof with the modifications below. In particular $D$ consists of the three compressed sites in each block producing a five-site Z row. Use the word *special* for those rows, including their restrictions after removing fixed sites. An ordinary Z row avoids $D$ and has weight at most four. All other rows through $D$ are short, of weight at most three. If such a short row originally meets two sites of $D$, it consists of those two sites alone.

## 1. Two observations on a special row

Before removing fixed sites the row has outside sites $p,q$ and distinguished sites $c_1,c_2,c_3$. Its two original transversals were
$$
       \{p,a_1,a_2,a_3\},\qquad \{q,b_1,b_2,b_3\},
       \qquad c_i=\pi(a_i)=\pi(b_i).
$$
The sites $p,q$ are outside all blocks, by the weight bound on the original transversal. Call the chosen projected X generators labels, writing $A(v)$ for the labels containing $v$. Any two different sites share at most one label.

**Common label.** If $p,q$ share a label $x$, its original preimage uses both and must take an odd number of $a$'s and an odd number of $b$'s by commutation with the original transversals. Weight at most four forces exactly one of each and no other site. Hence in the projected code the *entire* support of $x$ is either
$$
             \{p,q\}\quad\text{or}\quad\{p,q,c_i,c_j\},\quad i\ne j.     \tag{1}
$$
In particular no other non-distinguished site carries $x$.

**Heavy endpoint.** A site is heavy when it has at least three labels. If a label meets four positions of a special row, each of those four has at most two labels. Indeed any other label at one of those sites must avoid the other three by linearity and must use the remaining fifth site by commutation. At most one label can do that. Thus, on a special row with a heavy outside site $p$, any shared label with the other outside site $q$ is the two-site case of (1). If $p$ has no such shared label then each label at $p$ uses a different distinguished partner, so there are exactly three labels at $p$, matched bijectively to the three distinguished sites. To see this even when some sites have been removed, each label through $p$ needs at least one other site by commutation, and the partner sets are disjoint by X linearity. Three available positions must all be used once.

Remove fixed sites as in the compression proof, projecting checks and retaining all X indices. In particular a coordinate with no X label is fixed by a Z singleton and one with no Z check by an X singleton, by distance. Keep the restrictions of the Z rows, discarding empty rows. Statements (1) and the heavy-endpoint observation still hold for the surviving outside sites. A surviving label through both $p,q$ still has no other non-distinguished support, and if it has weight four neither of its two endpoints is heavy. If only one of $p,q$ survives, the other cannot serve as a partner in a surviving equation. Incidences are bounded. In fact each remaining site has some Z row of weight at most five, and its X labels need different partners there.

## 2. What can occur on a shortest path

Use exactly the restricted closure and shortening of §2 of the path proof. Add ordinary minimal dependencies of size at most four **only off $D$**, skip heavy sites on any special row during the first shortening, and keep X indices under projection. In $C_1$ remove all rows containing a site of Z incidence one, deleting just one such pivot per removed row to obtain $C_2$.

A short row of weight at most three cannot contain a heavy site. Thus a distinguished site which is heavy in $C_0$ or $C_1$ occurs only on its unique special row. That row disappears in the last shortening. Even when a different site is chosen as pivot, the heavy distinguished site is then isolated. Consequently every distinguished position on a surviving special row is low, and no distinguished position is a vertex of a path of positive length in $G$. A heavy distinguished site on a discarded row can still occur in $C_1$. We will not need it to be low.

If two heavy outside endpoints $p,q$ of a surviving special row have no common label, the endpoint observation forces three distinct partners on each side. Every $c_i$ is low, hence carries **exactly** the two matched labels, and the six labels are distinct. This is precisely the special row of §1 of the path proof. Every other row through such a $c_i$ has length at most three and cannot contain another distinguished site. Indeed a two-site row through $c_i$ would make the two columns equal, impossible for a column with two labels by X linearity.

If a heavy site $p$ shares a label with the other outside site $q$ of any special row in $C_1$, then this label has entire support $\{p,q\}$. Every Z row through either contains both. This remains true for the rows of $C_2$ through $p$ if $p$ is on a surviving path, since those rows survived intact, including $q$. The following statements refer to shortest paths of at least two edges.

* A special row with a shared label cannot witness a path edge. Its only possible heavy neighbors on that row are $p,q$ since all its distinguished sites are low in $C_2$. Any further path row from either endpoint also contains the other, giving a chord.
* A site $p$ with such a two-site label cannot be an interior path vertex even when its special row was discarded. If an incident path row were special, its two outside endpoints would have to be $p,q$ and the preceding argument applies. Otherwise the two incident path rows are ordinary and share both $p,q$. Their sum is an ordinary dependency of weight at most four containing the two outer heavy vertices. It is available by the restricted closure and gives a chord. The outer vertices occur in the sum because neither can lie on the other path row of a shortest path.

It follows that every special path row has the original $K_{2,3}$ form. At every interior path vertex, each incident special row in $C_1$, including one which was discarded later, needs a distinct distinguished partner for each label of that vertex. This assertion uses no bound on the incidences of the distinguished partners on discarded rows. A vertex with only ordinary path rows has three labels by ordinary commutation, and a vertex on a special path row has three labels by the preceding classification. Paths of zero or one edge cost at most two exceptional vertices in the path estimate.

## 3. Auxiliary vertices and exterior rows

There are two remaining uses of the special-row assumptions in §§3–6 of the path proof.

**The auxiliary pivot.** The vertex $r$ constructed in §4 of the path proof lies on an ordinary row, hence is outside $D$. Each of its three labels is saturated by $r$, its path vertex and two distinct steps. If $r$ were on a special row at the time of testing, it could not share a two-site label with the other outside endpoint because its labels already have four sites. A four-site common label would also contradict heaviness. Therefore each label would need a distinguished partner. Every possible distinguished partner in these saturated supports already belongs to a special path row. Such a site has only one special row, and that row does not contain $r$. Indeed $r$ is neither a path vertex nor a distinguished extra. Thus $r$ was eligible for the connected-family shortening. This also covers special rows eventually discarded because they contained a heavy distinguished site.

**The exterior weight bound.** A special row outside the path rows under consideration cannot contain any of their distinguished steps. It has at most two other sites and therefore cannot contain three path steps. If it contained two ordinary steps sharing a path label $x$, these would be its outside sites $p,q$. By (1) there is no third non-distinguished site carrying $x$. But $x$ occurs on a path vertex, which is outside $D$ and distinct from the two steps. This is impossible. In particular the two sites $d_i,d_{i+2}$ in the distant-repetition argument cannot belong together to an exterior special row, and neither can two consecutive ordinary steps in a directed word. Rows containing a split distinguished step are still short rows with no other distinguished site, as established in §2. Inserting its auxiliary label therefore costs only one position, keeping the formal length at most four.

These arguments verify the uses of the special-row rules in the repetition analysis, the extra-row exclusions, the virtual-label count and the full-column recovery. All other rows and shortening operations there are unchanged. The same shortest-path estimate and bounded-block conclusion of §7 of the path proof now apply. Undoing the two shortenings, fixed-factor removals and compression gives the strengthened theorem.

The linearity of the **projected** X generating family is still used. This extension does not claim it follows automatically from the existence of disjoint cell blocks.

## 4. Pauli corollary

One may start with a Pauli generating matrix $(P\mid Q)$ on $n$ qubits, of rank $n-k$, after local Clifford choices for which each row has **binary** weight at most four. For instance this is possible for weight-four lists using at most two different nonidentity letters at each site. Assume the binary row space meets the conditions of the strengthened theorem on $2n$ sites. Then again $d^2=O(n)$.

Indeed use the doubling argument of [#12410, §5](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9207d98d381a3e57b37522fa396d48d8e45c83/problems/quantum-information/PC-090155-one-sided/proof.md). The CSS code with X rows $(P\mid Q)$ and Z rows $(Q\mid P)$ commutes by the original symplectic equation and has dimension $2k$. Each pure logical projects to a nontrivial original Pauli logical by reading the two halves in order for X and in reverse order for Z. Its physical weight can only decrease. Thus the doubled distance is at least the original one and the result follows. The binary weight condition is stronger than the unrestricted Pauli weight condition.
