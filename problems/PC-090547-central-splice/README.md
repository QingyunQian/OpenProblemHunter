# PC-90547 · Two anchored sweeps joined at the central sum

For the [LABS parity-network question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3822) we prove

$$ C_N\le |S_N|+\tfrac{21}{2}N+O(\log N). $$

This improves the limsup interval from $[1,20]$ in [our earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4764) to $[1,10.5]$. It does not determine the sharp value. The key changes are a singleton carried across odd sums, reanchoring without clearing the left rows, and a central transfer that joins the two orientations. We count actual binary row additions with fixed row identities throughout. This is an asymptotic claim, with no claim to best finite counts.

## Setup and invariant

Use indices from 0 through $U=N-1$, $N\ge6$, and $P_j=e_j+e_{j+1}$. For sum $c\le U$ put $r=\lceil c/2\rceil$, $m=\lfloor c/2\rfloor+1$, $F_i^c=e_i+e_{c-i}$ for $0\le i<r$. As in [the prior construction](https://github.com/QingyunQian/OpenProblemHunter/tree/29f6b36b571ed5c98da52a9d43e5d63a6e7f1353/problems/PC-090547-linear-parity-excess), the targets for $c$ are all clique edges (sums of vertex labels) on these vertices, with an extra zero vertex for even $c$. Indeed a quadruple has equal outer and inner sums, and a pair has an integer midpoint. Conversely both arise from equal gaps. Reflection covers $c>U$.

Form the anchor change list starting from $U-1$, repeatedly replacing $b$ by $\lfloor b/2\rfloor+1$ until 3. Traverse in increasing order, changing the anchor to $c$ whenever $c$ is on the list. After completing sum $3\le c<U$, with current anchor $s$, exit pivot $q=c-s$, maintain

* row $i<r$, $i\ne q$, equal to $F_i^c+F_q^c$,
* pivot row $q$ equal to $F_q^c$ for even $c$ or **$F_q^{c+1}$** for odd $c$,
* rows $\lfloor(c+1)/2\rfloor\le j\le c$ equal to $P_j+P_s$ except that $s$ holds $P_s$,
* all higher rows unchanged.

In the third item the first right row for even $c$ is the spare $j=c/2$. Consecutive anchor values $s,b$ obey $s<b\le2s-1$, so the pivot and anchor positions are valid, including at the incoming side of a change. For initialization see the first nine additions of `half` in [sweep.py](sweep.py). They expose sums two and three and the pivot singleton for sum four.

## One step

For $4\le c\le U$ use the old anchor $s$ and $p=c-1-s$. For each old left row $i\ne p$ add row $c-1-i$. This advances both endpoints of its star edge because the added vector is $P_{c-1-i}+P_s$. The pivot row already holds $F_p^c$ if $c$ is even. If $c$ is odd it holds $F_p^{c-1}$. Add this to the old spare $P_{r-1}+P_s$ to obtain $F_{r-1}^c+F_p^c$. The odd incoming star is now complete without changing the pivot row.

If $c=U$, then $p=0$. For odd $U$ add $P_s$ into row zero to restore $F_0^U$. Stop this half here. Otherwise form $P_c$ by adding row $c+1$ into row $c$. Unless changing anchor, add $P_s$ to it. Let $a$ be the new anchor and $q=c-a$.

Use the following clique traversal from the previous work. On a list of leaves at $p$, when adding the next leaf $y$, add its row to the last leaf $x$, then add the new $x+y$ row into every earlier leaf. The last leaf stays connected to $p$, all earlier leaves become connected to it, and each edge between listed leaves appears exactly once.

* For even $c$ list the ordinary leaves except $q$, then the zero leaf stored at $p$. The listed ordinary rows become singletons. Add row $p$ into $q$ and then $q$ into $p$. This makes the singleton at $q$ and recreates the connector. Add $q$ into each listed ordinary row. Only the connector is extra.
* For odd $c$ list all leaves with $q$ last. Again add $p$ into $q$, then $q$ into $p$. The latter recreates the connector. The former gives $F_q^c+P_s$, exactly the prepaid singleton $F_q^{c+1}$ if $a=s$. On an anchor change add $P_s$ and $P_c$ into $q$ to correct it.
* The only $p=q$ case occurs for a change at four. Expose the other singleton by adding row zero into one and then undo that addition.

On a change, add $P_c$ into row $s$ and use that row to toggle all other old right rows, including the spare if present. This costs $\lfloor c/2\rfloor$ and restores the invariant with anchor $c$.

## Central transfer

Write $r=\lfloor N/2\rfloor$, $F_i=F_i^U$. The incoming star is centered at 0 with $F_0$ in row zero. Pass to an ordered path by processing leaves $1,\ldots,r-1$, followed by the extra zero vertex in slot 0 if $U$ is even. At each step add the current leaf's row into every later leaf. Each missing edge is exposed once. Row $i+1$, $0\le i\le r-2$, now contains

$$E_i=F_i+F_{i+1}=P_i+P_{U-1-i}.$$

Row zero contains $F_0$ for odd $U$ and $F_{r-1}$ for even $U$. In the latter case add rows zero and one into the spare $r$ to turn $P_r+P_{U-1}$ into $P_{r-1}+P_0$.

For increasing $i$ put $j=U-1-i$. Add $j$ into $i+1$, then $i+1$ into $j$. When $i=0$ this leaves $P_0$ and $E_0$ respectively. Otherwise it leaves $P_i+P_{U-1}$ and $E_i$. Add row $U-1$ (now $E_0$) into $i+1$ in these latter cases to supply $P_i+P_0$. Thus the opposite right frame is complete. Prefix sums along the reflected path give the reflected star edges $F_0+F_i$. For even $U$ use the last one to turn row zero back into $F_0$. Finally add row $U$ into zero, then zero into $U$, leaving $e_0$ and $F_0$.

This is the reflected half's exact incoming state. Apply its gates in reverse order with both indices reflected. Every visited state of that half is revisited, and identity is restored without a physical permutation.

## Accounting and replay

Let $B$ be the anchor list excluding 3. The half overhead, charging it for all sums strictly below $U$ and a complete incoming central star, is

$$h=6+3(U-4)+\sum_{b\in B}(\lfloor b/2\rfloor-1+2[b\ {\rm odd}])+[U\ {\rm odd}].$$

Initialization uses nine gates against three targets. Each ordinary step uses two extension gates and one repeated connector beyond targets. A change saves one extension, incurs the right refresh and may require the odd correction. A prepaid singleton counts toward the following sum. Central transfer after paying for the missing edges costs $4r-4+3[U\ {\rm even}]$ by the loop lengths. Both halves have taken credit for the same central incoming star, so the total excess is

$$2h+4r-4+3[U\ {\rm even}]+\lfloor U/2\rfloor.$$

The anchor list has logarithmic length and its half-sum is $U+O(\log U)$ by the geometric recurrence. Thus $h=4U+O(\log U)$, giving the claimed coefficient.

Run `python3 -B verify.py` with Python 3.12 and assertions enabled. The test independently expands the defining square, simulates every gate, checks identity, and compares both the target count and the length against [counts.py](counts.py). It passed on two hosts for every $6\le N\le130$. The larger examples in `python3 -B counts.py` use only the formula. The development trace includes failed indexing and counting tests before the final corrections.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
