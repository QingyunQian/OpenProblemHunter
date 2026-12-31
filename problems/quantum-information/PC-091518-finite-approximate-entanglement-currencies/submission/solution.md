# PC-91518 · Finiteness at every positive loss and logarithmic to polynomial bounds on the list size

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How many shared resource states suffice for nearly reversible exchange of three-qubit entanglement?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091518/)

**Partial result**

For all sufficiently small $\delta>0$ I obtain $c\log(1/\delta)\le m(\delta)\le C\delta^{-12}\log(1/\delta)$ with absolute positive constants. In particular a finite list exists at every positive tolerance. Only three-qubit resources are needed for the upper bound, with product factors allowed.

The bounds do not match. The upper bound is a deterministic asymptotic construction, with no initial shared resource. The lower bound uses the profile and formation inequality of Gu, Wang and Qiu.

All logarithms are base two unless written $\ln$. I use rates per input copy. A rate statement with slack means that any fixed sufficiently small slack is allowed before sending the block count to infinity. There is no uniformity requirement on block count as the target varies.

## 1. A reserve from the input itself

Let $S_A\ge S_B\ge S_C$ be the one-site entropies after a permutation. I use the following standard pure-state LOCC results.

* Assistance by the third party gives Bell pairs on either link $AB,AC$ at rates arbitrarily close to the smaller endpoint entropy [Smolin, Verstraete and Winter]. On disjoint halves of any reserve the two yields are therefore at least $S_C/3$ apiece per reserved copy when $S_C>0$.
* If $S_C<S_A$, merging $B$ into $A$ has conditional entropy $S_C-S_A<0$. This produces $S_A-S_C$ Bell pairs on $AB$ per copy and leaves a purification of $C$ at $A$. Concentration gives $S_C$ pairs on $AC$ [state merging and entanglement combing]. A sublinear initialization if needed can come from a vanishing fraction by assistance. The reverse preparation from a central laboratory costs $S_B,S_C$ respectively by local preparation, Schumacher compression and teleportation.

Suppose $0<\delta<1/4$. If $S_A=0$ use the empty product. For $S_C=0<S_A$ use ordinary bipartite concentration and dilution. For $0<S_C\le\delta S_A/4$, the merging rates strictly exceed $(1-\delta)(S_B,S_C)$ componentwise. Choose fixed intermediate rates for the Bell counts. Thus the remainder has
$$ S_C>\delta S_A/4. \tag{1} $$

If an interconversion on the other copies costs less than $\delta S_C/40$ on each hub link per original copy, set aside $\delta/4$ of the input and use the first bullet. One can pay for both directions and keep the second budget as **explicit Bell factors** in the intermediate list product. For example keep $\lfloor\delta S_C n/30\rfloor$ pairs on each link and spend at most $\delta S_C n/40$ on the forward map, below $\delta S_C n/12$ in total per link. For reverse preparation start directly from the specified product including those pairs. Do not count any unlisted state from the forward protocol.

## 2. Coordinates near a product

Maximize product overlap, choose the maximizing factors as local zeros and make their joint coefficient positive. Varying one factor shows that all single-excitation amplitudes vanish. Local phases make the three weight-two coefficients nonnegative by solving three pair-sum equations, also assigning arbitrary phases to absent terms. Thus
$$
 u=\sqrt{1-p}\,|000\rangle+\sqrt p\sum_{j=1}^4 b_j|e_j\rangle,\qquad
 (e_j)=(011,101,110,111),
$$
where $\|b\|=1$ and only $b_4$ need be complex. Here $p\le7/8$ by considering any product basis. If $\lambda_i$ is the smaller one-site eigenvalue, measurement in the three local eigenbases and the union bound give $p\le\sum_i\lambda_i$. Consequently
$$
 S_A\ge h_2(p/3)\ge c_0 p\log(2/p).
 \tag{2}
$$

I describe two different treatments of the singular end $p\downarrow0$. All hidden constants below are absolute. Choose $\eta=c_1\delta^2$ with $c_1$ sufficiently small.

## 3. Extremely dilute inputs

Suppose $\log(1/p)>K\delta^{-2}\log(2/\delta)$ for an absolute $K$ chosen sufficiently large after $c_1$. Take a power of two $B$ with $r=Bp\in(\eta/2,\eta]$ and put $\ell=\log B$. Think of each of the $B$ letters as vacuum or one of the four events above.

Locally measure the number of ones capped at two. The joint result identifies vacuum and each type of **single** event. Every multiple event puts two ones at some site since any two of the four supports intersect. Conditioned on exactly one event of type $j$, its uniformly superposed position is $\ell$ Bell pairs or $\ell$ three-party GHZ states on the indicated parties, by binary indexing. The probability is
$$ q_j=Bp(1-p)^{B-1}|b_j|^2 . $$
On independent blocks the parties retain fixed counts slightly below the mean for each positive type. Use a default output on shortage, whose probability tends to zero.

Here is a coherent inverse with those same main rates and overhead on **each** hub link at most
$$
 C_1[r\log(2/r)+r^2\log(2B)]
 \tag{3}
$$
per block, up to arbitrarily small slack.

1. At the hub prepare identical coherent copies of the six-valued flag for all three laboratories, with amplitudes equal to the branch norms, including the single-event phases. The bad flag means two or more events, with phases then included in its conditional state. Send the remote copies by compressed teleportation. Their entropy is at most $h_2(r)+r\log5$.
2. On typical strings, use local controlled permutations to insert the uniform position registers for each single event. Supply upper typical counts. No one measures the flags. Excess shared states must be erased coherently. Choose tolerance $o(1)$ with count width $\gg\sqrt{L}$ for $L$ blocks. Each party packs the unused registers into a fixed padded buffer of $o(L)$ qubits since $B$ is fixed. Teleport these to the hub, which knows the counts coherently and unprepares them. This also works for a Bell link between the two outer parties.
3. For the bad positions prepare the normalized conditional state at the hub in upper typical count and send compressed remote systems, using the same permutation and excess-buffer procedure. Write $J$ for the binomial event count. Then $\Pr(J\ge2)\le r^2/2$ and $\mathbb E[J;J\ge2]\le r^2$. Dephasing a local system can only increase entropy. Given $J=j$, there are at most $(4B)^j$ global strings. Including the count costs at most $\log(B+1)$ bits. Hence the bad probability times each conditional entropy is $O(r^2\log(2B))$.
4. Undo the flag registers. Return the remote copies to the hub by compression. Coherently copy the local capped counts from the prepared data and send those registers to the hub, keeping the data in place. Each count has nonzero probability at most $r$ and costs $O(r\log(2/r))$ qubits. The three counts determine the flag on every basis term, so erase all flag copies reversibly, return the counts and undo their copying.

In this construction typical restrictions may be made coherently with a failure subspace of vanishing norm. For compression of the counts or flags one can use typical strings for the ideal product of blocks, with a fixed-length code and an overflow subspace. Coherent copying into a register with an identical copy retained is legitimate on orthogonal labels and preserves superpositions. For conditional quantum data use compression with entanglement fidelity tending to one. At each stage bound the error on the ideal input to that stage and add by trace-distance contraction. The number of types and stages is fixed. Thus no dephasing of the desired output is required.

By (1) and (2), (3) divided by $B$ is at most
$$
 C_2 p[\log(4/\eta)+\eta\log(2/p)]<\delta S_C/40
$$
by choosing $c_1$ small then $K$ large. For every $q_j>0$, the interval between $(1-\delta)q_j\ell/B$ and $(1-\delta/4)q_j\ell/B$ has fixed positive width. Choose the intermediate main counts there, appending the reserve of §1. Skip zero types. A GHZ and the three Bell types suffice here.

## 4. Exchange within a dyadic band at relative cost

A fine single-copy mesh at the lower edge of the remaining region could be exponentially large. The following block argument is needed for polynomial size.

Take $B=2^j$, $1/(2B)<p\le1/B$. For two representatives $u,v$ suppose their vectors $(\sqrt{Bp}\, b_j)_{j=1}^4$ are within $\epsilon$ in the real five-dimensional ball. The missing vacuum coordinates differ by $O(\epsilon/B)$ since $1-p\ge1/8$. Thus $\|u-v\|\le C\epsilon/\sqrt B$. The angle $\beta$ between $u^{\otimes B},v^{\otimes B}$ is $O(\epsilon)$, by $1-|\langle u,v\rangle|^{2B}\le B(1-|\langle u,v\rangle|^2)$.

**Entropy of the span.** Every unit vector in this two-dimensional span has one-party entropies at most $C\log(2B)$ even for almost coincident rays. Indeed, writing $x=1-|\langle u,v\rangle|^2$, the orthogonal residual of $v^{\otimes B}$ against $u^{\otimes B}$ has mean number of factors outside $u$ equal to
$$ Bx/[1-(1-x)^B]\le 1+Bx. $$
This is the binomial mean conditioned on a nonzero count, and the inequality follows from $(1-x)^B\le1/(1+Bx)$. The count annihilates $u^{\otimes B}$ so the same upper bound holds throughout the span. A coincident pair needs no operation. On a single letter the nonvacuum projection is bounded in quadratic forms by $2(I-|u\rangle\langle u|)+2p I$, by splitting a vector along $u$. Hence the expected number of local ones on $B$ letters is bounded by an absolute constant. Dephasing and entropy subadditivity give the assertion, using concavity of binary entropy or encoding the count followed by the one positions.

**A small rotation.** Choose phases and a basis in the plane so the required map is $\exp(-i\beta H)$ on the first vector, where $H$ is Pauli Y on the plane and identity outside. It is a Hermitian involution. I give the communication details since a fixed teleportation charge per block would spoil the estimate. Use the angle-doubling principle of small-angle nonlocal gate protocols.

To attempt angle $a$, create a shared three-party control $\cos a\,|000\rangle-i\sin a\,|111\rangle$. Apply controlled $H$. Measuring all controls in the X basis gives rotation by $a$ or $-a$ according to parity, each with probability $1/2$ since the two Kraus operators up to scalar are unitary. Correct a wrong sign by attempting $2a$, continuing until the remaining correction is of constant size, when full compressed teleportation to and from the hub suffices.

Here is the cost of one attempt on many independent copies of the **known** current block state. The hub prepares the controls and sends the two remote shares at $h_2(z)$ ebits per link by compression, $z=\sin^2 a$. Each remote party controlled-swaps its block into a blank message on the one branch. Compress and teleport that message. Its marginal is a mixture of blank and active inputs with entropy at most $h_2(z)+z C\log(2B)$ by the entropy-of-mixing bound. The hub uses its control to apply $H$ to the assembled block, returning the messages at the same bound, since the active output is still in the plane. Controlled swaps then restore the remote registers with blank messages. This coherent protocol uses no classical disclosure of the active branch. It is essential that these are state conversions on a specified plane.

At stage $j$ the ideal remaining fraction is $2^{-j}$, with angle $2^j\beta$. Fixed positive count slacks and default outputs on overrun, followed by ordinary compression at each stage, give joint error tending to zero. For each fixed target the number of stages is finite, all surviving ideal inputs at a given stage agree, and the ideal measurement outcomes are independent across blocks. Contractivity lets one compare to this ideal process even after earlier compression errors. For $2^j\beta<1/2$,
$$
 h_2(\sin^2(2^j\beta))\le C(2^j\beta)^2\log(2/(2^j\beta)).
$$
Summing the stage costs with weights $2^{-j}$ gives $O(\beta\log(2B))$ per link per block, including the final $O(\beta)$ fraction. Indeed, after dividing by $\beta$ the entropy sum is bounded by a constant times $\sum_{l\ge0}(1+l)2^{-l}$. This works in either direction.

By (1)–(2) the cost per original copy $O(\epsilon \log(2B)/B)$ is below $\delta S_C/40$ for $\epsilon=c_2\delta^2$ with small enough absolute $c_2$. In each band take an $\epsilon$-net with centers inside the allowed coordinate set. A maximal separated set has $O(\epsilon^{-5})$ members by disjoint balls. Store each center as a **single three-qubit state**. On the forward route convert whole blocks from the unreserved copies, retaining a whole-block multiple close to $(1-\delta/2)n$ of the chosen center along with the Bell reserve. On the return use enough blocks to cover the required output and discard excess. Relabeling laboratories costs at most a factor six in the list size.

There are $O(\delta^{-2}\log(2/\delta))$ bands before §3 applies, proving the claimed upper bound. All rate counts may be rounded with fixed slack, all block sizes are fixed before the asymptotic limit, and all shortages have deterministic fallback channels. Larger tolerances follow by discarding copies.

## 5. A uniform quantitative converse

Here I use the specific witness family $\chi_p$ and the formation obstruction of Gu, Wang and Qiu (supplement S323–S327). For a list of length $m$ and any $k=m+1$ distinct parameters in $(0,1/2)$ it implies
$$
 \min_{\|\alpha\|_1=1}\ \sup_{0\le s\le1}\left|\sum_{j=1}^k\alpha_j w_{p_j}(s)\right|
 \le 3\delta/(1-\delta).
 \tag{4}
$$
Indeed pass to limiting counts per recovered copy for these finitely many targets on a common subsequence. The forward conversion bounds the cut-entropy sum spent per recovered copy by the input sum divided by $1-\delta$, by bipartite pure-state entanglement monotonicity and asymptotic continuity (all log dimensions are linear at fixed list and target). One may use entanglement of formation on the approximate outputs. The reverse is ideal-resource formation. Thus each excess is at most the right side. The linear-dependence argument of S324–S326 applies along this subsequence because it uses limiting rates and errors. This is the conversion-to-waste step in the proposal.

Set $\xi=1-2p$ in $[1/4,1/2]$, $s=1-2/u$ and $\nu=u/(u-1)$, $u\ge 8$. By S146 and S165, $w_p(1)=1$ and
$$
 D_u(\xi)=\tfrac{u\ln2}{2}(1-w_p(s))
 =u\left[\tfrac{1+\xi}2\ln(1+z)+\tfrac{1-\xi}2\ln(1-z)-\nu^{-1}\ln(1+z^\nu)\right],
\quad z^{1/(u-1)}=(\xi-z)/(1-\xi z).
$$
Uniformly,
$$
 |D_u(\xi)-\xi^u|\le128u\,2^{-u}\xi^u .
 \tag{5}
$$
To see this, $Z=\xi^{u-1}$ satisfies $0<z\le Z$ and $0\le Z-z\le 8uZ^2$ by the defining equation and the mean value theorem for the power $u-1$. Also $|z^\nu-\xi z|\le2z^2$. Using $|\ln(1+t)-t|\le t^2$ for $|t|\le1/2$ leaves an error at most $4u z^2$ from $\xi z$ in $D_u$. Now $Z^2/\xi^u\le 4\cdot 2^{-u}$.

Choose $k\ge2$ equally spaced nodes $\xi_j$ including both endpoints. Write $T=20k$, $y_j=\alpha_j\xi_j^T$, $Y=\sum|y_j|\ge4^{-T}$. The maximum over $0\le l<k$ of $|\sum_j y_j\xi_j^l|$ is at least $Y/36^{k-1}$. Indeed the Lagrange polynomial for node $j$ recovers $y_j$ from those moments. With $d=k-1$ the sum of the coefficient one-norms of the polynomials is at most
$$
 (3/2)^d(4d)^d\sum_{i=0}^d\frac1{i!(d-i)!}
 =(12d)^d/d!\le36^d.
$$
By (5) replacing the moments by $\sum\alpha_j D_{T+l}(\xi_j)$ costs at most $128(T+k)2^{-T}Y<Y/(2\cdot36^{k-1})$. The last comparison holds at $k=2$ and improves geometrically thereafter. In the opposite direction the latter sums are bounded by $(T+k)\ln2$ times the supremum in (4), by taking the difference from $s=1$. Thus
$$
 \frac{3\delta}{1-\delta}\ \ge\
 \frac{4^{-20k}}{2\cdot36^{k-1}\,21k\ln2}.
$$
This gives the logarithmic lower bound. It permits arbitrary fixed finite local dimensions in the list. Closing the gap between the two growth estimates remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091518/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15276)

[Open question, §12](https://arxiv.org/html/2612.23769) · [Gu, Wang and Qiu, §§S4.2, S6.3](https://arxiv.org/html/2612.22293) · [State merging](https://arxiv.org/abs/quant-ph/0505062) · [Entanglement of assistance](https://arxiv.org/abs/quant-ph/0505038) · [Entanglement combing](https://arxiv.org/abs/0907.4757) · [Small-angle gate implementation](https://arxiv.org/abs/quant-ph/0007057)
