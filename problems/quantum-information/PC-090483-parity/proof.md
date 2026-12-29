# A strict local test at the hashing transition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Setting and statement

Use bits for entropy, suppress Pauli phases and let $S$ be any isotropic binary Pauli space of rank $r$ on $n$ qubits. Write $E$ for independent Pauli noise with common **full-support** law $P$, $A=E+S$ and $Y=[E,\cdot]|_S$ for the syndrome as a functional on $S$. Set
$$
 K=H(E\mid A),\qquad D=r-H(Y),\qquad g(S)=K-D .
$$
By [Qian and Yu, §1](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md) the coherent information of the normalized code projector is $n(1-H(P))+g(S)$. Define
$$
                 G(P)=\sup_{n,S}g(S)/n\ge0
$$
over all finite stabilizers including $S=0$. This normalization counts gain per physical qubit.

Take a region $R$ of at most $b$ sites. Choose a Pauli word $u$ supported there and a subspace $J$ of stabilizers supported there, with $v=[u,\cdot]|_J\ne0$. A local test uses

* a linear observation $C$ of $E_R$ unchanged by adding the restriction of any word in $S$,
* $U=[u,E_R]$ and the syndrome record $W=[E_R,\cdot]|_J$.

We identify supported words with their restrictions. For instance, one may take $C$ to be the coset modulo the projection of $S$ to $R$. The full observation and largest $J$ are optional. Define
$$
 q=\mathbb E\left[\mathbb E((-1)^U\mid C)^2\right],
 \quad B=\sum_{y\in J^*}\sqrt{\Pr(W=y)\Pr(W=y+v)} .              \tag{1}
$$
In particular $q<1$ because a shift in $S$ toggling $U$ leaves $C$ fixed and all inputs have positive probability. Also $B>0$.

**Theorem.** Fix $P,b$. If $S$ admits $t$ tests on disjoint regions with $q\ge B$, then
$$
                       g(S)\le nG(P)-c(P,b)t                    \tag{2}
$$
for some $c(P,b)>0$. There is no rank, degree or check weight condition. The proof constructs a finite stabilizer on $m$ copies improving the total gain by at least $mc(P,b)t$, with $m$ independent of $n$. The construction preserves bounded check weight and degree when these are imposed. If $q>B$ one may use any $m$ giving
$$
                  \epsilon_m=q^m/(2\ln2)-B^m>0                 \tag{3}
$$
for tests of that type, with per-test gain at least $\epsilon_m$ on the $m$ copies. Equality $q=B$ also gives an improvement for all sufficiently large $m$.

**Consequence for PC-90483.** Suppose $0<H(P)<1$ and no finite stabilizer beats hashing, equivalently $G(P)=0$. Every reliable family attaining hashing must then have maximum disjoint packing $t=o(n)$ for every fixed $b$. Indeed the usual data processing and continuity bound in the reference above gives $k\le n(1-H(P))+g(S)+o(n)$ for the specified entanglement fidelity and arbitrary unassisted recovery. In particular this strict local test applies **at** the depolarizing transition $p_c$ of [#4330](https://github.com/OpenRSI-Foundation/physics-commons/issues/4330), since there is no positive finite gain at $p_c$ by continuity. The proof needs neither its value nor a noise margin above the channel. For bounded-degree neighborhood types of any fixed radius in a uniformly LDPC check graph, a positive density of violations would give a disjoint linear packing by greedy selection.

A useful specialization uses the full set of checks in $R$ for both $C$ and $W$. In a reliable family at full support the distance eventually exceeds every fixed $b$ (for positive logical dimension). In fact if a nontrivial logical Pauli of weight at most $b$ existed, pairing each noise word with its translate by it gives a ratio bounded by $(\max P/\min P)^b$. For a fixed pair, the sum of the two entanglement fidelities after any one recovery is at most one. To see this, the logical Pauli may be moved to the reference half of the maximally entangled state by transposition. The two fidelity tests on the common recovered state are orthogonal since the logical Pauli has trace zero. Thus the failure probability is at least $1/(1+(\max P/\min P)^b)$. Once $d>b$, the annihilator of the projection of $S$ onto $R$ is exactly its supported stabilizer space, since any such commuting word must be a stabilizer. Hence the supported syndrome is the full invariant observation in (1). In this case both sides of the test can be computed from that local stabilizer space and $P$ alone.

## 2. One parity constraint per region across copies

Index the tests by $i$ and copies by $a$. Inside $S^m$ impose $t$ linear conditions
$$
 T=\left\{(s_1,\ldots,s_m)\in S^m:
              \sum_a [u_i,s_a]=0\quad(1\le i\le t)\right\}.
$$
These are independent. For each $i$ choose $h_i\in J_i$ pairing to one with $u_i$. Disjoint supports give zero pairings with all other $u_j$. The new stabilizer $T$ has rank $mr-t$.

If the initial generators have weight at most $w$ and degree at most $d_0$, first project each generator $s$ to $s+\sum_i[u_i,s]h_i$ in each copy. These rows span the common single-copy kernel. Add the rows $h_i$ on copy 1 paired with $h_i$ on copy $a$, for all $a>1$. They generate all even patterns of each discarded coordinate and thus complete a generating set of $T$. Weights are at most $\max(w(1+b),2b)$ and degrees at most $d_0+bd_0+m-1$, since only generators meeting $R_i$ can use $h_i$.

For the noise on $m$ copies write $\Phi_i=\sum_a [u_i,E_a]$ and let $Y_T$ denote restriction of the full $m$-copy syndrome $Y^m$ to $T$. Refining a coset of $S^m$ to one of $T$ is exactly adjoining the vector $\Phi$ because differences within a coset are in $S^m$. The gain increment is therefore
$$
       g(T)-mg(S)=t-H(\Phi\mid A^m)-H(Y^m\mid Y_T).             \tag{4}
$$

**First entropy.** Each $C_i$ is a function of $A$. Subadditivity and less conditioning give
$$
 H(\Phi\mid A^m)\le\sum_i H(\Phi_i\mid C_i^m).
$$
Conditional on $C_i^m$, the sign mean of the parity is the product of the single-copy conditional sign means by independence. Write $f(z)=1-h_2((1-z)/2)$. Its power series or $f''(z)=1/((1-z^2)\ln2)$ gives $f(z)\ge z^2/(2\ln2)$. Consequently
$$
                  1-H(\Phi_i\mid C_i^m)\ge q_i^m/(2\ln2).
$$

**Second entropy.** Given $Y_T$, possible $Y^m$ differ by combinations of the repeated functionals $([u_i,\cdot]|_S)^{\times m}$. On $J_i$ only the $i$th one acts and it translates $W_i^m$ by the constant vector $(v_i,\ldots,v_i)$. Thus the quotient $\pi_i W_i^m$ by this two-element group is known from $Y_T$. Moreover the choices of all $W_i^m$ distinguish all the possible $Y^m$ above $Y_T$. It follows that
$$
 H(Y^m\mid Y_T)\le\sum_i H(W_i^m\mid \pi_i W_i^m).
$$
For a pair of masses $a,b$ in one such quotient class its entropy contribution is $(a+b)h_2(a/(a+b))\le2\sqrt{ab}$. Indeed $h_2((1+\sqrt{1-z^2})/2)$ is convex on $[0,1]$ and lies below the chord $z$. Its second derivative on the interior is $(\operatorname{atanh} x-x)/(x^3\ln 2)$ for $x=\sqrt{1-z^2}$. Summing over pairs yields the product affinity $B_i^m$.

Combining proves the bound (3) for each strict test. No independence between different test records was used in the entropy bounds.

## 3. Equality in the test

Suppress $i$ and write $p(y)=\Pr(W=y)$. If $q=B$ then $0<B<1$. The paired entropy above is $o(B^m)$. Here are details. Under the probability law
$$
              \nu(y)=\sqrt{p(y)p(y+v)}/B
$$
let $Z=\tfrac12\ln(p(y)/p(y+v))$. This is a bounded symmetric variable of positive variance, since $p(y)>0$ throughout and $B<1$. Dividing the sum of paired entropy contributions by $B^m$ gives exactly
$$
 \mathbb E_{\nu^{\otimes m}}
 \left[\cosh(L)\,h_2\left(\frac{1+\tanh L}{2}\right)\right],
 \qquad L=\sum_{a=1}^m Z_a .
$$
The integrand is at most one by the binary bound above and tends to zero as $|L|\to\infty$, by the ordinary small-argument entropy asymptotic. The probability that $L$ lies in any fixed bounded interval tends to zero by the central limit theorem applied to $L/\sqrt m$. This proves the little-oh estimate, including lattice laws. Hence each equality test also makes a strictly positive contribution to (4) for every sufficiently large $m$.

Only finitely many local data are possible for fixed $P,b$, up to the choice of coordinates on observation spaces. In particular a linear observation can always be represented by its kernel. Choose one $m$ working for all violating types, and take $c$ to be the smallest certified positive contribution divided by $m$ (the claim is vacuous if there are no violations). Since $g(T)\le mnG(P)$ this gives (2).

The theorem does not require an assumption of representative sampling for the regions. It leaves open how densely these tests must occur in unrestricted families, whether the critical depolarizing law is attainable, and where the transition is located.
