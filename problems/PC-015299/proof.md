# A Boolean black-box barrier for relative probability estimation via QXC

## Result and access model

Let $x$ be an arbitrary $M=2^n$ bit truth table. Both the reduction and the circuits it describes may query the reversible bit oracle for $x$ coherently. The reduction can also ask adaptive **classical** QXC queries about such verifiers. It may retain a quantum workspace between calls. Each answer is a binary rational in the allowed interval, with a fixed answer per query string. The reduction must succeed for every valid implementation. It does not receive a coherent gate for a canonical choice of the estimates.

There is no polynomial-query reduction in this model from relative estimation of fixed-input acceptance probability to QXC, even for positive probabilities, bounded error and constant relative accuracy $1/8$. Here the witness length, verifier queries, inverse gap, inverse tolerance and number of direct and QXC queries must all be polynomial in $n$. The proof is uniform over all intervening oracle-independent computation. In particular it excludes black-box constructions that feed a circuit and its inverse into larger verifiers and process their approximate dimensions classically.

The distinction matters. The problem for explicit gate lists allows inspecting their structure and remains open. A unitary with a continuously varying tiny angle would give an easier continuity obstruction. Here each differing bit is perfectly distinguishable at a known address.

## 1. Relative estimates recover the exact Hamming weight

Let $W=|x|$. Starting with integer bounds $0\le L\le W\le U\le M$, form a circuit for
\[
 p_L=\left(\frac{2W-(2L-1)}{4M}\right)^2.
\]
A uniform index on $2M$ items counts each marked input twice. A fair branch qubit selects this predicate or a known predicate of size $2L-1$ with a negative branch sign. Compute the predicate into a flag, erase any scratch and project the index and branch back onto their uniform states and the flag onto one. When $L=0$ use a **positive** sign and one known item instead. All gates apart from the bit queries are ordinary reversible logic and Hadamards. The success test can be combined into one output bit.

For $z$ within $1\pm1/8$ of $p_L$, the real interval
\[
 L-\tfrac12+2M\,[\sqrt{8z/9},\sqrt{8z/7}]
\]
contains $W$. Its length is at most $(\sqrt{9/7}-1)(U-L+1/2)$. Round inward to integers and intersect with the old bounds. For $U-L\ge1$ the width shrinks by a factor smaller than $1/4$. The comparisons can use squared rationals. Thus $O(n)$ adaptive estimates suffice even for parity. A bounded-error subroutine is amplified by independent repetition and medians for each fixed oracle and fixed reply table before the next step is chosen.

## 2. A one-sided smooth count

Fix a particular query. Write $A_x$ for the verifier effect, $m$ for its witness length, $D=2^m$, $T$ for its bit-query bound, $g=a-b$, $k=m+2$. For the table $y=x^{(i)}$ flip only bit $i$. For every unit witness $v$,
\[
 \sum_{i=1}^M \|(A_x-A_{x^{(i)}})v\|^2\le16T^2.
 \tag{1}
\]
Indeed implement $A_x$ as the compression of $V_x^\dagger P V_x$ with clean ancillas and acceptance projector $P$. Telescope the at most $2T$ queries, with the prefix on $x$ and suffix on $y$. Each summand has norm at most twice the norm on address $i$ at that point in the fixed $x$ computation. Every intermediate norm is at most one even through $P$. The triangle inequality in the direct sum over $i$ proves (1). Deferred measurements and controlled, padded oracle calls are allowed.

Set
\[
 f(t)=\min\{1,((t-b)_+/g)^k\},\qquad R_x=\operatorname{Tr} f(A_x).
\]
Then $D_a(x)\le R_x\le D_b(x)$. This statistic is for constructing an adversarial answer, so its computational cost is unrestricted. The key inequality is
\[
 \left(\sum_i (R_x-R_{x^{(i)}})_+^2\right)^{1/2}
 \le (4Tk/g)\,D^{1/k} R_x^{1-1/k}.
 \tag{2}
\]
To prove it, let $(\lambda_j,v_j)$ and $(\mu_l,u_l)$ be eigenpairs at $x,y$. Expand the trace difference as a sum of $f(\lambda_j)-f(\mu_l)$ weighted by $|\langle v_j,u_l\rangle|^2$. A positive difference is bounded by $(k/g)f(\lambda_j)^{1-1/k}|\lambda_j-\mu_l|$, by the scalar slope on the intervening interval. For fixed $j$ the weighted mean absolute eigenvalue difference is at most its root mean square, exactly $\|(A_x-A_y)v_j\|$ for the latter. Take the Euclidean norm over the positive drops at $x$, apply (1) to each $v_j$, and use Hölder on the sum over $j$. This avoids assuming that the eigenbases agree. Crucially, $D^{1/k}<2$.

## 3. A valid table with few changing neighbors on average

Couple the tables for all $x$ by using the same independent random seed per query **string**. Tolerances can be reduced to $0<\epsilon\le1/2$. Use one uniform threshold in $[1/3,2/3]$ and return zero below it. Otherwise round $R_x$ down on a log grid of mesh $h=\epsilon/4$ with independent uniform shift modulo $h$. Round that result down again to a dyadic grid of step at most $\epsilon/16$. These produce polynomial-bit strings with a fixed encoding. The first case has $D_a=0$. The second gives a value between $(1-\epsilon)R_x$ and $R_x$, since $R_x\ge1/3$. Hence every realized table is valid. No real-valued randomness is supplied to the reduction.

For $R_x>R_y$ the probability of different strings vanishes if $R_x<1/3$. Otherwise it is at most
\[
 \frac{C}{\epsilon}\frac{R_x-R_y}{R_x}
 \tag{3}
\]
for an absolute constant, e.g. $C=16$. If the relative drop is at least half use the trivial bound. Otherwise the log difference is at most twice the relative drop, and two grid cells can differ with probability at most that log difference divided by $h$. A threshold crossing has probability at most $3(R_x-R_y)$ and requires $R_x\le4/3$ in this small-drop case. Dyadic postprocessing cannot create any differences.

Sum (3) over the neighbors with smaller $R$, using Cauchy–Schwarz and (2). For **every** $x$ and every fixed query, the expected count of such changed answers is at most
\[
 C_1 \sqrt M\, T(m+2)/(g\epsilon).
 \tag{4}
\]
Here $R_x^{-1/k}\le 3^{1/k}$ in the only relevant case. Only downward changes are bounded at a single endpoint. Treating upward changes the same way at that endpoint could give a false conclusion, for example for a query detecting a single marked item.

## 4. Adaptive reductions and endpoint charging

Include every classical query and answer permanently in a transcript register, copying it at the classical interface even if later discarded by the algorithm. Pad shorter executions and use common rounds for direct and classical oracle calls, with idle options. Between calls everything is a common quantum channel, including any measurements and the formation of a classical query. For fixed coupled tables, compare the states at $x$ and $y=x^{(i)}$ by trace distance. Average over uniform $x,i$ and the shared table seeds.

A direct query increases this average distance by at most $2/\sqrt M$. Insert the state at $x$ acted on by the oracle at $y$ as intermediate, purify, and use twice the square root of the address probability at $i$ in the $x$ computation. Summing these square roots costs at most $\sqrt M$ per $x$.

At the classical interface the states are block diagonal in transcripts including the current query. For a common block with subnormalized states $\rho,\sigma$ and trace masses $p,q$, different answers increase its trace distance contribution by at most
\[
 \tfrac12(p+q-\|\rho-\sigma\|_1)\le\min(p,q).
\]
Equal answers cost zero. A repeated string in a common transcript cannot have differing answers, since both tables are consistent with the transcript. A block absent on one side also costs zero.

For each edge and changing block, charge this increment to the endpoint with larger $R$ for the current query. Equal $R$ always gives identical answers. The charge is bounded by the mass of that transcript **at the chosen endpoint alone**, times the indicator of a changed answer. Drop the requirement that the other endpoint reaches the block. For a first occurrence at the chosen endpoint, its transcript mass *before the reply* depends on the seeds of preceding strings only. This remains true for branches created by quantum measurements because all accesses to the reply table have a classical transcript. Consequently we may average the indicator with the fresh seed as in (4), then sum the transcript masses, which total at most one per endpoint. Both orientations of each edge are included, costing a factor two at most.

For $r$ direct queries and $s$ classical rounds, the final mean trace distance is therefore at most
\[
 \frac{2r+2 C_1 s\max_{\rm queries} T(m+2)/(g\epsilon)}{\sqrt M}.
\]
Uniform bounds over admissible query descriptions are understood. Invalid calls can be given a fixed reply independent of the oracle. If the algorithm computed parity with success at least $2/3$ on each input for every valid answer table, **every** adjacent pair for any fixed seeds would have output distance at least $1/3$. This contradicts the bound for polynomial resources, and Section 1 completes the separation.

## Scope

The argument gives a quantitative finite-input obstruction and uses no unproved complexity separation. No single canonical QXC implementation is assumed. The argument with transcript blocks needs a classical interface to the interval estimates. Coherent access to a selected function of the verifier is outside this result. So is an algorithm exploiting the syntax of an explicit implementation of $x$. No lower bound for explicit unrelativized circuits is inferred.
