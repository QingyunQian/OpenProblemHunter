# Three layers, two edge colors and an exact percolation certificate

For any three prescribed matching layers, including nonlocal pairings, suppose only the **first** layer has independent Haar two-qubit gates. The next two layers can have arbitrary specified gates. Use the single-qubit convention $\mathcal D_p(\rho)=(1-p)\rho+pI/2$ after each layer. At fixed $p\ge1/5$, given the gates, there is a classical sampler within TV $\epsilon$ on a $1-\delta$ fraction of draws in time polynomial in $n,1/\epsilon,1/\delta$. This treats depth three, without answering the existence question at other noise or depth.

It suffices to work at $p=1/5$. For larger $p$, insert extra independent local depolarizations after each of the three noise layers. These can be local operations before the next gates or extra classical flips at readout. Put $c=(1-p)^2$ and $B=(1-c)/4$.

## 1. Dilute the first matching

In a Schmidt basis the first noisy pair has diagonal
$$
 (A,B,B,D),\quad A=(1-p)(1+u)/2+p^2/4,\quad D=(1-p)(1-u)/2+p^2/4,
$$
and only the $00,11$ coherence $R=c s$, $s=\sqrt{1-u^2}/2$, and its adjoint. Here $u$ is the ordered Schmidt probability gap. Its Haar density is $3u^2$ on the unit interval by the two-by-two induced measure of [Życzkowski and Sommers](https://arxiv.org/abs/quant-ph/0012101).

A positive remainder of this form with nonnegative coherence $r\le B$ is a mixture of product states. Explicitly if the remaining first and last entries are $A',D'$, choose $\alpha\le A'$ with $r^2/\alpha\le D'$ when $r>0$. The four weights $(\alpha,r,r,r^2/\alpha)$ form a product table. Use product amplitudes with these squared moduli and opposite local phases uniformly chosen from fourth roots of unity. Their average keeps the desired corner coherence and kills the others. The residual diagonal is classical. For $r=0$ only the diagonal is needed.

If $R\le B$ use this construction directly. Otherwise write $t=R-B$. Subtract a pure, unnormalized vector projector with amplitudes $\sqrt x,\sqrt y$ on $00,11$ and $xy=t^2$. This is legal if
$$
 x\le A,\qquad y\le D,\qquad (A-x)(D-y)\ge B^2 .
$$
The remaining coherence is $B$. Use the least mass $x+y$ among the following feasible choices.

* The original pure Schmidt vector with weight $t/s$ is always feasible. Indeed each of $A,D$ dominates $c$ times the corresponding Schmidt probability, so the remaining corner determinant condition holds.
* Try $x=ht,\ y=t/h$ for $h$ in $\{1,5/4,3/2,2,5/2,3,4,5,6\}$.

Independently sample this mixture on each first edge, retaining an active edge only when the pure residual branch of mass $x+y$ is drawn. Otherwise we have two known product inputs, including sampled classical randomness. The active indicators are independent under the joint law of gates and branch draws.

The exact-arithmetic certificate `verify.py` gives the mean active probability
$$
 a\le 72652181599571153/343597383680000000 < 217/1000.
$$
It partitions the gap into 4096 equal intervals. In each it rounds $s$ up at the left endpoint using integer square root, takes lower bounds on $A,D$ from opposite endpoints and uses only choices verified on the whole interval. Each accepted mass bound and the fallback $c-B/s$ increase with $s$ when positive. Rounding upward before weighting by $v^3-u^3$ on an interval $[u,v]$ gives a rational upper sum. The cutoffs can also be used directly as a fixed interval strategy.

## 2. Dilute the last matching

Treat the gates of the middle layer as vertices. Pad unused wires with trivial singleton vertices when necessary. The second noise layer is independently either identity with probability $1-3p/2$ or a measure-and-prepare operation with probability $3p/2$, since measuring a uniform Pauli axis and preparing the outcome shrinks the Bloch vector by $1/3$. The third noise layer at readout independently replaces each bit with a fair bit with probability $p$. Predraw these flags. A last edge is needed only if both middle output wires survived the measure-and-prepare flags **and** at least one final bit was not replaced. Hence its active probability is
$$
 b=(1-3p/2)^2(1-p^2)=294/625.
$$
Last indicators are independent of the first indicators and of one another.

A measure-and-prepare wire can still transmit classical data. First simulate the middle gates, sampling **all** flagged local measurements and retaining their outcome states, before doing any final gates. This requires only components of active first edges. A final gate with just one surviving wire now induces a known local measurement on it, with the other input supplied by its classical record. An entirely replaced pair can be traced out. All remaining joint measurements are internal to the combined components. Conditioning on the stored outcomes is essential to this sampling order.

## 3. A two-type exploration

Each middle vertex has at most two incident edges of each color. In exploring its component an arrival on a first edge leaves at most one first and two last trials. Arrival on a last edge interchanges these counts. Unexamined indicators have the independent probabilities above under the joint law. Loops, repeated vertices and previously inspected edges only decrease fresh discoveries. The branching domination after the initial vertex has mean matrix
$$
 \begin{pmatrix}a&2b\\2a&b\end{pmatrix}.
$$
Its spectral radius is less than one exactly when $a+b+3ab<1$, certified here. To see the exponential total-size tail, use positive queue weights $v=(I-M)^{-1}\mathbf1$ for this matrix $M$. Each processed item has expected weight increment at most $-1$ and bounded increments. A small positive exponential moment of the increment is therefore at most a constant strictly below one, uniformly over types. Iterating on survival for $k$ steps gives a geometric bound, since the initial queue weight is bounded and the surviving weight is nonnegative.

Abort to an arbitrary string on a component above $K=C\log(n/(\epsilon\delta))$. Union bounding over roots, then applying Markov to the conditional abort probability given the circuit, bounds it by $\epsilon/2$ except on a $\delta$ fraction of circuits, for sufficiently large $C$. Small components are simulated with $2^{O(K)}$ arithmetic. The joint-law estimate thus gives a typical **instance** guarantee.

For the usual computable gate-input model one may first round each gate to an algebraic unitary within $O(\epsilon\delta/n)$, using an orthonormalization of rounded columns. The resulting output error is bounded by telescoping. To retain the Haar bound, use the certified interval strategy with the gap interval enlarged by the small rounding tolerance, or use its fixed rational upper sums with a boundary allowance. More explicitly the ordered gap changes by at most a constant times the gate rounding error. The probability to cross any of the 4095 internal boundaries is at most a constant times 4096 times that error by the bounded density. Outside these strips each rounded gate satisfies the same interval bound. Take independent gate rounding with sufficiently small absolute tolerance as well, so the extra probability fits the strict slack in $a<0.217$. Constant-size algebraic operations in the decomposition have fixed degree. For component simulation one can round the local mixture weights and normalized states to polynomially many bits, with total trace error below $\epsilon/2$ including gate rounding. Equivalently, evaluate unnormalized outcome probabilities for each small component by finite sums and products to additive accuracy $\epsilon\,2^{-O(K)}/\mathrm{poly}(n)$ before sampling, avoiding division by tiny conditional probabilities (retain subnormalized postmeasurement blocks until sampling their outcomes). Normalization of a sampled rare block can also be handled by discarding outcomes of total probability below the error budget. There are at most $2^{O(K)}$ outcomes per component.

The threshold is a sufficient condition from a specific decomposition. No hardness conclusion follows on reversing the inequality.
