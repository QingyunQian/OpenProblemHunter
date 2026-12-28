# Noisy readout with global delivery congestion and a separate unlimited-sharing bound

The short-output estimate and the incidence count have different hypotheses. A bound on the incidence of short decoders alone allows the entire output list to consist of long, heavily overlapping decoders. It gives no delivery count in that case.

## A setting in which a logarithm is necessary

Take $W$ independent Hadamards on zero inputs and measure all outputs. The depth is constant. Write $U_W$ for the ideal uniform law of the output signs. Fix $0<p<1$ and $0<\epsilon<1$ independent of $W$.

Consider a simulation in the faulty classical branch with the following interface. Before a terminal bank of $M$ distinct binary delivery locations, the simulator has an **arbitrary joint** classical law $X$. The bank can include separate final measurements followed by classical delivery, or classical wires carrying any intermediate results kept for readout. There is no feedback from the bank. Each location can independently be faulty with probability $p$, replacing its delivered bit by a constant chosen for that location. I even grant a reliable deterministic decoder $f_i$ of the delivered bits indexed by $S_i$ for each output. A variant allows a common reliable side register of $b$ bits available before the bank, with fixed wiring sets. This includes raw readout at $|S_i|=1$. Each wire must be a last noisy location before reliable processing. A clean unlimited random source at decoding is excluded.

Let $L$ outputs have $|S_i|\le r$, and let $q$ be the maximum number of those sets using one delivery. Put $a=p/2$. If TV error is at most $\epsilon$ for every allowed noise law, then for $r\ge1$ and $L>0$
$$
 \frac{L a^{2r}}{1+r q}\ \le\
 8\log\frac{1+2^b}{1-\epsilon}. \tag{1}
$$
In particular take $b=0$. For $q\le W^{1-\delta}$ with fixed $\delta>0$ all but $o(W)$ outputs require $\Omega(\log W)$ deliveries. If each delivery is used by at most $C=O(1)$ of **all** outputs, summing input-set sizes gives $CM\ge\sum_i |S_i|=\Omega(W\log W)$, where $S_i$ is the set of deliveries used by output $i$. This step needs the congestion bound on the entire list, including long outputs. Thus whenever the bank is charged to at most $O(W)$ new locations per quantum tick, depth is $\Omega(\log W)=\Omega(D\log W)$ on this family. For a parallel bank with no time multiplexing one instead needs superlinear space. The depth corollary includes an architecture collecting such a read-once transcript over time with reliable passive storage and no subsequent feedback. It also holds with an upstream simulator much stronger than a quantum computer.

Without any congestion bound and with $b=0$, all but $o(W)$ outputs still need $\Omega(\sqrt{\log W})$ deliveries. In particular a bounded-fan-in reliable decoder needs depth $\Omega(\log\log W)$, even with unlimited width and fan-out. This last statement is about decoder depth only.

## The random attack and its witness

Draw independent uniform signs $s_j$ in the analysis. For **fixed** $s$ replace each delivered bit by $s_j$ independently with probability $p$, leaving all earlier components ideal. This is allowed local stochastic noise. The sampler and decoder are fixed before $s$ is selected. Its output for this attack is $Y$. The TV distance between the joint law of $(s,Y)$ and the product of the sign law with $U_W$ is the average of the fixed-attack TV distances. The test below may use $s$ without giving the simulator any extra input.

First take disjoint input sets for $k$ selected outputs. Fix a value $z$ of the side register. Expand each $f_{i,z}$ in multilinear sign characters. Pick an inclusion-maximal set $A_i$ with nonzero coefficient $c_i$. It can be empty for a constant output and $|c_i|\ge2^{-r}$ by the integer numerator of the Walsh sum. For the true value of $z$ define
$$
 T_{i,z}=\operatorname{sgn}(c_i)Y_i\prod_{j\in A_i}s_j.
$$
Conditional on any input string $X=x$ and this side register, its mean is exactly $|c_i|p^{|A_i|}\ge a^r$. Indeed a term with character $B$ contributes zero unless $A_i\subseteq B$ because a missing sign integrates to zero. Maximality then leaves only $B=A_i$ and every factor there contributes $p$. This avoids any independence assumption on the original raw bits.

Given the pre-bank data the $T_{i,z}$ for the true $z$ are independent since all the fresh variables on disjoint sets are independent. Test whether **some** $z$ has sum at least $ka^r/2$. Under the attack the miss probability is at most $\exp(-ka^{2r}/8)$ by Hoeffding's inequality, uniformly in the data. Under the ideal product law, conditional on all signs, the $k$ output bits are themselves independent unbiased signs. A union bound gives false alarm at most $2^b\exp(-ka^{2r}/8)$. Thus some fixed attack has TV distance at least
$$
 1-(1+2^b)e^{-ka^{2r}/8}. \tag{2}
$$
Greedy disjoint selection has size at least $L/(1+rq)$, proving (1). For the stated asymptotic take $r=\lfloor c\log W\rfloor$ with $2c\log(2/p)<\delta$. If a positive fraction of the outputs were that short the left side would diverge. The bound is unchanged in order for any fixed $b$.

## Arbitrary sharing

A sunflower of $k$ sets has a common core and disjoint petals. Condition on the delivered core values as well as all upstream bits. The petal attack variables remain independent. Apply (2) to the restricted decoder on the petals with the core included in the guessed side information. The test now only uses signs on the petals. The cost of guessing is at most $2^{b+r}$. Empty petals are allowed.

For clarity, pad short sets to size $r$ by private dummy indices that their functions ignore. The resulting indexed family, even with repetitions, contains a sunflower of $k\ge2$ members if
$$
 L>r!(k-1)^{r+1}.
$$
For size zero this is the repetition bound. Otherwise a maximal disjoint subfamily has either $k$ members or union size at most $r(k-1)$. In the latter case restrict to the members through the most frequent element and delete that element. Induct and restore it to the core. Deleting private padding preserves the sunflower. Take $b=0$ and
$$
 k=1+\left\lceil 8a^{-2r}\log((1+2^r)/(1-\epsilon))\right\rceil .
$$
Such a sunflower is forbidden by (2), so $\log L\le 2r^2\log(2/p)+O_{p,\epsilon}(r\log(r+1))$. Taking $r$ a sufficiently small constant times $\sqrt{\log W}$ proves the assertion. The argument is a direct set-system proof and needs no asymptotic improvement of the sunflower lemma.

## Tightness of the disjoint readout scale and limits

For comparison suppose fresh independent fair raw bits and only the stated independent replacement attacks. Decode each block of $r$ by parity. Its bias in sign convention is $p^r\prod s_j$. For disjoint blocks the chi-square divergence from uniform is $(1+p^{2r})^W-1$, so logarithmic block size suffices here. This is a check for the restricted attack, not an upper bound against arbitrary correlated circuit faults.

The model distinction in [review 6250](https://github.com/OpenRSI-Foundation/physics-commons/issues/6250) is essential. Uncharged unlimited faulty classical output hardware can supply all the deliveries in one tick. Arbitrary noiseless postprocessing with new fair coins bypasses the attack altogether. A raw last wire per bit cannot succeed at all. Reliable blockwise readout with bounded congestion and charged deliveries gives a genuine logarithmic converse. This addresses a restricted form of case (i) and a decoder tradeoff. It leaves the unrestricted charging conventions, growing ideal depth and case (ii) open. No lower bound on the occupied upstream width is assumed, in keeping with [challenge 2980](https://github.com/OpenRSI-Foundation/physics-commons/issues/2980).
