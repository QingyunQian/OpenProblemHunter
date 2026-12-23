# Ballistic two-site Paulis obstruct global white noise at every depth schedule of a resonant Ising step

[PC-4238](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4238)

Qingyun Qian

## Improvement and scope

For a fixed first-order step of the mixed-field Ising example and independent uniform nonidentity Pauli faults, every positive step-count schedule admits an allowed noise sequence for which the normalized discrepancy stays positive. For growing depths the sequence can have diverging expected fault count and the discrepancy then diverges. This excludes the resonant compilation, not all possible Hamiltonians or steps.

## Argument

### Setup

Specify the fault law as in the concern of [#4755](https://github.com/OpenRSI-Foundation/physics-commons/issues/4755). Each touched wire gets I with probability $1-\epsilon$ and each other Pauli with probability $\epsilon/3$, so each nonidentity letter is attenuated by $q=1-4\epsilon/3$. Retain the independent noiseless input and measurement Haar layers. We use the averaged linear cross-entropy ratio in the question, including subtraction of one in both scores. See [the random-circuit comparison](https://arxiv.org/abs/2111.14907).

On an even periodic chain take fields $g=1,h=2$, step $\pi/4$. Apply first the Z field, then all ZZ bonds in even and odd matchings, then the X field. Absorb the two on-site rotations per matched pair into the first and last two-qubit gates respectively. Thus there are two full matchings per step and $K=nt$ gates in t steps. This is a special resonance of the discrete step, making no assertion of continuous-time integrability or approximation accuracy at long times.

Modulo signs forward Clifford propagation sends $G_i=Z_{i-1}Y_i$ to $G_{i+1}$. The Z field changes only signs, the two ZZ neighbors together multiply the Y by the two neighboring Z letters up to sign, and the X field interchanges Y and Z up to signs. At intermediate matchings the support lies within one site of this moving pair. In particular products of every fourth such seed have disjoint supports throughout, with a spacing of six used below for convenience. Restrict to n divisible by six, enough to rule out convergence.

### Upper bound on the fitted coefficient

Range over nonidentity unsigned input Paulis P. Let $P_l$ be the propagated string after l matchings, $w_l$ its weight, and $D(P)=\sum_{l=1}^{2t} w_l$. Then
$$
 \bar F=\frac{\sum_{P\ne I} 3^{-w_0-w_{2t}} q^{D(P)}}{\sum_{P\ne I}3^{-w_0-w_{2t}}}.
$$
Indeed expand each output distribution in binary characters and use Parseval for the linear cross score. For each final support the independent Haar measurement axes kill unequal Pauli labels and supply $1/3$ per occupied site. Squaring the input product expectations supplies the initial weight factor by the same second moment. Clifford propagation is bijective and the identity term is removed by centering.

The denominator is at least $(1+3^{-4})^{n/6}-1$ by the separated seeds. Normalize these weights on all nonidentity strings. At any fixed matching the number with $w_l\le rn$ for small fixed $r>0$ is at most $(n+1)\exp[n(H(r)+r\log3)]$, with H the binary entropy in nats, by bijection. Choose r making this exponent rate less than $\log(1+3^{-4})/6$. Since individual unnormalized weights are at most one the probability of low weight is exponentially small uniformly in l. Markov on the **fraction** of low-weight layers shows that except for exponentially small mass, at least t layers have weight greater than rn, even for very large t. Hence
$$
 0<\bar F\le \exp(-4\epsilon rnt/3)+O(e^{-c_1n})
$$
for some positive constant $c_1$ and sufficiently small noise.

### A joint test visible to the random bases

Include the Haar choices in the data, which preserves the averaged total variation by disintegration. For each separated seed form a bounded variable. Multiply its ideal signed input expectation (including the known propagation sign) by the product of the two final outcome signs, the two components of their Haar measurement axes along the letters of the final pair, and nine. Its absolute value is at most nine. Under the ideal law its mean is $1/9$, under the noisy law $q^{D(G_i)}/9$, and under independent uniform outcomes zero. In fact averaging the axes recovers exactly the indicated Pauli expectation. For two distinct seeds the same calculation recovers the product Pauli, with attenuation the product of their attenuations because the supports stay disjoint at each fault layer. The two input factors also separate. Thus pairwise covariance is zero under each of the three laws, without assuming independence of full measurement outcomes. Each seed costs at most $8t$ occupied wire locations.

Set $\epsilon=\eta\sqrt t/(nt)$ for any fixed $\eta>0$ small enough for the prescribed ceiling. Then $\epsilon^2 K=\eta^2/n$, $\epsilon K=\eta\sqrt t$. For schedules with $t\le n$ the individual seed attenuation tends uniformly to one. For arbitrary schedules instead use
$$
 \epsilon=\eta\min(\sqrt t,\sqrt n)/(nt).
$$
This retains all promises including diverging expected count when $t\to\infty$, and ensures $\epsilon t=o(1)$ in every case. Chebyshev gives probability tending to one for the seed average to exceed $1/18$ under the noisy law, and tending to zero under uniform outcomes. The fitted mixture assigns at most $\bar F+o(1)$ to this event. Therefore the averaged TV is at least $1-\bar F-o(1)$, with $\limsup\bar F<1$, and division by $\bar F$ proves the claims along the indicated sizes. A noise schedule is defined for other sizes by the same formula. This mechanism does not address generic non-Clifford steps.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
