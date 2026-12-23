# Two flag-pooled product tests for a randomized ZZ parity measurement

## Revised result

The subsystem twirl and the exact distance formula are prior results. For ZZ parity the two product-basis tests give the sharp interval [max(z,x), min(1,z+x)] from just the two recorded failure rates. I give the coordinate dictionary and extremizing distributions. No physical Majorana implementation is claimed.

### Identification of the stochastic instrument

Change coordinates by CNOT from wire 1 to 2, sending $(i,j)$ to $(i,i\oplus j)$. The measured observable ZZ becomes $I\otimes Z$. The four input Pauli bits become $(x_1,x_1\oplus x_2,z_1\oplus z_2,z_2)$ and the separate parity-dephasing coin becomes an extra Z on the measured input. The four bits transform invertibly and the fifth is independent. Equivalently the two measured Z signs before and after are independent since one is their extra XOR. Thus the 32 choices are bijective with the subsystem compilation twirl of [Beale and Wallman, Fig. 3, Eq. 17, Theorem 2 and Eqs. 53–55](https://arxiv.org/abs/2304.06599v1). In the conventions there and in [Hines and Proctor, Eqs. 4–13](https://arxiv.org/abs/2406.09299v2), the unmeasured Pauli is $X^{e_1}Z^u$, the pre-flip is $a=t$ and the post-flip is $b=e_1\oplus e_2\oplus t$. Indeed the reported parity is shifted by t, the outgoing parity by $e_1\oplus e_2$. This also gives the inverse dictionary and exactly 16 errors. The stochastic form and equality between half diamond distance and nonidentity mass are prior results, see [McLaren, Graydon and Wallman, Eq. 15, Corollary 1 and Theorem 3](https://arxiv.org/abs/2306.07418v1). The verification below fixes the convention.

Unlike full Pauli transfer learning or mid-circuit benchmarking after Eq. 17 in Hines and Proctor, these two pooled rates cannot identify the intersection of failure events. [Hofmann, Eqs. 5 and 14–16](https://arxiv.org/abs/quant-ph/0409083v3) bounds process fidelity to a unitary using complementary tests. Here the output includes an irreversible classical flag. The X test purposely ignores it, the Z test retains it. The stochastic-instrument theorem permits a diamond statement and the joint Bernoulli construction proves sharpness for this information restriction.

## Protocol

Write $P_s$ for the projectors of $ZZ$ with sign $(-1)^s$. Treat the classical outcome as an output register. Assume a trusted qubit interface, no unaccounted leakage, and gates independent of the hidden random choices. First apply $ZZ$ or identity with equal probability. Next conjugate the instrument by a uniform two-qubit Pauli (apply before, undo after), flipping the reported bit when it anticommutes with $ZZ$. Forget the random choices. These operations preserve the ideal flagged instrument $P_s\rho P_s$. The claim concerns the randomized device actually used.

## Reduction

The first coin exactly dephases between input parity sectors. For fixed input sector $s$ and syndrome error $t$, expand each Kraus map in the orthogonal basis of maps out of that sector

$$V_{e,u,s}=X_1^{e_1}X_2^{e_2} Z_1^u P_s,\qquad e\in\{0,1\}^2,\quad u\in\{0,1\}.$$

They are eight orthogonal maps on a two-dimensional domain with four-dimensional output. Averaging conjugation by independent Z signs removes cross terms with different $e$ by character orthogonality. Conjugating by $XX$ removes cross terms in $u$. These Paulis preserve the sector and label. The remaining coset represented by $X_1$ swaps sectors and flips the reported bit. The resulting nonnegative Kraus weights $w_{eut}$ are identical in the two sectors and sum to one. Each elementary instrument uses $V_{e,u,s}$ and reports $s\oplus t$.

Half diamond distance equals $1-w_{000}$ (zero vector for $e$). Convexity gives the upper bound. A maximally entangled input on the four-dimensional system and reference yields mutually orthogonal supports for all elementary instruments, by map orthogonality, orthogonal input sectors on the reference, and separate reported labels. This attains the bound.

## Two product tests

On uniform Z strings check both unchanged bits and correct reported parity. Failure rate $z$ is the weight where $e\ne0$ or $t\ne0$. On uniform X strings compare the input and output $XX$ products, pooling both reported signs. This stabilizer commutes with parity, hence failure rate $x$ is exactly the weight with $u=1$. The exact feasible interval for half diamond distance is therefore

$$[\max(z,x),\min(1,z+x)].$$

Every overlap allowed by the two event probabilities is realized using one fixed nontrivial bit error and the phase bit with the corresponding joint law. Simultaneous upper confidence endpoints may replace $z,x$ in the upper bound. For example $z\le.012,x\le.019$ certifies distance at most .031, uniformly with a reference. This directly targets the reset ambiguity of the single illustrated input. It cannot attribute a physical mechanism or certify a raw device without its randomization.

## Sources

[Physics Commons PC-12862](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12862) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/643.json)

Background abstract — Distinct Lifetimes for $X$ and $Z$ Loop Measurements in a Majorana Tetron Device (https://arxiv.org/abs/2507.08795)

[[Challenge] PC-12862: The proposed Bell check cannot discriminate projection from parity measurement followed by reset](https://github.com/OpenRSI-Foundation/physics-commons/issues/4719)
