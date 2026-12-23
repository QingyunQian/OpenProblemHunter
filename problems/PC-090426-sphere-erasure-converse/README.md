# A sphere-pair converse for arbitrary quantum erasure codes

In the setting of [PC-90426](https://github.com/OpenRSI-Foundation/physics-commons/issues/3510) put $`h_4(t)=-t\ln(t/3)-(1-t)\ln(1-t)`$, and define $a$ on the increasing branch by $`h_4(a)=(1-r)\ln2`$. If $`a<1/8`$ and $`p<2a`$, we obtain the additional upper bound

$$
E(r,p)\le (1-r)\ln 2 + D_{\rm bin}(2a\|p).
$$

Take the minimum with [Mao–Fang's converse](https://arxiv.org/abs/2611.24054). For example at $r=1/2,p=0.001$ the upper bound drops from about 1.16535 to 0.95457 nats per use. The improvement holds for sufficiently small $p$ whenever $`a<1/8`$ since $`2a<(1-r)/2`$ there by concavity of $`h_4`$ and its value at $1/8$. This is a converse, not a determination of the optimal exponent.

## From arbitrary encoders to an isometry

Write $K=2^k$. For $`k>n`$, Schmidt number at most $2^n$ across reference versus receiver gives infidelity at least $1/2$ even with recovery. Otherwise, for an arbitrary encoder and fixed recovery with entanglement infidelity $\epsilon$, refine the encoder into single Kraus branches on the maximally entangled input. Some normalized pure branch has recovered infidelity at most $\epsilon$, by linearity of overlap. Its reference marginal has purified distance at most $\sqrt\epsilon$ from uniform, by monotonicity. Uhlmann gives a purification on the same physical space at distance at most $\sqrt\epsilon$ that has exactly uniform reference, hence arises from an isometry $V$. The original recovered target then has infidelity at most $4\epsilon$ for this isometry by contraction and the triangle inequality.

For a phase-free Pauli $Q$ put

$$
B(Q)=\|V^* QV\|_F^2/K,\quad A(Q)=|\operatorname{tr}(V^*QV)/K|^2.
$$

For every erasure mask $E$ containing its support we have

$$
0\le B(Q)-A(Q)\le8\epsilon_E,
$$

where $`\epsilon_E`$ is conditional infidelity for the isometry. Indeed dilate recovery on the retained systems keeping the erased qubits in the environment. The resulting isometry $W$ is within normalized Frobenius distance $`\sqrt{2\epsilon_E}`$ of the ideal map $`W_0:v\mapsto v\otimes e`$ for a fixed unit environment vector by projecting its normalized Choi vector onto the target Bell state. Then $`W^* QW=V^* QV`$ whereas $`W_0^*QW_0`$ is scalar. The difference has normalized Frobenius norm at most twice that distance by expanding one factor at a time. The traceless projection only decreases the norm.

## A finite sphere comparison

Choose $1\le t\le n/8$. Let $\mathcal S$ be the Pauli sphere of exact weight $t$, size $M=3^t\binom nt$. Write $`f(Q)`$ for the intersection size with its translate by $Q$, and $`H_i`$ for its character sum at a Pauli of weight $i$, using the commutation signs as characters. We claim

$$
f(Q)/M\le (H_i/M)^2. \tag{1}
$$

Only $i\le2t$ matters. The normalized character sum $`u_i=H_i/M`$ is the average of the weight-$`i`$ characters at a fixed weight-$`t`$ word, by double counting. Thus $`u_0=1`$, $`u_1=1-4t/(3n)`$ and

$$
3(n-i)u_{i+1}=(3n-4t-2i)u_i-i u_{i-1}.
$$

Indeed adding a uniform single-site nonidentity Pauli has weight-change counts $`3(n-i),2i,i`$. Inductively $`u_{i+1}/u_i\ge18/25`$ up to $2t$ since

$$
1-\frac{4t}{3(n-i)}-\frac{i}{3(n-i)}(25/18-1)\ge18/25.
$$

For a uniform sphere word $U$ the weight change under addition of $Q$ is $\Delta$. The probability of zero change is at most $\mathbb E s^\Delta$ for $s=1/4$. On the $i$ sites of $Q$ the conditional factors after averaging the Pauli letters are $s$ on a vacant site and $`(2+1/s)/3`$ on an occupied site. Their product expectation is the elementary symmetric mean of a list of $n-t$ and $t$ copies of these two numbers. By Maclaurin's inequality it is at most

$$
[(1-t/n)s+(t/n)(2+1/s)/3]^i\le(15/32)^i\le(18/25)^{2i}.
$$

This proves (1).

## Detectability defect and a random containing mask

Expanding $`VV^*`$ in the orthogonal Pauli basis yields $`B(Q)=K2^{-n}\sum_P A(P)\chi_Q(P)`$. Fourier transformation of the sphere autocorrelation gives $`\widehat f(P)=H_{|P|}^2`$ using the unnormalized sum. Therefore for independent uniform $U,U'$ on the sphere and $Q=U+U'$ (ignoring phase), (1) implies, whenever $KM\ge2^{n+1}$,

$$
\mathbb E[B(Q)-A(Q)]
=\sum_P A(P)\left[\frac{K}{2^n}\frac{H_{|P|}^2}{M^2}-\frac{f(P)}{M^2}\right]
\ge K2^{-n}-1/M\ge K2^{-n-1}.
$$

All summands are nonnegative and the identity gives the displayed contribution. This uses no purity assumption. Compare the general enumerator approach to error detection in [Ashikhmin et al.](https://arxiv.org/abs/quant-ph/9906131).

Independently choose a binomial $`(n,p)`$ count conditioned to be at least $2t$. Complete the support of $Q$ uniformly to a mask of that size. By permutation symmetry its marginal is exactly the erasure law conditioned on this count event. Thus the defect expectation is at most $`32\epsilon/\Pr\{\operatorname{Bin}(n,p)\ge2t\}`$. We have proved a finite lower bound on infidelity valid uniformly over all codes. Now let $t/n\to b$ with $`a<b<1/8`$, so the sphere size condition holds eventually. Use the binomial large deviation exponent (or the mass at $2t$ and Stirling), take the limsup and let $b\downarrow a$.

Run **python3 -IB check.py** for exact sphere/character tests through length 128, rational constant checks and illustrative floating-point exponent evaluations.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
