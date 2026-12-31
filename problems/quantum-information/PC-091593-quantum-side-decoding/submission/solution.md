# PC-91593 · Matching redistribution exponents with noncommuting receiver side information and arbitrary quantum target sectors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can shared entanglement and free feedback match the non-signalling exponent for quantum state redistribution?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091593/)

**Partial result**

If RB is a direct sum over orthogonal reference sectors of pₓ ρₓ ⊗ σₓ, and the target R(BC) is supported on matching orthogonal sector pairs Rₓ ⊗ Yₓ with no coherence between sectors, then f_EA ≥ (1−e⁻¹)²e⁻⁴ f_NS / [4(m+2)²] for m worst-case forward bits. Thus the strong converse exponents coincide at every rate. A spectral allocation of the forward budget combines a quantum decoder for a list of effects with a state-splitting subroutine.

Arbitrary reference–receiver correlations within the initial sectors and overlapping target sectors remain open. The effective channel used to upper-bound an NS protocol need not be implemented by the EA protocol. All auxiliary dimensions are finite but can be very large.

### 1. The sources and the bound

Let $Y=BC$ denote Bob's desired output. Suppose there are orthogonal sectors $R_x$ of $R$ and $Y_x$ of $Y$ such that the source satisfies
$$
 \rho_{RB}=\bigoplus_x p_x\,\rho_x^{R_x}\otimes\sigma_x^B,\qquad
 \rho_{RY}=\bigoplus_x p_x\,\tau_x^{R_xY_x}. \tag{1}
$$
Use normalized density operators and positive weights. Unused spaces are harmless. As these are marginals of one source, $\operatorname{Tr}_Y\tau_x=\rho_x$. There is **no** commutation hypothesis on the $\sigma_x$, no local flatness requirement on $\tau_x$, and no choice of purification required on Alice's side.

Let $m$ be the forward classical bit budget and $M=2^m$. For the squared fidelities in the question we prove the one-shot comparison
$$
 \frac{(1-\exp(-1))^2\exp(-4)}{4(m+2)^2}\ f_{\rm NS}
 \ \le\ f_{\rm EA}\ \le\ f_{\rm NS}. \tag{2}
$$
Product sources have (1) with sector strings as labels. Substituting $m=\lfloor nr\rfloor$ proves equality of the two exponents at every rate.

This extends the comparison to quantum side information that cannot be read in one common basis. Soga [2] covers product-diagonal marginals, and Cao [2] allows locally flat entangled projectors with classical receiver side information. Both have advantages outside our hypotheses, including overlapping output labels. A source covered here can use two nonorthogonal, distinct pure states on $B$ for $\sigma_0,\sigma_1$ and let $C$ contain a copy of $x$ and a second qubit entangled with $R_x$ in a pure state of unequal Schmidt coefficients. Purify the sector mixture at Alice. The two conditional states of $B$ cannot be simultaneously diagonalized.

We use root fidelity $F(\alpha,\omega)=\|\sqrt\alpha\sqrt\omega\|_1$, also for subnormalized positive matrices. It is increasing in the second argument in positive order, and homogeneous there of degree one half. These follow from $\operatorname{Tr}\sqrt{\sqrt\alpha\,\omega\sqrt\alpha}$. The proof first compares reduced states, then returns the purifying systems to Alice by free backward teleportation.

### 2. A decoder for a family of effects

Suppose the labels $a$ have tests $0\le H_a\le I$ on Bob's quantum input and
$$
 \sum_a H_a\le M I.
$$
Alice knows one label $a$. With shared randomness and $m$ forward bits, Bob can decode with averaged success effect at least
$$
 c H_a,\qquad c=(1-\exp(-1))\exp(-4), \tag{3}
$$
simultaneously for every label and every input state. This is an operator inequality. Alice's choice of message uses only the label and the seed.

Add at most $M$ dummy effects to obtain sum $M I$, by dividing the remainder equally. Pad with zero effects until the number $N$ of labels is at least $2M+1$. Draw $M$ independent lists of $\ell=\lceil N/M\rceil$ iid uniform labels. Alice sends the number of the list containing the first occurrence of her label in concatenation order, using a default on absence. Bob tests the nominated list in order. For entry $b$ the rejection Kraus operator is $I-H_b$ and the acceptance effect is $2H_b-H_b^2\ge H_b$. Stop at the first acceptance.

An occurrence exists with probability at least $1-\exp(-1)$. Condition on the position of the first occurrence. Preceding entries in its list are independent uniform labels other than $a$. If $j$ of them precede it, the product $D$ of their rejection operators in application order has expectation
$$
 \mathbb E D=\left(I-\frac{M I-H_a}{N-1}\right)^j .
$$
Independence suffices for the ordered product identity. This mean commutes with $H_a$ and is at least $\exp(-2)I$, since $j\le (N-1)/M$ and $\log(1-u)\ge-2u$ for $0\le u\le1/2$. The conditional success effect dominates
$$
 \mathbb E D^\dagger H_a D\ \succeq\
 (\mathbb E D)^\dagger H_a(\mathbb E D)\ \succeq\ \exp(-4)H_a .
$$
The first comparison of quadratic expressions follows by expanding the centered square. This proves (3).

### 3. A splitting instrument

We record a version of state splitting with a separate index for each port. Suppose Alice purifies $\rho$ on the reference and $\omega$ on the reference and output obeys
$$
 \omega_R\le\rho,\qquad 0\le\omega\le L\,\rho\otimes\sigma
$$
for a density operator $\sigma$ and positive integer $L$. There is a local instrument on Alice's side using $L$ shared purifications of $\sigma$, with an index $i\in[1,L]$ and a possible failure. If Bob keeps the indexed port, summing over successful branches gives a reduced state at least
$$
 \frac{1-\exp(-1)}2\,\omega . \tag{4}
$$
This statement concerns the subnormalized state, without conditioning the protocol on success.

Use the eigenbases on the supports and matching canonical purifications. Acting on Alice's purifier and one port half with effect
$$
 F=\left[(\rho\otimes\sigma)^{-1/2}\frac\omega L
                   (\rho\otimes\sigma)^{-1/2}\right]^{\mathsf T}
$$
produces $\omega/L$ on the reference and Bob port, by direct purification contraction. Moreover $\bar F=\operatorname{Tr}_E[(I\otimes\sigma)F]\le I/L$, where $E$ is Alice's port half. Let $G=I/L-\bar F$ and use the following Kraus operators at each fresh port:
$$
 K_{\rm accept}=\sqrt{F/2},\qquad
 K_{\rm continue}=I-(F+G\otimes I)/2 .
$$
Complete the instrument by a failure operator. Indeed $A=(F+G\otimes I)/2$ lies in $[0,I]$ and $(I-A)^2+F/2\le I$. Upon an acceptance use that index, and fail if all ports are exhausted.

To lower-bound the contribution of acceptance at index $i$, contract the preceding used pairs back against their initial purifications. This gives a substate of the output because the discarded registers are traced. Each such contraction inserts the scalar $1-1/(2L)$ times the identity on Alice's purifier, by the padding $G$. The contribution is therefore at least
$$
 (1-1/(2L))^{2(i-1)}\omega/(2L).
$$
Summing gives (4) by the geometric series. No commutation between tests on overlapping systems has been assumed.

### 4. Spectral allocation from an arbitrary NS protocol

Take an arbitrary protocol of the stated NS class, with averaged channel $\Lambda$ from Alice's input $U$ and Bob's input $B$ to Alice's output $V$ and Bob's output $Y$. We use forward-message domination [1, Section 6], also used in [2]. There is a channel $\mathcal N:B\to Y$ with
$$
 \operatorname{Tr}_V\Lambda\ \le_{\rm CP}\
 M\,\mathcal N\circ\operatorname{Tr}_U. \tag{5}
$$
In the bit model this follows by replacing all paid bits with independent uniform guesses, padding unused positions. The branches on which all guesses agree with actual bits carry $1/M$ times the original map in CP order. With no forward signalling the averaged Bob marginal factors through the initial Bob marginal. This argument uses the adaptive no-signalling convention of [1], including staggered boxes.

Write $\Pi_x$ for the sector projection on $Y_x$ and $D_x=\mathcal N^*(\Pi_x)$. Then $\sum_xD_x\le I$. In Alice's coordinates we may take the input purification to have a copy of $x$ and, in each sector, separate purifications of $\rho_x$ and $\sigma_x$. This follows by uniqueness up to local isometry of purifications. All changes on occupied supports may be extended to channels. No reference operation is required.

For a fixed $x$, split the spectrum of $D_x$ into
$$
 [0,1/M),\qquad [L/M,2L/M),\quad L=1,2,4,\ldots,M,
$$
intersected with $[0,1]$. The top bin includes the eigenvalue one. For each projection $P$ of this decomposition put $s=\operatorname{Tr}P\sigma_x$, omitting $s=0$. Project the $B$ part of the conditional input purification onto $P$ and normalize. Apply $\Lambda$, retain $R_x,Y$, and compress to $Y_x$ to obtain the subnormalized $\omega_{xP}$. The spectral projection here is an analysis of the protocol, with no requirement on Alice's ability to perform it. We have
$$
 (\omega_{xP})_R\le\rho_x,\qquad
 \omega_{xP}\le M\rho_x\otimes
       \Pi_x\mathcal N(P\sigma_xP/s)\Pi_x \tag{6}
$$
by trace preservation and (5), using the initial product within the sector.

Let $A_{\rm NS}$ be the square root of the actual fidelity of this protocol. Then
$$
 A_{\rm NS}\le\sum_x p_x\sum_P\sqrt{s}\,F(\tau_x,\omega_{xP}).
 \tag{7}
$$
Indeed the target purification can be written as a sum of its sector purifications with weights $\sqrt{p_x}$. In a Stinespring representation contract the output with the target bra, taking the norm in the environment. Orthogonality on the untouched reference pairs only matching sectors. In each sector expand the input ket by the projections $P$ and apply the triangle inequality. Each normalized term is bounded by reduced root fidelity by purification overlap, since the target is supported in $Y_x$.

For each $x$ keep a bin maximizing $\sqrt{s}F(\tau_x,\omega_{xP})$. Write $\omega=\omega_{xP}$ for this choice. There are at most $m+2$ bins. We construct one EA protocol attaining a reduced output on the matching sector at least
$$
 p_x\frac{c(1-\exp(-1))}{4}\,s\,\omega . \tag{8}
$$

### 5. Combining the two instruments coherently

For a bin with lower edge $L/M$, assign labels $(x,i)$ for $1\le i\le L$, all with test $H_{x,i}=P$ on $B$. Their sum $LP\le M D_x$. The trace of the compressed channel output in (6) is at most $2L/M$. Hence $\omega/2\le L\rho_x\otimes\sigma$ with $\sigma$ the normalized compressed output (a zero output yields a vacuous bound). Apply Section 3 to $\omega/2$ and $L$ shared ports for this sector. Send the index together with its sector label through Section 2. The initial state of Bob's side information conditioned on the sector is $\sigma_x$, independent of the splitting instrument and its reference. Every genuine index therefore has conditional correct decoding probability at least $cs$. On correct decoding Bob retains the correct port. Combining with (4) yields (8).

For the low bin use just one label with test $H=M P D_xP\le I$. Its cost is again bounded by $M D_x$. Write $\theta=\operatorname{Tr}H\sigma_x$. If $\theta>0$, (6) gives $\omega\le(\theta/s)\rho_x\otimes\sigma$ with the same normalization convention. On correct decoding Bob prepares $\sigma$ locally. This contributes at least $p_x c\theta\,\rho_x\otimes\sigma$, which implies (8). If $\theta=0$ the desired contribution vanishes.

All chosen labels together cost at most $M I$, so the **same** decoder works for the whole protocol. All needed ports may be preshared independently of the source, including unused ones. Use a default label on any failure. To see the operator lower bound after discarding unwanted outcomes, keep orthogonal decision records, including Alice's sector and index, the seed, and Bob's decoded label. Tracing them gives a sum of positive contributions. Bob's correct decisions act only on his original side information until he selects the port or prepares the indicated state. The accepted port and its reference are independent of this decoding conditional on the sector and Alice's index. Thus the success contributions used above are valid reduced substates.

Finally the physical implementation must preserve the global target purification. Purify all local operations, recording every decision coherently. Use a shared coherent copy of the finite seed. The forward list number can be copied coherently from Alice to Bob with exactly $m$ forward bits and a maximally entangled pair of dimension $M$ [3]. Explicitly, for number $j$ Alice subtracts $j$ from her uniform entangled half modulo $M$, measures that half and sends the result $k$. Bob subtracts $k$ from his half to obtain $j$. The measured result is uniform and independent of the coherently controlled input, with identical corrected maps in all branches. Bob returns every purifying register except $Y$ to Alice by teleportation with free classical feedback. The reduced $RY$ state is exactly the one evaluated above, since the records are orthogonal. Alice now holds a purification and may align it with the desired purification by Uhlmann's theorem, padding and discarding local auxiliary registers. This is a deterministic protocol with no postselection.

Summing (8) on orthogonal sectors, monotonicity of root fidelity gives
$$
 \sqrt{f_{\rm EA}}\ \ge\ \sqrt{c(1-\exp(-1))/4}\,
 \sum_x p_x\max_P \sqrt{s}\,F(\tau_x,\omega_{xP})
 \ \ge\ \frac{\sqrt{c(1-\exp(-1))/4}}{m+2}\,A_{\rm NS}.
$$
Take the supremum and square to obtain (2). The argument uses orthogonal receiver target sectors to charge the tests to one POVM, and the initial product in each reference sector for both (6) and the independence in decoding. The fully general source is not covered.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091593/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778)

[1] [Problem proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778). George, Berta and Tomamichel, [Rényi quantum conditional mutual information](https://arxiv.org/abs/2612.34883v1), Section 6 for forward-message domination and Appendix A for the splitting comparison.

[2] Soga, [#16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) and [coherent list proof](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593/half.md). Cao, [#16333](https://github.com/OpenRSI-Foundation/physics-commons/issues/16333) and [fixed projector proof](https://github.com/gitchw/physics-commons-contributions/blob/b971bba60af18e4753e4c0909371937c894dc6cc/pc91593/proof.md).

[3] Harrow, [Coherent Communication of Classical Messages](https://arxiv.org/abs/quant-ph/0307091). For the classical compression problem with quantum side information see Cheng, Hanson, Datta and Hsieh, [Non-Asymptotic Classical Data Compression with Quantum Side Information](https://arxiv.org/abs/1803.07505).

## Prior work on this problem

[Soga #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) treats product-diagonal marginals and [Cao #16333](https://github.com/OpenRSI-Foundation/physics-commons/issues/16333) treats locally flat projector sectors with classical receiver side information. The present proof allows noncommuting receiver states and arbitrary, possibly nonflat, target blocks with matching orthogonal sector labels. It does not subsume their general overlapping-label cases or sharpen their constants.
