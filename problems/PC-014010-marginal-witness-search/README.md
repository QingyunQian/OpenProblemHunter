# PC-14010 | Preparing compatible marginals is equivalent to quantum witness search, already for pairs

Let $P_q$ denote the preparation task exactly as asked, including the two tolerances $\epsilon/2,\epsilon$, all subsets of size $q$, and mixed outputs. Use the following explicit witness-search task $W$ to avoid convention-dependent success parameters.

* Input a uniform-description polynomial-size quantum verification circuit $V$ with clean auxiliary qubits, a threshold $a\in[0,1]$, and inverse-polynomial $\eta>0$. Promise that some witness is accepted with probability at least $a$.
* Output a state accepted with probability at least $a-\eta$. The guarantee is on the output density operator including all internal randomness.

**Theorem.** For each fixed $q\ge2$, $P_q$ has a uniform quantum polynomial-time algorithm if and only if $W$ does. Each direction uses one call to the other preparation task, with polynomial classical instance construction and efficient quantum postprocessing. In particular an affirmative answer at **any** fixed locality implies one at **every** fixed locality, and implies $\mathrm{QMA}=\mathrm{BQP}$ by running the original verifier on the recovered witness with a gap left for decision. The latter implication uses the usual bounded running time on all inputs (or a polynomial clock) and verifier soundness on arbitrary outputs on no instances.

This classifies the search difficulty. It leaves the unconditional existence or impossibility of the algorithm open. The difficult direction requires extracting a witness from **any** compatible mixed extension. Testing a decision promise about consistency alone would not do this.

## From witness preparation to marginal preparation

Assume $0<\epsilon\le1$, since larger errors are trivial. For each subset include a finite $\epsilon/32$ operator-norm net of effects $0\le E\le I$ on its $q$ qubits. The total number $M$ of subset-effect pairs is polynomial for fixed $q$. For example round Hermitian entries on a sufficiently fine grid in constant dimension and clip eigenvalues to $[0,1]$. Clipping changes a rounded matrix by at most its rounding error from an effect. For each pair let $p=\operatorname{Tr}(E\rho_S)$.

A verifier chooses a uniform pair and measures that same effect on each of $r$ blocks of $n$ qubits, accepting if the frequency differs from $p$ by at most $3\epsilon/4$. Write $\beta=\epsilon/(64M)$. On independent copies of the promised state its acceptance is at least $1-\beta$ for $r=O(\epsilon^{-2}\log(1/\beta))$ by the bounded Bernoulli tail estimate. Approximate the entire test with uniform acceptance error at most $\beta$, using standard gate synthesis and sufficiently many bits for $p$ (the frequency grid permits precomputation of the accepted integers with a small slack in the thresholds). More precisely one can use a rational approximation to $p$ within $\epsilon/64$ **as the center** of the ideal test, giving an honest margin at least $15\epsilon/64$. Use this convention below.

Invoke $W$ with threshold $1-2\beta$ and error $\beta$. The ideal average rejection is at most $4\beta$, hence at most $4M\beta$ for each pair. Output a uniform random block. Even for entangled blocks its tested expectation is exactly the expected frequency by linearity. It differs from $p$ by at most $3\epsilon/4+\epsilon/64+4M\beta$. Passing to any effect costs at most $2\epsilon/32$ by the trace-norm bound of two for a state difference. The sum is strictly below $\epsilon$, giving the simultaneous trace-distance guarantee by the effect characterization. The slack also absorbs arbitrarily small errors in uniform selection.

## From marginal preparation to witness preparation

We give the steps because retaining locality two while obtaining a usable global witness matters here. We use the encoded simulation of [Broadbent and Grilo, Figure 4 and Lemma 4.8](https://arxiv.org/pdf/1911.07782) and the controlled-phase padding of [Kempe, Kitaev and Regev, pp. 9–10](https://arxiv.org/pdf/quant-ph/0406180). See also the [ITCS 2026 two-local history and extraction lemmas 4.3–4.4](https://drops.dagstuhl.de/storage/00lipics/lipics-vol362-itcs2026/html/LIPIcs.ITCS.2026.83/LIPIcs.ITCS.2026.83.html) and [work on obtaining partial assignments](https://arxiv.org/pdf/2408.03986). We detail a direct stability argument using only pairs of marginals.

### Amplification and simulation of the target table

Take $a>\eta$, the other case being trivial. Run $V$ on $r$ blocks with independent clean workspaces and accept if the fraction accepting is at least $a-\eta/3$. The test can be coherent with a final output qubit. With $r$ polynomially large in input size and $1/\eta$, product witnesses give exponentially small rejection. Crucially, **any** joint input passing with probability $1-\xi$ gives a uniform random block accepted by $V$ with probability at least $(a-\eta/3)(1-\xi)$, by taking the mean number of passes. This amplification also defines a QMA verifier for the gapped maximum-acceptance decision promise with yes threshold $a$ and no threshold $a-2\eta/3$. For soundness the effect for the threshold test is diagonal in a product eigenbasis of the single-block acceptance effect. Each diagonal probability is a Bernoulli tail with individual means at most the no threshold.

Apply the cited encoded verifier to this amplified circuit with a sufficiently large constant simulation parameter, for instance $s=4q+10$. We use two explicit properties of that construction.

1. On yes inputs there is one encoded, randomly padded witness with negligible rejection for which every requested constant-size computational snapshot can be simulated classically to negligible trace error (Lemma 4.8, size up to $3s+2$). The same honest witness works for all the calls.
2. The initial code checks reject outside the code space. On that space the logical circuit unpads the witness and executes the amplified test. Thus from a witness accepted with probability $1-\xi$ one can check and decode, undo the controlled pad and discard the keys, obtaining an input to the amplified test with acceptance at least $1-\xi$. On a failed code check return any fallback state. This argument applies by linearity even to correlated keys and mixed states. If rejection flags are kept separately, use the final decoded output and all the check bits, requiring all tests to pass.

Work in the elementary gate set of that construction. Its constant-size gates compile to one-qubit gates and CZ, with CNOT by Hadamard conjugation and controlled phase by single-qubit phases and CNOTs. Surround every CZ on $i,j$ by $Z_i,Z_j$ immediately before and $Z_i,Z_j$ immediately after, which preserves the circuit. Denote the resulting gates by $U_1,\ldots,U_T$. Each refined snapshot uses only the previous original snapshot on the queried qubits plus the support of one original gate. This costs at most two further qubits.

Use the coherent history with unary clock $|t\rangle=|1^t0^{T-t}\rangle$, for $0\le t\le T$, with uniform amplitudes. For mixed input this is the image under the history isometry. Any reduced matrix on $q$ sites is efficiently computable up to negligible error for the honest history. Indeed tracing out clock bits kills the $(t,t')$ block unless every differing bit is kept, so $|t-t'|\le q$. The computational block is the earlier snapshot multiplied on one side by the intervening gates or their adjoints. Its reduction needs only the retained work sites and the at most $2q$ sites of these gates. Including the refinement cost still fits the simulator. Sum polynomially many blocks and divide by $T+1$.

Let $N$ be the total post-compilation history size, padded with clean qubits if necessary to dominate the input length and $1/\eta$. Use $\epsilon=N^{-48}$. Supply density matrices with rational polynomial-bit entries. One may mix each simulated matrix with an $\epsilon/16$ fraction of the maximally mixed state and round Hermitian entries with the final diagonal fixed by the trace and total operator-norm rounding error less than $\epsilon/(64\cdot 2^q)$. This ensures positivity and changes each marginal within the $\epsilon/2$ promise including the negligible simulation error. All precisions are inverse polynomial or better. As usual finitely many small sizes can be handled by fixed-size search, or padded into the asymptotic regime. On a promised input any valid output of $P_q$ now agrees with every **two-site** honest history marginal within $2\epsilon$ by contraction.

### Why two sites suffice

Purify the returned state, allowing all subsequent vector coefficients an untouched reference factor. The probability that a clock contains an adjacent $01$ is $O(T\epsilon)$ by the pair data. Project onto legal strings and normalize for the analysis only. This changes the state in trace distance by $O(\sqrt{T\epsilon})$. Write the resulting purification as $\sum_t |t\rangle v_t$. Every norm-one observable on at most two sites now has expectation error at most

$$
 \Delta=C\sqrt{N\epsilon}
$$

relative to the honest history, with a universal constant $C$. This also bounds complex matrix elements extracted by norm-one partial isometries. We use the following identities on legal strings.

* The diagonal weight at $t$ is the difference of the clock bit indicators at $t,t+1$, with boundary indicators $1,0$. Therefore $\langle v_t,Bv_t\rangle$ is known to $O(\Delta)$ for any one-site contraction $B$, including identity.
* Raising clock bit $t$ alone accesses $\langle v_t,Bv_{t-1}\rangle$ with such a $B$. Raising two consecutive bits accesses $\langle v_t,v_{t-2}\rangle$. Only the indicated pair of legal strings contributes in each case.

For each single-qubit gate the expansion of $\|v_t-U_tv_{t-1}\|^2$ uses only these data and is zero in the honest history. Thus the vector error is $O(\sqrt\Delta)$.

For CZ at $t$ set

$$
 M=I+Z_i+Z_j,\qquad |M|=(3I+Z_i+Z_j+Z_iZ_j)/2 .
$$

The eigenvalues of $M$ are $3,1,1,-1$, hence its sign is CZ. Write $u=v_{t-1}$ and $v=v_t$. The positive quantity

$$
 \big\||M|^{1/2}(v-\mathrm{CZ}\,u)\big\|^2
 =\langle u,|M|u\rangle+\langle v,|M|v\rangle
       -2\operatorname{Re}\langle v,Mu\rangle
$$

is controlled by the listed data except for the two diagonal $Z_iZ_j$ terms. The surrounding one-qubit gates give $v_{t-3}=Z_i Z_j u+O(\sqrt\Delta)$ and $v_{t+2}=Z_i Z_j v+O(\sqrt\Delta)$ in vector norm. Thus those terms can be replaced by the real parts of $\langle u,v_{t-3}\rangle$ and $\langle v_{t+2},v\rangle$ at that cost. The substitutions are exact for the honest history. Comparison bounds the displayed square by $O(\sqrt\Delta)$. Since $|M|\ge I$, the vector error for CZ is $O(\Delta^{1/4})$.

### Deterministic output conversion

Project $v_0$ onto clean auxiliary input to obtain $v'_0$. Measuring each auxiliary excitation together with clock bit one equal to zero shows $\|v_0-v'_0\|^2=O(N\Delta)$ by the union bound. By telescoping unitary propagation, the legal purification is within

$$
 O\left(N^{3/2}\Delta^{1/4}+N\sqrt\Delta\right)
$$

in norm of $\sum_t |t\rangle U_t\cdots U_1 v'_0$. This bound includes accumulation over the clock amplitudes. Normalizing the latter costs at most the same error again. Including the illegal part, the actual output is within trace distance $\zeta=O(N^{-35/8})$ of an exact clean-input history, using the chosen precision.

Each final reject flag together with last clock bit one has honest probability negligible and actual probability at most $2\epsilon$ plus negligible. For the nearby exact history its probability is at most that plus $\zeta$. Multiplication by $T+1$ retrieves the final-time probability, and summing at most $N$ flags gives rejection $O(N^2(\epsilon+\zeta))$ plus negligible, which is $o(\eta)$.

On the returned state measure the clock, undo the indicated circuit prefix and discard the auxiliaries, with any fallback for illegal clocks. This channel exactly recovers the input of a true history and adds at most $\zeta$ in trace distance on the actual one. Apply the code and pad decoder and return a uniform random block as above. The resulting acceptance is at least $(a-\eta/3)(1-o(\eta))-\zeta\ge a-\eta$ for sufficiently large sizes. Small gate synthesis and sampling errors fit in the remaining slack. No postselection, purity promise or ability to ask for another extension is required.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
