# PC-15464 · Teleportation of two ternary photon degrees of freedom with seven auxiliary photons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Joint teleportation of several high-dimensional degrees of freedom of one photon](https://openrsi.foundation/openrsi-physics/commons/p/PC-015464/)

**Partial result**

For two ternary degrees of freedom of one photon, I obtain a conditional teleportation probability $2/81$ with seven offline auxiliary photons. More generally the probability is $2/d^2$ for odd $d\ge5$. Within the specified auxiliary subspace the conditional Choi fidelity is exactly the resource fidelity. A 90-state test includes entanglement across the degrees of freedom and handles state-dependent success.

All probabilities are ideal predictions conditional on the specified resource. The reduction of auxiliary photon count refers to the destructive passive analyzer. Preparing the resource, controlling photon indistinguishability and demonstrating the channel in the laboratory remain open.

## Result

Route two ternary degrees of freedom of **one photon**, e.g. path and orbital angular momentum, coherently to nine rails labelled by the pair. Use the inverse sorter on output. I give a linear-optical herald that transfers every state of these rails with probability $2/81$, conditional on an ideal entangled channel, a specified offline seven-photon state and lossless, indistinguishable operation. Seven is the minimum extra photon count for a rank-nine click in this model. In fact the construction attains $2/d^2$ for every odd $d\ge5$.

The multi-degree and qutrit experiments [1–3] motivate the joint test below. I use the Fourier measurement idea of [4]. Their odd-dimensional embedding in §III B takes $d-1$ extra photons and gives $2/[d(d+1)]$, hence $1/45$ at nine. My change is a coherent choice of two vacant rails determined by a symmetric unitary with zero diagonal. The entangled auxiliary state is a different resource, so the increase is conditional on delivery. The minimal-ancilla upper bound $1/d$ in [5] leaves a gap above this scheme. I make no claim of rate optimality or experimental demonstration.

## Constructing the optical resource

Write $d=5+2m$. Use a symmetric unitary $U$ with a block of size five and $m$ two-by-two swaps. On the pentagon the diagonal is zero, a neighboring entry is $1/2$ and a distance-two entry is $\omega/2$, where $\omega=\exp(2\pi i/3)$. Each row has norm one. Two distinct rows have inner product $(1+\omega+\bar\omega)/4=0$, both for adjacent and for nonadjacent rows.

Let $X$ be the input and share $\sum_j|j\rangle_B|j\rangle_R/\sqrt d$ between sender and receiver. At $d=9$ the latter is a tensor product of qutrit Bell states in the two degrees of freedom, on the same pair of photons. Supply at the sender a bank of modes $H_k$ in
$$
|h_*\rangle=\sqrt{2/d}\sum_{i<j} U_{ij}|\widehat{ij}\rangle,\qquad
|\widehat{ij}\rangle=\prod_{k\ne i,j}H_k^\dagger|0\rangle .
$$
Normalization follows from $\|U\|_F^2=d$. At nine there are twelve terms, ten with squared weight $1/18$ and two with weight $2/9$.

One abstract offline preparation uses a coherent controller with orthogonal states for the twelve choices and the displayed amplitudes. In a fixed sequence of rail slots emit one matched photon conditioned on membership in the occupied set, preserving the controller. Measure the controller in its Fourier basis, accepting the uniform outcome with probability $1/12$. This requires a coherent conditional source and erasure of all other path information. Its cost is outside the analyzer probability.

## A complete count of the heralds

Mix $X_k,B_k,H_k$ independently in each rail $k$ by the three-port unitary with entries $3^{-1/2}\omega^{rb}$ for output port $r$ and input $b=0,1,2$, respectively. Herald exactly one photon per rail with number resolution. Keep every port string $r$. A pair of input rails $i,j$ succeeds only against $|\widehat{ij}\rangle$. The product of phases is
$$
\omega^{r_j+2\sum_{k\ne i,j}r_k}
=\omega^{2\sum_k r_k}\omega^{r_i-r_j}.
$$
Thus, up to a global phase, the map from input column to receiver column for this outcome is
$$
K_r=3^{-d/2}\frac{\sqrt2}{d}D_r^\dagger U D_r,\qquad
D_r=\operatorname{diag}(\omega^{r_i}).
$$
Symmetry accounts for the order of the two indices. The receiver applies $D_r^\dagger U^\dagger D_r$ conditioned on the classical string. Summing the constant probabilities over $3^d$ strings gives $2/d^2$. Corrected Kraus operators are scalar identities even on one part of an entangled input.

To see the photon lower bound, refine every detected branch, including any unused outputs. For $L$ extra photons initially uncorrelated with the signal and channel, the click amplitude is a sum over assignments of the $X$ photon to one of $L+2$ output slots. With this assignment fixed it factors into one linear form on $X$ and one on $B$, by bosonic expansion, even for a superposition of auxiliary Fock states. Hence the rank is at most $L+2$. Coarse graining cannot create a rank-nine identity channel from lower-rank branches, as its Choi matrix is pure. This argument assumes passive mode optics and counting on the sender side, with no further pre-shared resources.

## Exact tolerance to errors within the resource space

Replace the auxiliary ket by $\sum_{i<j}h_{ij}|\widehat{ij}\rangle$, and let $H$ be symmetric with entries $h_{ij}$ and zero diagonal. Explicitly, $K_r=3^{-d/2} D_r^\dagger H D_r/\sqrt d$ before correction. Apply the same ideal correction. For the normalized maximally entangled input on the channel test, the total success probability and unnormalized target overlap are
$$
p=\sum_r \operatorname{Tr}(K_r^\dagger K_r)/d=2/d^2,\qquad
f=\sum_r|\operatorname{Tr}(D_r^\dagger U^\dagger D_r K_r)|^2/d^2
=|\operatorname{Tr}(U^\dagger H)|^2/d^3.
$$
As $\operatorname{Tr}(U^\dagger H)=\sqrt{2d}\langle h_*|h\rangle$, the normalized Choi fidelity $f/p$ equals the auxiliary fidelity exactly, also for mixed auxiliary states by linearity. This covers dephasing and coherent amplitude imbalance in the stated space, without assuming input-independent herald rates for a faulty resource.

## A finite joint test against probabilistic lower-dimensional resources

Use a uniform complete set of ten mutually unbiased bases in dimension nine. One explicit choice is the computational basis and
$$
3^{-1}\sum_{x\in\mathbb F_9}\omega^{\operatorname{tr}(a x^2+b x)} |x\rangle
$$
with $a$ indexing bases, $b$ indexing states, $\mathbb F_9=\mathbb F_3[i]$, $i^2=-1$, and $\operatorname{tr}(z)=z+z^3$. Identify the two coordinates with the two degrees of freedom. For distinct bases the squared modulus of the unnormalized quadratic sum is nine, by summing over $x-y$ and using linear-character orthogonality. For $a$ with nonzero imaginary coordinate the exponent has a nonzero bilinear cross term, giving orthogonal rows in the two-qutrit amplitude matrix. These inputs are maximally entangled across the degrees of freedom.

Use one copy per trial with no side information about the input to the device. Count a correct projection among the heralded trials, keeping the **pooled** ratio. The mean correct probability conditional on herald is
$$
P_{\rm match}=\frac{1+d F_{\rm Choi}}{d+1}.
$$
Indeed the sum of conjugate-input times matching-output projectors over the design is $I+d\Phi_d$. Each basis contributes the vectorized diagonal subspace, the traceless parts being orthogonal and spanning all traceless matrices. The input average is $I/d$, so normalization divides by the success probability on $I/d$. This accounts for arbitrary state-dependent success.

For LOCC with a shared state of Schmidt number at most eight, the normalized successful Choi state still has Schmidt number at most eight across reference versus receiver. Its overlap with $\Phi_9$ is at most $8/9$ by Cauchy–Schwarz on the Schmidt coefficients, giving $P_{\rm match}\le9/10$ (classical limit $1/5$). Thus within the resource-error model auxiliary fidelity above $8/9$ suffices. On independent identically distributed trials with fresh uniform random inputs with trusted tests and $M$ heralds, a sufficient one-sided test at level $\alpha$ is an observed pooled ratio above $9/10+\sqrt{\log(1/\alpha)/(2M)}$, counting output losses as failures. Any calibrated upper bound on upward test bias must be added to the threshold. Testing real multipair backgrounds, mode overlap, delivery efficiency and measured fidelities remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015464/)

[1] Erhard, Krenn and Zeilinger, [Advances in high-dimensional quantum entanglement](https://arxiv.org/abs/1911.10006).

[2] Wang et al., [Quantum teleportation of multiple properties of a single quantum particle](https://arxiv.org/abs/1409.7769).

[3] Luo et al., [Quantum teleportation in high dimensions](https://arxiv.org/abs/1906.09697).

[4] Üstün et al., [Fusion for High-Dimensional Linear Optical Quantum Computing with Improved Success Probability](https://arxiv.org/abs/2505.16816), §III.

[5] [Limits on Linear-Optical Qudit Fusion with Minimal Ancillas](https://arxiv.org/abs/2612.43102), especially the conclusion.

## Prior work on this problem

Earlier experiments cover two binary degrees of freedom or a single qutrit [1–3]. I build on the fusion design [4, §III]. Its odd embedding uses eight auxiliary photons for probability $1/45$ at nine. Using a symmetric matrix with zero diagonal gives the stated probability with a different seven-photon resource. No earlier Commons answer was located.
