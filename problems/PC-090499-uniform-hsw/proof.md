# PC-90499 · Uniform decoding by balanced inner labels and polynomial evaluations

**Theorem.** Under the fixed-instance data and compilation promises in [PC-90499](https://github.com/OpenRSI-Foundation/physics-commons/issues/3523), the answer is yes. Both the exact global typical-projector PGM and a polynomial-cost decoder have average error $o(n^{-2})$ on the same deterministically constructed family. The compulsory access circuits can be supplied separately. The polynomial degree can depend very badly on the fixed instance and rate gap.

The metric in the question is essential. For a true message $m$, insert the point mass at $m$ between the two outcome laws in total variation. The triangle inequality costs at most the sum of their error probabilities, including outcome zero. This observation already appears in the proposal. The main difficulty is to make the **specified global PGM** work. Independent short codes alone can leave a competitor differing in just one block, while the global conditional window tolerates a linear change in surprise. We use an outer polynomial code, and balance the inner interference for every nonzero additive difference. Averaging over the true message then gives a useful error exponent even for low-weight differences.

## 1. Parameters

Write $s=S(\bar\rho)$, $u=H_c$, $\chi=s-u$, with all information quantities in bits. Choose rational constants

$$
R+4\delta<c<c_1<c_2<\chi,\qquad
r=\frac{2Rc}{R+c},\qquad \alpha=\frac Rr=\frac{R+c}{2c}.
$$

Thus $R<r<c$ and

$$
c(1-\alpha)=(c-r)\alpha=(c-R)/2.
$$

Take $\eta>0$ small enough that

$$
3\eta<\chi-c_2,\qquad 4\eta<c-r,\qquad 4\eta<\delta.
$$

Choose rational $a$ with $u-2\eta<a<u-\eta$. Negative $a$ is allowed. Let $b=C\lceil\log_2(n+1)\rceil$ for a sufficiently large fixed integer $C$ divisible by the fixed denominators needed below, including those of $a,r,c_1$. Set

$$
L=\lfloor n/b\rfloor,\quad K=\lfloor\alpha L\rfloor,\quad q=2^{rb},\quad M_n=q^K.
$$

Take $C$ large enough for $q\ge L$. Use $L$ distinct evaluation points in $\mathbb F_q$ and all polynomials of degree less than $K$, with the coefficient vector as message. Each evaluated symbol is replaced by a length-$b$ word. Pad the remaining fewer than $b$ letters by one fixed input of positive probability. Then $\log_2 M_n/n\to R$. All estimates are for sufficiently large $n$. A trivial one-message family with the required access circuits suffices for the finite initial segment.

## 2. Smooth only the transmitted state

Write $\rho_x$ also for the product output of an inner word $x$. Ignore zero-probability letters. Use one fixed rational input type $v$ on the remaining alphabet, with $C$ divisible by its denominator. Choose $v$ close enough to $p$ that $D(v\|p)<\eta$ and both

$$
\sum_z v_z S(\rho_z),\qquad
\sum_z v_z\operatorname{Tr}[\rho_z(-\log_2\bar\rho)]
$$

differ from $u,s$ respectively by less than $\eta/4$. The second log acts on the support. Each used state is supported there by positivity. These choices use continuity and strict slack. Let $\mathcal X_b$ be the type class and $U$ its uniform law.

For analysis and the small decoder use auxiliary local projectors $Q_x$ in the eigenbasis of $\rho_x$ and $B$ in that of $\bar\rho^{\otimes b}$. For each, exclude zeros, include all positive eigenstrings within $\eta/2$ in per-letter surprise of the corresponding center $u,s$, and include none outside $\eta$. These sandwich conditions can be enforced with fixed rational approximations to the positive-letter log values and centers, e.g. each within $\eta/16$, and cutoff $3\eta/4$. These local tests need no exact real comparison. They do not change any projector in the question.

For every $x$ of the chosen type, both rejection probabilities under $\rho_x$ are at most $O(2^{-\kappa b})$ for a common $\kappa>0$. In the corresponding product basis the surprises are independent, bounded variables with the means just controlled. Apply Hoeffding's inequality, treating a constant variable directly. Define

$$
\sigma_x=B Q_x\rho_x Q_x B,\qquad
W(x,y)=2^{ab}\operatorname{Tr}(\sigma_x\rho_y).
$$

For some $\kappa'>0$, uniformly in the type,

$$
\|\sigma_x-\rho_x\|_1=O(2^{-\kappa' b}),\qquad
0\le \sigma_x\le 2^{-ab}I,\qquad 0\le W(x,y)\le 1.
$$

Indeed $Q_x$ commutes with $\rho_x$, and the further compression costs at most twice the square root of the rejection probability for $B$ on $\rho_x$, by trace-norm contraction and gentle measurement. The eigenvalue cap before compression is $2^{-b(u-\eta)}$. The cap also holds after compression, even without commutation. Bounding **all** entries by one, including the diagonal, will let us discard selected factors.

For fixed $x$ we have

$$
\mathbb E_{y\sim U} W(x,y)
\le (b+1)^{|\mathcal X|}2^{b(D(v\|p)+a-s+\eta)}
\le 2^{-c_2 b}
$$

eventually, where $|\mathcal X|$ denotes the letter alphabet size. Indeed $U$ is the i.i.d. law conditioned on the type, whose probability is at least $(b+1)^{-|\mathcal X|}2^{-bD(v\|p)}$ by the type class bound. The unconditional average output is $\bar\rho^{\otimes b}$, bounded on $B$ by $2^{-b(s-\eta)}I$. Also

$$
\operatorname{Tr}(\sigma_x Q_y)\le 2^{b(u+\eta-a)} W(x,y).
\tag{1}
$$

Here the projector uses the eigenbasis of the competing state. No smoothing of the competing state was used in $W$.


## 3. A deterministic inner list with balanced additive differences

We will label $q$ words $x_z$ by $z\in\mathbb F_q$ so that, writing $W_{z,w}=W(x_z,x_w)$,

$$
\max_z\sum_{w\ne z}W_{z,w}\le 8q2^{-c_1 b},
\qquad
\max_{g\ne0}\frac1q\sum_z W_{z,z+g}\le 2^{-cb}.
\tag{2}
$$

**Selecting words.** Enumerate $\mathcal X_b$ and compute rational entrywise upper bounds $V(x,y)$ on $W(x,y)$ with additive excess at most $2^{-c_2 b}$ (round a sufficiently accurate estimate upwards with an error allowance). By the preceding bound the average is at most $\mu=2^{-c_1 b}$ for large $b$. Start with $2q$ i.i.d. type words in the averaging argument. The expected sum of $V$ over ordered pairs of distinct indices is at most $4q^2\mu$. Fix one word at a time to minimize the conditional expectation, with deterministic tie breaking. Only pair tables, row and column averages, and the grand average are needed. Delete indices with outgoing sums above $8q\mu$. At least $q$ remain. Keep exactly $q$, retaining total at most $4q^2\mu$. In fact the retained words must be distinct for large $b$. For a repeated word, (1) and near-unit acceptance on itself require $W(x,x)\ge(1-o(1))2^{-b(u+\eta-a)}$, larger than $8q\mu$.

**Balancing.** Temporarily assign the survivors by a uniformly random bijection $\pi$ from the field. For $g\ne0$ put

$$
A_g=\sum_z V(\pi(z),\pi(z+g)).
$$

Here $V$ is indexed by the survivors. Since the characteristic is two, this sums the weights $w_{ij}=V_{ij}+V_{ji}$ of a uniform perfect matching of the survivors. The maximum edge weight is at most $16q\mu$ and the sum over all edges at most $4q^2\mu$. For any fixed integer $h\ge1$,

$$
\mathbb E A_g^h\le C_h(q\mu)^h.
$$

To see this, expand the power into ordered edge tuples. A tuple using $j$ distinct edges has zero probability if they conflict. Otherwise its probability is $1/[(q-1)(q-3)\cdots(q-2j+1)]=O_h(q^{-j})$. The sum of products at that multiplicity is bounded by a constant depending only on $h$ times $(16q\mu)^{h-j}(4q^2\mu)^j$, by keeping one factor per distinct edge. This proves the estimate.

Fix $h>r/(c_1-c)$ and minimize the conditional expectation of $\sum_{g\ne0} A_g^h$ one label at a time. The resulting maximum $A_g/q$ is at most $(C_h q)^{1/h}\mu\le 2^{-cb}$ eventually. This proves (2). Each conditional expectation can be evaluated exactly by expanding in ordered $h$-tuples of field positions for each $g$ and enumerating the remaining injective assignments to the at most $2h$ involved positions, with uniform weights. No enumeration of full bijections is needed. The first bound in (2) is unchanged.

All of this is deterministic polynomial time. The type class, $q$, and all matrix dimensions are $\exp(O(b))$ with $b=O(\log n)$. The spectral data promise permits the matrix computations to the required inverse-polynomial accuracy. More explicitly, form the basis products and diagonal masks from the fixed local data and rational tests. Each entry of $W$ is a sum of $\exp(O(b))$ bounded products of $O(b)$ single-letter entries with a factor $2^{ab}$. Polynomial bit precision is ample, with a known rounding allowance obtained by telescoping each product. Use a common dyadic grid for $V$. The averages and moment sums have polynomial bit cost, since $h$ is fixed and completion denominators for each prefix are falling factorials of order at most $2h$. The random choices above are used only to compute averages.

## 4. Why the original global PGM works

For message polynomial $f$ write $\sigma_f$ for the product of the selected $\sigma_{x_{f(i)}}$ over the evaluation points $i$, tensored with the actual padding output. Write $\rho_f$ for the actual complete output. Then

$$
\|\sigma_f-\rho_f\|_1\le e_n=O(L2^{-\kappa' b}),\qquad P\sigma_f P=\sigma_f.
$$

Indeed the block $B$ ranges together with the padding support lie in the global window. Their surprise discrepancy is at most $Lb\eta+O(b)<n\delta$, since the positive single-letter surprises are bounded. Similarly the product of the $Q_{x_{f(i)}}$ with the padding support is inside the exact $P_f$. Therefore $\operatorname{Tr}\sigma_f(I-\Gamma_f)=O(e_n)$, decreasing $\kappa'$ if needed. This uses $P\sigma_fP=\sigma_f$ and the union bound for $Q$ failures on the actual product output.

For every competitor $f'$ the exact global conditional projector satisfies $P_{f'}\le 2^{n(u+\delta)}\rho_{f'}$, including equality at the window endpoints. Consequently

$$
\operatorname{Tr}\sigma_f\Gamma_{f'}
\le 2^{n(u+\delta)-abL}\prod_i W_{f(i),f'(i)}.
\tag{3}
$$

The padding purity factor is at most one. The use of the **same** smoothed transmitted state in every term is important. Trace error is paid once against the final decision effect, never multiplied by the number of competitors.

Put $f'=f+d$ for a nonzero difference polynomial $d$ and let $t$ be the number of its nonzero evaluations. Then $t\ge L-K+1$. On any $\min(t,K)$ selected such positions, the values of uniform $f$ are independent uniform field elements, by polynomial interpolation. Discard the other factors using $W\le1$ and apply (2) to get

$$
\mathbb E_f\prod_i W_{f(i),f(i)+d(i)}
\le 2^{-cb\min(t,K)}.
$$

There are at most $\binom Lt q^{K-L+t}$ such differences. Choose their support and impose $L-t$ independent homogeneous evaluation constraints. Thus the sum of the averaged products over all nonzero differences is at most

$$
\sum_{t=L-K+1}^L\binom Lt
2^{-b[c\min(t,K)-r(K-L+t)]}
\le 2^{L-b\min\{c(L-K),(c-r)K\}}.
$$

For $t\le K$ the exponent in brackets is $c(L-K)+(c-r)(t-L+K)$, and for $t\ge K$ it is at least $(c-r)K$. After (3), the exponent in bits per channel use for the **decay** of total average interference is at least

$$
(c-R)/2-(u-a)-\delta-o(1)>0.
$$

The $o(1)$ absorbs $L/n$, the floor errors and padding. By [Hayashi and Nagaoka, Lemma 2](https://arxiv.org/pdf/quant-ph/0206186), with parameter one,

$$
I-\Lambda_f\le 2(I-\Gamma_f)+4\sum_{f'\ne f}\Gamma_{f'}.
$$

This includes the kernel of $G$ with the stated support inverse. Take traces against $\sigma_f$, average, then replace by $\rho_f$ on the left at cost at most $e_n$. The exact ideal error is $O(e_n)+2^{-\Omega(n)}$.



## 5. Actual decoder and uniform access

On each short block test the $q$ projectors $Q_{x_z}$ in field order, stopping at the first yes. Output failure if all reject. Each test is a change to the product eigenbasis, a reversible rational test copied into one flag with work uncomputed, and an inverse basis change, followed by flag measurement. This preserves coherence within the selected subspace. Recover $f$ by classical interpolation from the first $K$ decoded evaluations. Report zero for failure. Additional evaluations need not be decoded.

For the desired sequence of rejections followed by acceptance, let $D_i$ be the projectors for these outcomes. The probability of failure on a state $\tau$ is at most $4\sum_i\operatorname{Tr}\tau(I-D_i)$, also in the homogeneous form for subnormalized states. For completeness, on a purification $v_0$ put $v_i=D_i v_{i-1}$. Then $E=\|v_0\|^2-\|v_{\rm last}\|^2=\sum_i\|v_{i-1}-v_i\|^2$. Bound $E$ by $2\operatorname{Re}\langle v_0,v_0-v_{\rm last}\rangle$, telescope and project $v_0$ onto each rejected complement $I-D_i$ in the inner products. Cauchy-Schwarz gives $E\le2\sqrt{E\sum_i\|(I-D_i)v_0\|^2}$. This is the sequential [quantum union bound](https://arxiv.org/abs/1410.5688).

Apply it to $\sigma_{x_z}$ and transfer the final failure effect to $\rho_{x_z}$ once. By (1) and (2) the per-block error is

$$
O(2^{-\kappa' b})+32\cdot 2^{-b(c_1-r-u-\eta+a)}.
$$

Both exponents are positive. Choose the fixed $C$ large enough that multiplying either exponential by $n$ gives $O(n^{-5})$, and take it large enough for all previous requirements. This makes both average errors before gate synthesis $O(n^{-5})$. Constants can be chosen with strict margins using the finite data, the bounded surprise ranges in Hoeffding and their square-root loss. The type, thresholds and other constants depend only on the instance. Alternatively the constructor may check the finite table inequalities on its rational upper bounds with a little extra slack and use a trivial code on initial exceptional sizes.

Here are details of the circuit model.

* Use the first monic irreducible binary polynomial of degree $rb$ found by enumeration with trial division through half the degree. This is polynomial in $q$. Field arithmetic, evaluation, interpolation, message conversion and indexing into the polynomial-size inner table all have deterministic polynomial cost. Compute, copy and uncompute for exact reversible symbol lookup using classical reversible gates, implementable exactly with Clifford and $T$ and clean ancillas. The message can be indexed by the binary expansion of $m-1$.
* For a controlled purification, compute the letters and use the fixed one-letter preparation unitaries taking zero to the specified eigenvector-index superposition with amplitudes equal to square roots of the eigenvalues. Undo the lookups. Use special-unitary extensions with the specified vector as first column, preserving the relative phases between controlled choices. If necessary use unused levels for determinant adjustment. A one-dimensional trivial register can also be encoded in a qubit. Uniform operator error on the controlled direct sum is bounded by the worst branch error.
* For each exact global projector use a basis change, a reversible test of positive support and the **promised inclusive comparison on multiplicities**, marking rejection on a fresh flag, and the inverse basis change. Clean all test workspace. The conditional basis is controlled by computed letters, which are uncomputed again. Basis column phases do not affect these projectors. Apply the circuits for $P,P_m,P$ with three separate flags. Contracting all flags against zero gives precisely the ordered product at normalization one before rotation synthesis. No inverse of $G$ is computed by any of the circuits.
* The one-letter dimensions are fixed. Use [Solovay–Kitaev compilation](https://arxiv.org/abs/quant-ph/0505030) with the promised computable basis and purification data. For phase-sensitive gates one can use a dense inverse-closed special-unitary library of Clifford+$T$ words. For example one-qubit determinant-one words are dense in $SU(2)$ by projective universality and taking commutators, and conjugation by Clifford circuits gives rotations about every Pauli string, generating the special-unitary group in fixed dimension. A finite collection suffices, e.g. use the finite generators of the finite-index determinant kernel on one qubit and their fixed Clifford conjugates. Controlling the resulting words has polynomial overhead. Controlled $T$ uses an AND scratch bit, a phase and uncomputation. Controlled $H$ is a controlled $Z$ conjugated by a $Y$ rotation through $\pi/4$ up to cancelling phases on that rotation. Controlled CNOT is Toffoli. Extra classical controls can be combined reversibly.
* Let $J$ upper bound the number of unsynthesized fixed-size unitaries in all these circuits including inverses, controls and the longest decoder path. It is polynomial, even allowing $O(Lqb)$ basis operations in decoding. Allocate operator error at most $n^{-6}/(10(J+1))$ per operation. Inverses can use the reversed words. A telescoping bound gives Euclidean isometry error and clean-block operator error below $n^{-4}$, with no error charged for the exact reversible predicates. For the decoder the corresponding trace-norm error is at most twice the sum, by contractivity with classical outcome registers, padding stopped branches by identities. This also covers synthesis-dependent changes in outcome probabilities. The constructor, all controlled and inverse calls, and the compiled circuits cost polynomial time or size in $n,\log M_n$.

Thus including synthesis the two errors sum to $o(n^{-2})$. The initial TV comparison proves the stated inequality. The construction is specific to this ensemble-average accuracy criterion. It provides no small operator-norm approximation to the entire global PGM on adversarial inputs.

## Context and checks

[Wilde's text](https://arxiv.org/abs/1106.1445) gives background on typical subspaces and HSW coding. [Efficient pretty good measurements](https://arxiv.org/abs/2612.07952) considers symmetry-based implementation. The proof here uses the freedom to select a code and change the physical decoder under the metric of [the accepted question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3523). The key construction is the combination of the two distinct bounds in (2) with independent evaluations of the transmitted polynomial for each fixed difference.

[Finite checks](verify.py) test the rate inequalities, matching moments, exact difference grouping and noncommuting compression. [Results](check_output.txt) are diagnostics separate from the proof.

