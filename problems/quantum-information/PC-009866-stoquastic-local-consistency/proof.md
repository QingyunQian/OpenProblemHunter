# Many-one hardness of stoquastic local consistency with a single unsaturated coherence

**PC-009866 · Partial result with a complete classification of a restriction**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Theorem

In a target density matrix $\rho$ call an unordered pair $u\ne v$ exceptional if
$$
0<\rho_{uv}<\sqrt{\rho_{uu}\rho_{vv}}.
$$
Count pairs across the entire list of matrices, with multiplicity across different matrices. A positive entry which is not exceptional is called saturated.

* Stoquastic Local Consistency is StoqMA-hard under deterministic polynomial-time **many-one reductions**, already on subsets of size at most five, with entrywise nonnegative rational targets and at most **one** exceptional pair in the whole instance.
* At any fixed locality, the restriction to at most one exceptional pair belongs to StoqMA. This part also permits nonpositive off-diagonal entries. Consequently the five-local restriction in the first assertion is StoqMA-complete under many-one reductions.

The first assertion strengthens the Turing hardness for the general problem. The second handles a case that is already hard for the entire class. Membership for an unrestricted number of exceptional pairs remains open here.

The consistency convention is entrywise lower bounds, with the NO promise that every real global density matrix falls below some entry by at least $\beta$. Entries include the diagonal. Thus in YES every local diagonal agrees exactly by normalization. We use the conventional rational input representation.

## 1. Encoding a reversible verifier

Take any StoqMA circuit with inverse-polynomial gap $\Delta=a-b$, $1/2\le b<a\le 1$. One may round thresholds inward by an inverse-polynomial fraction of the gap so that they are rational. The circuit is a permutation built from NOT, CNOT and Toffoli, using witness wires, fixed computational inputs and plus ancillas. Hardwire the input by generating required ones with NOT gates from zeros. Acceptance is measurement of a designated wire in the plus state. A YES witness can be taken real and nonnegative, since the acceptance operator is entrywise nonnegative by the verifier description and taking absolute values cannot decrease acceptance.

Use two physical bits per wire. The basis decoding is
$$
(q,r)\longmapsto (x=q\oplus r,r).
$$
The second decoded bit is auxiliary. Implement logical NOT by flipping $q$. For CNOT, use two CNOTs with each control share separately and the target's first share. For Toffoli, use four Toffolis targeting the first share, one from every pair of control shares. Over the binary field the four products sum to the product of the two parities. Every complete logical gate therefore acts as the original gate tensored with identity on the auxiliary bits, on the **entire** Hilbert space. A final $X$ observable on the first share is the logical $X$. No promise on the witness pairs is needed for soundness.

In the honest witness use independent plus states for the decoded auxiliary bits, i.e. encode the witness by the parity map with uniform superpositions of $r$. A logical plus ancilla uses a physical plus pair. We need one more precaution for a logical zero, whose equal-share constraint would expose the unknown logical diagonal if measured on the same pair later.

For every logical zero prepare a separate parked pair $(d_1,d_2)$ initially in $(|00\rangle+|11\rangle)/\sqrt2$. Start the corresponding working pair in $|++\rangle$. Before any logical gates, swap the two pairs by **two separate** two-bit SWAP gates in succession, first the first shares and then the second. Never use that parked pair again. For soundness we shall constrain the initial parked bits only to have equal values. In decoded coordinates this fixes a pure logical zero and leaves an arbitrary auxiliary bit. The working plus pair is imposed exactly in the initial subspace, so the swaps put the logical zero where needed.

Write the resulting elementary permutations as $U_1,\ldots,U_T$, padding with identities if needed so $T\ge2$. Each acts on a set $S_j$ of at most three bits. The final test is on a working first share $o$.

### The diagonal property

For the honest history, at **every time** the diagonal distribution on each fixed $S_j$ is uniform. This includes times far from gate $j$. The individual working shares are also uniform. Here are the details.

* At boundaries between complete logical gates, conditional on the logical basis string, the auxiliary bits are independent and uniform. Every set using at most one share per distinct working wire therefore has independent uniform bits. During a partial CNOT or Toffoli implementation, only a first target share changes. Conditional on the logical input to this gate and every other wire's auxiliary bit, the target first share is a uniform bit plus a function of the controls. The other target share, if selected instead, is unchanged. Hence the property holds at intermediate times as well.
* During the initial swaps each working wire has uniform individual shares and the different initialized pairs are independent of one another and of the witness. Each SWAP support consists of one parked bit and its corresponding working bit. Before its exchange this pair of bits is independent uniform, and exchanging it preserves this distribution. The other exchange on this pair of wires acts on disjoint bits. Once both exchanges finish, the parked pair is an independent plus pair for the rest of the computation.
* A whole parked pair has diagonal supported uniformly on equal strings until its first exchange and is uniform on all four strings from then on. This completely specifies that diagonal at all times.

These facts concern computational-basis probabilities. No simulation of arbitrary off-diagonal entries is needed.

## 2. Local consistency targets

Use $M=T+1$ clock qubits with legal strings $e_t$ containing a single one at $t=0,\ldots,T$. Write $n_t$ for the projector onto value one at that bit. The honest history is
$$
|\Psi\rangle=M^{-1/2}\sum_{t=0}^T |e_t\rangle|\phi_t\rangle,\qquad
|\phi_t\rangle=U_t\cdots U_1|\phi_0\rangle
$$
with the above initialization. Every target below takes its diagonal from this uniform-time history. The preceding diagonal property ensures these numbers can all be computed without a witness. All unspecified off-diagonal entries are set to zero, and every specified off-diagonal value also specifies its transpose.

1. **Clock.** Use diagonal targets for every single clock bit and pair, taken from the uniform one-excitation distribution.
2. **Propagation.** For gate $j$, use clock bits $(j-1,j)$ and $S_j$. Put $l=|S_j|$. The diagonal is the product of the clock pair law with the uniform $l$-bit law. For every local string $z$ set the entry between $|10,z\rangle$ and $|01,U_j z\rangle$ to $1/(M2^l)$, using $U_j$ here as a local permutation. These entries are saturated. Indeed the two clock patterns select the consecutive times, and the vectors on the remaining registers for these two configurations are identical. Their common squared norm is $1/(M2^l)$.
3. **Initial conditions.** For every share $i$ initialized to plus use $(0,i)$, where $0$ denotes the initial clock bit. Set the entry between $|1,0\rangle$ and $|1,1\rangle$ to $1/(2M)$. The diagonal is the product of the clock marginal and a fair bit. For each parked pair use a diagonal target on that pair and clock bit $0$, with its stated time-dependent diagonal averaged over the clock. In particular unequal parked bits have probability zero when clock bit $0$ is one.
4. **Output.** On clock bit $T$ and share $o$, take the product diagonal of the clock marginal and a fair bit. Set the entry between $|1,0\rangle$ and $|1,1\rangle$ to $(a-1/2)/M$.

Every target is a direct sum of singletons and positive semidefinite two-by-two blocks, is normalized, and has rational entries. Only the output can have an exceptional pair. The construction uses locality at most $2+3=5$. The nonnegative YES history dominates all omitted entries. At the output its relevant entry is $(\Pr[\mathrm{accept}]-1/2)/M$ since the plus effect is $(I+X)/2$. This proves exact YES feasibility.

## 3. Robust NO direction

For a quantitative check form the auxiliary Hamiltonian
$$
H_0=\left(\sum_t n_t-I\right)^2+\sum_j P_j+n_0 H_{\rm init}.
$$
Here $P_j$ is the sum over $z$ of the rank-one projectors onto
$(|10,z\rangle-|01,U_jz\rangle)/\sqrt2$ on the propagation subset. The input penalty $H_{\rm init}$ sums one minus the plus projector on each required plus share and the unequal-bits projector on each parked pair. These input terms commute and the positive spectrum is at least one.

Let $A_0$ count input penalties and put
$$
K=16(M^2+M+A_0),\qquad
s=\left\lceil100KM^4/\Delta^2\right\rceil,\qquad \beta=1/s.
$$
The unary string $1^s$ is polynomial length. Suppose a real density matrix $\sigma$ satisfies all lower bounds up to additive error $\beta$. On any target of dimension $d$ each diagonal may exceed its target by at most $(d-1)\beta$ because the other diagonals have deficit at most $\beta$.

The expected clock penalty is at most $M\beta+6\binom M2\beta$, by expanding it as $I-\sum n_t+2\sum_{t<u}n_t n_u$. In $P_j$ the diagonal half of the two single-excitation patterns is at most $(\langle n_{j-1}\rangle+\langle n_j\rangle)/2\le1/M+\beta$. The subtracted off-diagonal sum is at least $1/M-2^{|S_j|}\beta$. Each plus penalty contributes at most $\beta/2+\beta$ by the same single-bit bound and its specified coherence. A parked unequal-bits penalty contributes at most $14\beta$ by the eight-dimensional diagonal bound. Therefore
$$
\operatorname{Tr}(H_0\sigma)\le K\beta .
$$

All terms preserve excitation number. Outside the legal clock the cost is at least one. Inside, undo the circuit separately at each time. On a vector with components $x_t$ the quadratic form becomes
$$
\tfrac12\sum_{t=1}^{T}\|x_t-x_{t-1}\|^2+\langle x_0,H_{\rm init}x_0\rangle .
$$
Its kernel consists of constant paths in the valid input space. The gap is at least $1/(6M^2)$. Indeed split into valid and invalid input components. For the valid component orthogonal to constant paths the mean is zero, so $\sum_t\|x_t\|^2\le\sum_t\|x_t-x_0\|^2\le M^2\sum_t\|x_t-x_{t-1}\|^2$, with the difference sum starting at one. On the invalid component use $\sum_t\|x_t\|^2\le2M\|x_0\|^2+2M^2\sum_t\|x_t-x_{t-1}\|^2$.

Thus normalized projection onto the kernel gives a state $\tau$ at trace distance at most $\sqrt{6M^2K\beta}$ from $\sigma$, by projecting a purification. Every kernel state is a mixture of valid histories. At time zero prescribed plus shares are pure, and the parked pairs have even parity. After the swaps and decoding all prescribed logical inputs are therefore fixed and pure. Arbitrary extra correlations of witness and auxiliary bits only produce a mixed logical witness when auxiliary bits are traced out. On a NO input this implies
$$
\operatorname{Tr}(\tau\, n_T X_o/2)\le (b-1/2)/M.
$$
The output target gives the lower bound $(a-1/2)/M-\beta$ for the same observable in $\sigma$. Since its norm is $1/2$, this would imply
$$
\Delta/M\le\beta+\sqrt{6M^2K\beta},
$$
contrary to the chosen $s$. This proves the NO promise and completes the many-one hardness reduction.

## 4. Membership with at most one exceptional pair

We reduce to ordinary stoquastic local Hamiltonian with inverse-polynomial promise gap. This section applies to arbitrary targets obeying the pair restriction, including negative off-diagonal entries. Let $D_0$ be the total number of target diagonal entries, $h=\min(1,\beta)$, $\eta=h^4/64$, and take
$$
N=\max(1,\lceil4D_0/(\eta h)\rceil)
$$
copies of the $n$-qubit system. The new proof may be arbitrarily entangled across copies.

For each diagonal target $d_u=\rho_{uu}$, let $\overline P_u$ be the average of the corresponding computational-basis projector over copies, with the local subset understood. Add to a penalty Hamiltonian $J$ the term $(\overline P_u-d_u I)^2$. This expands as a sum of polynomially many diagonal terms of locality at most $2k$.

For each saturated positive pair, put $r=\rho_{uv}=\sqrt{d_ud_v}$. Add to $J$ the copy average of
$$
D_{uv}=d_v|u\rangle\langle u|+d_u|v\rangle\langle v|
-r(|u\rangle\langle v|+|v\rangle\langle u|).
$$
This positive semidefinite stoquastic penalty has rational entries, using the supplied $r$. Saturation is tested by squaring, without approximate comparisons. For the single exceptional pair let $r_*$ be its prescribed value and $F_*=(|u\rangle\langle v|+|v\rangle\langle u|)/2$ on its subset. With no exceptional pair set both to zero. Output
$$
H=J+\eta(r_* I-\overline F_*).
$$
All constituent terms are stoquastic. Polynomially bounded rescaling or scalar shifts to suit a standard local Hamiltonian convention preserve the inverse-polynomial separation.

In YES take the tensor power of a consistent state. Each diagonal penalty has expectation at most $1/N$ by independence and exact diagonal matching. Each saturated penalty has zero expectation by positivity and the entrywise lower bound. The final term has nonpositive expectation. Thus $E_0(H)\le \eta h/4$.

Conversely, suppose $E_0(H)\le\eta h/2$. Take a real nonnegative ground vector, possible by taking entrywise absolute values since all off-diagonal coefficients are nonpositive. Let $\sigma$ be the average of its one-copy density matrices. This is a real state whose local entries are all nonnegative, so nonpositive lower bounds hold automatically. Positivity of $J$ gives
$$
\operatorname{Tr}(\sigma F_*)\ge r_*-h/2,\qquad
\langle J\rangle\le\eta(h/2+1/2)\le\eta .
$$
Every diagonal of the corresponding marginal of $\sigma$ differs from its target by at most $\sqrt\eta=h^2/8$, by the variance inequality for each squared frequency. No independence is used.

If a saturated entry were deficient by at least $\beta$, then $r\ge\beta$ by nonnegativity. Its penalty would have expectation at least
$$
2r\beta-(d_u+d_v)\sqrt\eta\ge 2h^2-h^2/8>\eta ,
$$
a contradiction. All remaining deficits are strictly below $\beta$ as well. This excludes NO and proves the separated thresholds $\eta h/4,\eta h/2$ for the reduction. The standard stoquastic local Hamiltonian inclusion in StoqMA completes the proof.

The single exceptional entry is treated as a linear objective. With several such entries a surplus at one may conceal a deficit at another. No claim of a general membership proof is made.

## 5. A characterization of the remaining case

There is a precise generalization in terms of a list of verifier tests. Given polynomially many ordinary StoqMA circuits $V_i$ acting on a common witness register and thresholds $a_i\in[1/2,1]$, ask whether one density matrix passes all tests with probabilities at least $a_i$, versus every density matrix failing some test by at least a given inverse-polynomial tolerance $\delta$. This problem and unrestricted Stoquastic Local Consistency are equivalent under deterministic polynomial-time many-one reductions.

For the forward direction, a common mixed witness may be replaced by a pure nonnegative one. For diagonal $p$ of the mixed state, the vector with entries $\sqrt{p_x}$ dominates the real part of every density entry when taking its outer product, by the two-by-two minors. All test effects are real and entrywise nonnegative. Build a single history running the tests in sequence, undoing each permutation in reverse before starting the next and using distinct prescribed ancillas for each test. No intermediate measurement is performed. Include an output target at the time of each test, before undoing it. Insert idle gates on a single working bit to separate times if necessary. An output target remains on one clock bit and one share, with its specified entry $(a_i-1/2)/M$. The diagonal property still holds. In an exact kernel history all tested logical states arise from the same input because the inverse gates restore it. Applying Section 3 to each observable with $\delta$ in place of $\Delta$ proves the simultaneous promise. At most one exceptional pair per test is introduced.

For the reverse direction omit nonpositive target entries. This is harmless since replacing any global state by the square-root vector of its diagonal can only increase all real local entries and makes them nonnegative. Each positive diagonal requirement has a test with probability $1/2+p_u/2$, by classically computing the predicate and choosing a plus output for success and a zero output otherwise, retaining the input and workspace. For an off-diagonal requirement between $u$ and $v$ use a fresh plus control to apply one of two reversible permutations to the witness and an auxiliary zero bit. On control zero do nothing. On control one swap $u,v$ locally while leaving the auxiliary bit unchanged on these two strings, and flip that bit on all other strings. Measuring the control in the plus basis gives probability $1/2+\operatorname{Re}\sigma_{uv}$ where the entry is in the corresponding marginal, by expanding the two branches. This uses constant-size reversible predicates at fixed locality. The thresholds are the same affine functions of the target entries. They are at most one by positivity and normalization. A common witness meeting all these tests within strict tolerance $\beta/2$ would yield a real nonnegative state meeting all original inequalities within strict tolerance $\beta$. This proves the converse reduction.

In particular, unrestricted membership is equivalent to being able to replace such a list with a single StoqMA verification, allowing a new witness. Already two tests include conjunction of two independently promised StoqMA instances by using disjoint witness registers. The list characterization does not assume an amplification or conjunction property for StoqMA.
