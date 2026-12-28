# Exponential ground state connectivity is NEXP-complete for two-local Hamiltonians

**Theorem.** The problem in PC-15290 is NEXP-complete even when every listed term acts on at most **two qubits** and has real rational entries. The path may use arbitrary complex two-qubit unitaries on any pair. One can use final distance thresholds $`0,1/2`$, and even prepare the endpoints using only computational basis states and disjoint singlet pairs.

This strengthens [the initial constant-local construction](proof.md). The reduction below is independent of that construction. Membership follows from Section 7 there, which applies unchanged to these restrictions.

There are three main steps.

1. A total-spin penalty on **each entire proof** detects every single-site error but allows universal preparation by physical exchanges. It gives a way to test the two independent proofs of a small-gap verifier even though path gates may span the partition.
2. A clock with one excitation splits the data vector into components in a product eigenbasis of the next gate. It then recombines them with signs. All equations involving several clock labels have scalar coefficients. The only data-dependent checks use one label and one data bit.
3. There are two idle copies of the clock, one for each endpoint. Prepare an extremely small verification history in the first idle copy. Transfer it to the active clock by rotating corresponding labels in small increments. A five-bit register forces every path to send probability of order at least $`1/m`$ through the active clock at some step, where $`m`$ is the gate budget. An amplitude bound of that order alone would be too weak for the parameters here.

The construction does not use perturbation gadgets or require that the verifier preserve the total-spin subspaces.

## 1. Verifier and physical proofs

Use [Pereszlényi, Theorems 1.1 and 3.2, Algorithm 1 and Lemma 3.3](https://arxiv.org/pdf/1205.2761). Starting from the NEXP-complete succinct coloring problem gives a polynomial-size quantum verifier with two independent polynomial-qubit proofs. There are perfectly accepting product proofs in the YES case. In the NO case rejection is at least $`2^{-p}`$ for every product of proofs, for a known polynomial bound $`p`$. The rejection guarantee applies also to mixed products by linearity.

We specify some gate conventions to avoid an accuracy issue with perfect completeness.

* The coloring verifier can use real gates. The equality test uses the swap test, consistency uses a computational basis readout and classical reversible gates, and uniformity measures a uniform vector of dimension three on the color and uses Hadamards on the index. Embed each color in two bits and reject outside the valid space first. Conditioned on validity the proofs remain a product, since validity is checked separately. Measurements can be deferred by recording outcomes and implementing the branches coherently. All choices and basis changes here have fixed-size real algebraic implementations, including a uniform three-way choice and a real orthogonal change for the color measurement. Controlled versions add only constantly many qubits per elementary gate. The classical graph circuit uses ordinary reversible gates.
* Use four spins for each input qubit of each proof. In their two-dimensional singlet space choose a real orthonormal basis with logical zero the product of singlets on pairs 12 and 34. For example orthogonalize the second pairing 13 and 24 against it. Start the verifier with a constant-size real orthogonal decoder on each quartet that places this qubit on one wire and clears the other three on the logical subspace. Ignore those three outputs. Arbitrary independent physical inputs still yield a product of possibly mixed inputs to the original tests. In particular soundness holds without a promise on the individual quartets.
* Decompose all fixed real orthogonal gates into gates diagonal in real product bases, with eigenvalues $`\pm1`$. Indeed ordinary elimination reduces a fixed orthogonal matrix to plane rotations and signs. Bring the two basis strings of a plane to neighbors by basis transpositions along a path of single-bit changes. Such a transposition is a multiply controlled flip. A real plane rotation is a product of two reflections. A reflection on a neighboring pair is a controlled single-bit reflection, diagonal in a product basis. A sign on a single basis state also has the required form. All these operations have fixed size and one can choose real algebraic entries, for instance by normalizing the two coordinates in each elimination. No inverse-exponential gate synthesis assumption is necessary.

Write $`U_t=\sum_r \epsilon_{tr} P_{tr}`$, $`1\le t\le T`$, for the resulting circuit with at least one gate. Here $`P_{tr}`$ are the orthogonal product basis projections on the qubits touched, tensored with identity elsewhere, and $`\epsilon_{tr}=\pm1`$. The number of components in a gate is bounded by a fixed constant. The data consist of the two physical proofs and the verifier work qubits, which should be initialized to zero. There will also be clock and auxiliary qubits outside the data.

### 1.1. Enforcing two independent factors

For each physical proof register $`B`$ use

```math
J_\alpha(B)=\tfrac12\sum_{j\in B}\sigma^\alpha_j,\qquad
 K_B=J_x(B)^2+J_y(B)^2+J_z(B)^2 .
```

Let $`P_B`$ be the orthogonal projection onto total spin zero. The sum $`K=K_{B_1}+K_{B_2}`$ consists of two-local terms after expansion, all real since $`Y`$ occurs in pairs. It satisfies

```math
K\ge I-P,\qquad P=P_{B_1}P_{B_2}
```

with identities on all uninvolved registers. For example $`J_z`$ has integral eigenvalues on an even number of spins and commutes with $`K_B`$. At nonzero magnetic quantum number the penalty is at least one. At zero, any eigenvector of positive penalty is sent by $`J_+=J_x+iJ_y`$ to a nonzero vector of the same penalty at magnetic number one, since $`J_-J_+=K_B-J_z^2-J_z`$.

Any single-site nonidentity Pauli in $`B`$ compresses to zero on $`P_B`$. Conjugate it by a collective rotation through $`\pi`$ about a perpendicular axis. This fixes the singlet space pointwise and changes the sign of that Pauli. Thus for **every** physical two-qubit unitary $`V`$, $`PVP`$ on the projected space acts on at most one of the following three factors, up to a scalar,

```math
\operatorname{ran} P_{B_1},\qquad
 \operatorname{ran} P_{B_2},\qquad
 \text{all remaining qubits together}.
```

Indeed for a straddling gate just expand in Pauli products. Each compression is a contraction.

### 1.2. Preparing a proof

The exchange-only singlet controls used here go back to [Bacon, Kempe, Lidar and Whaley](https://arxiv.org/abs/quant-ph/9909058) and [Kempe, Bacon, Lidar and Whaley, Theorem 5](https://arxiv.org/pdf/quant-ph/0004064). Exponentials of two-spin swaps preserve the global singlet of the proof at every gate. On four and eight spins they generate the special unitary actions in the respective singlet spaces of dimensions 2 and 14. Hence on two quartets we can implement any logical two-qubit gate, extending it on the rest of the eight-spin singlet space to correct the determinant. A global phase can also be supplied by a single physical gate.

Here are details on exact reachability and length. In a fixed dimension take the real span of the conjugates of the skew exchange generators by all finite products of their exponentials. This span contains their Lie algebra by invariance and differentiation, and is contained in it. Choose a basis among these conjugates. The product of the associated one-parameter groups has full-rank differential at zero. Hence a fixed finite length suffices on a neighborhood of identity in the generated connected group, and a uniform finite length suffices on that group by compactness and connectedness. This applies to $`SU(2)`$ on four spins and $`U(14)`$ on eight spins, also verified directly in Section 6. The length bound here is an absolute constant, independent of the input and of any requested angular precision.

An arbitrary logical $`k`$-qubit proof can thus be prepared in $`O(\operatorname{poly}(k)4^k)`$ physical steps within its global singlet. For example, set the magnitudes by successive conditional rotations and then the basis phases. Expand each control projector in commuting products of $`Z`$'s and use parity accumulation for each resulting rotation. This is only an existence claim about the path. The reduction prepares the simple endpoint circuits without finding any proof.

## 2. A verification Hamiltonian using only pairs

Use five additional bits called the wall. Allocate three disjoint lists of clock qubits, denoted by $`L,A,R`$, with identical label sets. Each list has a head label $`h`$, ordinary labels $`0,\ldots,T`$, and branch labels $`(t,r)`$ for the gate components. An occupied label is a bit in state one. Write $`n_i=|1\rangle\langle1|_i`$, $`a_i=|0\rangle\langle1|_i`$, and $`N_c=\sum_i n_i`$ over all three lists. The legal clock space has one excitation **in total**.

Fix a polynomially bounded integer $`s\ge100`$ dominating the physical width, $`p`$, the circuit length, the numbers of labels and tests, and the fixed constants in the proof preparation bound. It can be chosen so the two proof preparations and their inverses together need at most $`2^{6s}`$ gates. Pad with inert qubits as necessary so polynomial size in $`s`$ also means polynomial size in the output width. We will use

```math
\begin{aligned}
 m&=2^{20s}, & B&=2^{17s}, & \eta&=2^{-1000s^3},\\
 \kappa&=\eta^2 2^{100s}, & a&=\eta^2 2^{-32s}, & b&=\eta^2 2^{-30s}.
 \end{aligned} \tag{1}
```

$`B`$ without a register subscript will count sweeps. All parameters have polynomial-bit descriptions. The ideal Hamiltonian is

```math
H_0=\kappa K+(N_c-1)^2+
 \sum_{i\in L}\sum_{\nu=1}^5 n_i x_\nu+
 \sum_{i\in R}\sum_{\nu=1}^5 n_i (1-x_\nu)+V_A, \tag{2}
```

where $`x_\nu`$ is the one-projector on wall bit $`\nu`$. Thus either idle list pins the wall to its own endpoint. The active list is independent of the wall.

We now define $`V_A`$. On the sector of one active excitation use data vectors $`w_h,w_0,\ldots,w_T,y_{tr}`$ at the indicated labels. Spectators, including the wall, may be retained in each vector. The requested quadratic form consists of the following squares and penalties.

* Penalize every dirty work qubit at $`h`$ and the rejecting output at $`T`$.
* Include $`\|w_0-\eta w_h\|^2`$.
* For each gate include

```math
\left\|w_{t-1}-\sum_r y_{tr}\right\|^2+
 \left\|w_t-\sum_r\epsilon_{tr}y_{tr}\right\|^2 . \tag{3}
```

* For each $`y_{tr}`$ penalize a wrong bit on **each** wire in the specified product basis for $`P_{tr}`$. That is, use the sum of the one-wire orthogonal complement projections, each conditioned on occupancy of $`(t,r)`$.

For any scalar row $`(c_i)`$ in the equations of vectors use on the full space

```math
\left(\sum_{i\in A} c_i a_i\right)^\dagger
 \left(\sum_{i\in A} c_i a_i\right).
```

Its restriction has exactly the required squared norm since each lowering goes to the same vacuum. Its expansion involves at most two clock qubits per term. Every other verification term is a single occupation times a one-qubit projection. This defines $`V_A`$ on all sectors, proves positivity, and makes it vanish when the active list is empty. The operator preserves the number in each list. In particular the active legal sector reduces it. We can use $`\|K\|\le 2s^2`$ and $`\|V_A\|\le 10s^3`$ by summing the norms, using at most $`s+1`$ summands in any row. We do not require $`K`$ to commute with $`V_A`$.

If $`w_h=w`$ is a unit, clean, perfectly accepting input, an exact verification null vector is

```math
w_0=\eta w,\qquad y_{tr}=P_{tr}w_{t-1},\qquad w_t=U_t w_{t-1}. \tag{4}
```

The head has norm one, each other component has norm at most $`\eta`$, and the whole tail has norm at most $`\sqrt s\,\eta`$. Conversely (3) and the branch checks will imply approximate propagation without measuring any data qubit along the path.

The two endpoints have logical-zero singlet pairs, clean work, clock at $`h`$ in $`L`$ or $`R`$, and wall respectively all zero or all one. Both have zero ideal energy.

To give an ordinary list of bounded real rational terms, expand (2) and the squares, grouping transpose pairs together. Split terms of norm larger than one into a bounded or polynomial number of pieces if needed. Approximate each real symmetric local matrix by a real symmetric rational matrix so the sum of norm errors is below $`a/4`$, keeping the individual norm bound by leaving slack when splitting. Only constant-size matrices with polynomial-time computable entries are involved. If individual positive terms are required, adding a known scalar multiple of identity to each term, shifting both energy thresholds by the total and rescaling, also suffices. It is enough below to exhibit YES paths of ideal energy below $`a/2`$ and exclude NO paths of ideal energy below $`2b`$.

## 3. Preparing the small tail in an idle list

We need a number-preserving version of small-displacement preparation. Only the spin penalty is live during this operation. The need to keep the particle number exact is essential since its penalty in (2) was not scaled down.

**Claim.** In a single idle list with one particle, start at $`|h\rangle w`$ and let $`v_j`$ be any data vectors of norm at most one, one for each other label. In fewer than $`2^{6s}`$ two-qubit gates, keeping exactly one excitation at every step, one can come within $`\eta 2^{-200s}`$ in norm of the normalization of

```math
|h\rangle w+\eta\sum_{j\ne h}|j\rangle v_j .
```

Every prefix on this sector is within $`2^{-200s}`$ of identity in operator norm.

**Proof.** On the pair of labels $`h,j`$ write $`X,Y,Z`$ for the three Pauli matrices in that order of basis vectors, extended by zero on the other labels. $`X`$ and $`Y`$ rotations are two-qubit excitation-preserving gates on these clock bits. Also $`Z=n_h-n_j`$ on the sector. A rotation of $`Z`$ times one data Pauli is the product of two commuting rotations, each an occupation times that data Pauli. Each elementary gate preserves the sector including during this factorization.

Expand $`|v_j\rangle\langle w|`$ in data Pauli words $`Q`$. There are at most $`4^s`$ terms and the complex coefficients have modulus at most one by the trace formula. For coefficient $`a'+ib'`$ use skew generators $`-a'iY\otimes Q`$ and $`b'iX\otimes Q`$. Their sum applied to $`|h\rangle w`$ gives the prescribed contribution at $`j`$. The ordered product of rotations with these generators times $`\eta`$ thus gives the desired state to first order. With at most $`M=2s4^s`$ factors the total error before implementing the rotations is at most $`2(M\eta)^2+s\eta^2`$, by the exponential series and the normalization error.

Here is a direct pulse bound. To rotate about $`iX\otimes Q`$ or $`iY\otimes Q`$ for $`Q`$ of weight $`k`$, start with a signed $`iX`$ or $`iY`$ clock generator. For each successive nonidentity data factor $`P_j`$, replace the word $`W(t)`$ by

```math
W(t)e^{itZ\otimes P_j}W(t)^{-1}e^{-itZ\otimes P_j}.
```

Each new data site is fresh. The leading coefficient after the identity is the commutator of the old leading coefficient with $`iZ\otimes P_j`$, as one sees by subtracting the two orders before multiplying by the inverses. It switches $`X`$ and $`Y`$ up to sign and attaches the new data factor with multiplier two. Choose the starting axis and sign for the required final term. At weight $`k`$ this gives the requested skew generator times $`2^k t^{k+1}`$ up to the chosen sign. The physical length is at most $`5\cdot2^k`$, by the recursion $`l\mapsto2l+4`$. This includes the weight-zero case.

For a nonzero desired angle $`\theta`$ of magnitude at most $`\eta`$, take $`t=(|\theta|/2^k)^{1/(k+1)}\le t_*=\eta^{1/(s+1)}`$. A length-$`l`$ product of elementary pulses with generators of norm at most one has degree-$`j`$ Taylor coefficient bounded by $`l^j/j!`$. The tail after degree $`k+1`$ has norm at most

```math
2 l^{k+2}t^{k+2}\le 2(5\cdot 2^s)^{s+2}|\theta| t_* .
```

Comparison with the desired rotation costs at most $`2\theta^2`$ more. Sum over the $`M`$ factors using unitarity. Since $`t_*\le2^{-900s^2}`$ for $`s\ge100`$, this error together with the first-order error is below $`\eta 2^{-200s}`$. The physical length is at most $`M5\cdot2^s<2^{6s}`$, and telescoping gives prefix deviation at most $`2^{6s}t_*<2^{-200s}`$. This proves the claim.

## 4. YES path and the unfinished sweeps

Prepare the two perfectly accepting encoded proofs in their respective singlet spaces with the clock in the left head. Prepare the normalized version of (4) in the left list using Section 3. Throughout these pulses the spin energy is at most

```math
\kappa\,2s^2\,2^{-400s}
```

since the state before the pulses is annihilated by $`K`$. There is no energy from the other terms.

Transfer the left list into the active list in $`B`$ sweeps. In each sweep, for each label once, rotate its pair of left and active positions by the real angle $`\Delta=\pi/(2B)`$, sending the left basis vector towards the active basis vector. These are excitation-preserving two-qubit gates. A complete transfer carries every component to the corresponding active position with positive sign.

Consider first the exact history in the left list. In an unfinished sweep each active component is its history value times either $`\sin(j\Delta)`$ or $`\sin((j+1)\Delta)`$, where $`j`$ sweeps are complete. Their scalar difference is at most $`\Delta`$. Subtract the common lower multiple of the null history when evaluating $`V_A`$. Every remaining nonhead vector has norm at most $`\eta\Delta`$, and the remaining head has norm at most $`\Delta`$. The work, branch and output checks are still zero, since every original component is simply scaled. The first propagation square has residual norm at most $`2\eta\Delta`$, and each row in (3) has residual norm at most $`(s+1)\eta\Delta`$. Consequently the verification energy is bounded by

```math
10s^3\eta^2\Delta^2.
```

For the prepared state the norm error $`\eta 2^{-200s}`$ is unchanged by the transfer. Applying the triangle inequality to $`V_A^{1/2}`$, its energy is at most

```math
20s^3\eta^2(\Delta^2+2^{-400s}).
```

The head remains in the proof singlets for the comparison state, and the whole tail has norm at most $`\sqrt s\,\eta`$. The spin energy for the actual state is at most $`2s^2\kappa(\sqrt s\,\eta+\eta 2^{-200s})^2`$. This and the preceding bound sum to less than $`a/2`$ by (1), since $`\Delta<2\cdot 2^{-17s}`$. The wall is all zero and the right list empty.

At full activation flip the five wall bits one at a time. Now transfer from active to right by the same sweeps. The proof uses cosines in place of sines, with the same difference bound. On the right run the inverse of the **actual** preparation, relabeled, including undoing both proof preparations. The error cancels exactly. All circumstances are reversed with the wall now all one. This gives the exact target vector including phase. The number of gates is at most $`3\cdot 2^{6s}+2sB+5<m`$.

## 5. NO path obstruction

Suppose there were a sequence of at most $`m`$ unrestricted two-qubit gates, all ideal energies below $`2b`$, ending within $`1/2`$ of the target. Write $`\xi_j`$ for its unit vectors.

### 5.1. Product approximation before conditioning

By (2),

```math
\|(I-P)\xi_j\|\le\sqrt{2b/\kappa}<2^{-64s}.
```

Starting with $`\xi_0`$, apply the compressions $`P V_j P`$ of the actual path gates in order, without renormalizing. Each vector so obtained is a product on the three factors of Section 1.1. Its norm distance to $`\xi_j`$ is at most $`j2^{-64s}`$. Indeed project $`\xi_j`$ to $`P`$, paying at most $`2^{-64s}`$, and use that $`P V_j`$ is a contraction on the previous error. Thus the product never vanishes and after normalization gives $`z_j`$ with

```math
\|\xi_j-z_j\|\le 2m\,2^{-64s}\le2^{-43s}. \tag{5}
```

The comparison uses only total-spin leakage. It allows the actual verification dynamics to change the spin sectors.

### 5.2. Probability across the cut

Let $`Q`$ indicate wall weight at least three and $`M`$ indicate weights one through four. For any allowed gate $`V`$,

```math
V^\dagger Q V-Q=M(V^\dagger Q V-Q)M,\qquad
 \|V^\dagger Q V-Q\|\le1 .
```

Indeed a gate acting on at most two wall bits cannot take weight zero above the cut or weight five below it, so the difference annihilates both extreme subspaces. It is self-adjoint and lies between $`-I`$ and $`I`$.

The expectation of $`Q`$ changes from zero to at least $`3/4`$, by the final norm distance. Its increment in a step is bounded in absolute value by the **probability** of $`M`$ before that step. At some step this probability is at least $`3/(4m)`$. Write $`\xi,z`$ for the states there. In the event $`M`$, the clock must pay at least one unit of penalty unless there is exactly one excitation and it is active. Indeed a wrong total number costs at least one, and either idle list would disagree with a wall bit. If $`P_A`$ projects onto that legal active sector, then

```math
\|P_A\xi\|^2\ge 3/(4m)-2b\ge 1/(2m).
```

This is where the cut in a register of five bits matters for the sweep count.

Normalize the active projection to get $`\xi'`$. Its verification energy is at most $`4mb`$ by positivity and invariance of $`V_A`$ under $`P_A`$. The analogous normalized projection $`z'`$ is still a product of two proof factors and the remaining register. By (5) and the bound $`2\|u-v\|/\|u\|`$ for normalization error,

```math
\|\xi'-z'\|\le 2\sqrt{2m}\,2^{-43s}<2^{-32s}. \tag{6}
```


### 5.3. Recovering the proof input

Put $`e_0=\sqrt{4mb}=2\eta 2^{-5s}`$. Decompose $`\xi'`$ into its vectors as in Section 2, retaining the wall as a spectator. Every scalar-row residual has norm at most $`e_0`$. So do the dirty component of $`w_h`$ and the rejecting component of $`w_T`$. Also

```math
\sum_r \|(I-P_{tr})y_{tr}\|^2\le e_0^2
```

for each $`t`$, since the wrong-bit checks dominate the complement of the product projection. The first row of (3) therefore gives

```math
\left\|w_{t-1}-\sum_r P_{tr}y_{tr}\right\|\le (1+\sqrt s)e_0 .
```

Use orthogonality to bound each $`P_{tr}y_{tr}-P_{tr}w_{t-1}`$ by the same quantity. Applying $`U_t`$ to the displayed approximation and using the second row of (3) gives

```math
\|w_t-U_t w_{t-1}\|\le 2(1+\sqrt s)e_0,\qquad
 \|y_{tr}-P_{tr}w_{t-1}\|\le (2+\sqrt s)e_0 .
```

Together with $`\|w_0-\eta w_h\|\le e_0`$, this bounds all nonhead norms by $`\eta+10s^2 e_0`$ and gives

```math
\|w_T-\eta U_T\cdots U_1 w_h\|\le 10s^2e_0 .
```

The clean part of $`w_h`$ has norm greater than $`1/2`$ because the missing squared mass is at most $`s(\eta+10s^2 e_0)^2+e_0^2`$. Its normalization has rejection amplitude at most

```math
2\left((1+10s^2)e_0/\eta+e_0\right).
```

Projecting $`z'`$ to the same clean head and normalizing changes the comparison distance in (6) by at most a factor four. That projection leaves the two proofs in a product, clean work, and an independent spectator. Thus some product of physical proofs is rejected with amplitude at most

```math
2\left((1+10s^2)e_0/\eta+e_0\right)+4\cdot2^{-32s}<2^{-s}.
```

Its rejection probability is below $`2^{-2s}`$, contradicting the bound $`2^{-p}`$ with $`p\le s`$.

Only the propagation and output errors were divided by the small history amplitude. The product approximation was used on the large head. This distinction and the probability estimate of Section 5.2 allow the thresholds in (1) to satisfy all the bounds simultaneously. This proves hardness and completes the theorem.

## 6. Finite checks and provenance

[exchange.py](exchange.py) gives an alternative finite check on the exchange controllability used in Section 1.2. In the computational basis, $`J_+`$ on magnetic number zero has an integer matrix, mapping to magnetic number one. Its kernel is the singlet and the map is onto, since the adjoint $`J_-`$ is injective at magnetic number one. The kernel dimensions for four and eight spins are therefore $`\binom42-\binom41=2`$ and $`\binom84-\binom83=14`$.

The program row reduces modulo 101 and verifies full row rank there. Thus the selected square minor has determinant nonzero modulo 101. The free-coordinate basis over the rationals has denominators prime to 101 by Cramer's rule and reduces to the basis used by the program. Swaps act by permuting bits. The program restricts adjacent swaps to the kernel and closes their span under commutation with the generators, retaining independent columns. Such iterated brackets span the generated Lie algebra by the Jacobi identity. Independence modulo 101 implies independence over the complex numbers for the lifted columns. Restoring the factor $`i`$ on the generators just multiplies each bracket of length $`k`$ by $`i^k`$. Thus the corresponding real skew-Hermitian Lie algebra dimensions are at least 3 and 196. In dimension two the swaps are traceless (a pair is a singlet or triplet, with one copy of each in total spin zero). Equivalently use the two independent pairings to compute that trace. In dimension fourteen the entire unitary Lie algebra has real dimension 196. This verifies the two claimed actions. A fixed absolute bound on the number of pulses per gate can also be made effective by searching products of exchanges at rational multiples of $`\pi`$ for a conjugated tangent basis, then using a small inverse-function neighborhood of the identity. Density and the full-rank differential guarantee termination.

[clock_test.py](clock_test.py) checks an exact example where a controlled-X gate is diagonal in the $`Z,X`$ product basis. For two data bits, seven clock labels and $`\eta=1/32`$, the verification matrix has nullity four before the input and output checks and nullity one afterwards. The script tries all 128 subsets in an unfinished sweep, all choices of two wall bits and their computational transitions, and all Pauli attachments through weight three in the pulse identity. The tests concern individual finite steps. The bounds on arbitrary paths are proved in Sections 3–5.

Further context for the construction includes [Gharibian and Sikora](https://arxiv.org/abs/1409.3182) for ground state connectivity, [Gharibian and Rudolph](https://arxiv.org/abs/2206.05243) for small-displacement circuits and the sparse, restricted-path NEXP result, and [Nagaj](https://arxiv.org/abs/1002.0420) for earlier two-local clock constructions. Here the signed vector equations (3) are used as positive energy constraints. A partially transferred clock need only have small expectation. It need not implement a dynamical simulation of the circuit.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
