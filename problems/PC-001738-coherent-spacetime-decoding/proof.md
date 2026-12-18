# A composable residual criterion and coherent column decoding

**Claim (`partial result`):**
- **Settled here:** (1) the composable syndrome-memory half-diamond residual criterion across changing codes (§1); (2) a polynomial-time coherent decoded-channel recurrence at fixed width $b$ accommodating arbitrary within-column faults (§3); and (3) a positive threshold $p < 1/2, q < 1/2$ for the biased repetition family with transversal permutations/Toffoli under **ideal nondemolition check locations and noisy classical reports** (§2).
- **Remains open (not proved here):** a genuine circuit-level fault-tolerance threshold for non-Clifford gadgets that includes faulty syndrome-extraction circuits, errors during check storage, and generic phase faults (since in §2, ideal nondemolition checks with classical report errors reduce the threshold condition to the classical repetition-code threshold).

## Interface test for changing codes

For every code boundary choose orthogonal correctable representatives $E_s$ and encoding $V$. Write $J(|x\rangle|s\rangle)=E_s V|x\rangle$. Require $J$ isometric, equivalently $V^*E_s^*E_tV=\delta_{st}I$. Degenerate errors can first be grouped modulo stabilizers. A coherent superposition of the representatives, including high-weight ones, is allowed. Keep the syndrome register as quantum memory. Include any classical frame and persistent noise memory here. The allowed ideal states factor between the logical data (including reference) and that memory.

Let $W_g$ be the physical Stinespring isometry of a spacetime gadget, including extraction, recovery, branch records and environments. Let $U_g$ be its desired logical isometry. A sufficient local test is existence of a memory isometry $B_g$ with
$$
\| W_g J_{\rm in}-(J_{\rm out}\otimes I_{\rm env})(U_g\otimes B_g)\|\le \epsilon_g .
$$
Wires are reordered as necessary. For logical measurements keep their coherent dilation in $U_g$. This is a **residual** test, since $B_g$ may densely populate output syndromes. No small Hamming ball around the identity is required. For instance products of arbitrarily many stabilizers times a selected representative act identically on code, and an entire known long string can be included by changing the frame.

Apply each physical isometry to the accumulated difference, then the displayed test only on the ideal component. Induction gives a vector error at most $\sum_g\epsilon_g$, hence that same bound in half diamond distance after a final ideal syndrome decoder and discarding environments. Already escaped components need no independence assumption. If probabilities of classical bad events are bounded separately, couple to an idealized readout and add their union probability directly in half diamond distance. Thus uniform bounds $C n^k e^{-a n}$ for physical strength below some fixed value give a positive threshold, using $n=O(\log(G/\delta))$ for $G$ gadgets and tolerance $\delta$.

For evaluation expand each coherent fault path **within** a record. A syndrome projection kills off-block terms, while terms with the same record add as operators. The defect norm squared is the largest eigenvalue of the sum over orthogonal records of the corresponding defect Gram operators. In particular there is no justification for randomizing the terms in a propagated non-Clifford expansion. The next example evaluates the entire decoded process matrix, a stronger calculation than bounding the residual alone.

## An explicit biased repetition threshold with ideal checks and noisy classical reports

Notice carefully the scope of this model: check locations are ideal nondemolition projective instruments with only classical report flips (there are no faults during syndrome extraction, no data/check storage faults, and no generic phase faults), so the threshold $p < 1/2, q < 1/2$ reduces to the classical repetition-code threshold and does **not** establish a full circuit-level threshold with faulty syndrome extraction for non-Clifford gadgets.

Use $b$ odd-length repetition blocks of length $n$, fixing $b$ for a gadget, with checks $Z_iZ_{i+1}$. The protected circuit family implements reversible logical permutations by transversal columns, including the non-Clifford Toffoli at $b=3$. Permit changes between bit and phase repetition at each interface by physical Hadamards, transporting the noise axes and check basis accordingly. Input basis removal, the column permutation and output basis change can be a single bounded-width physical location per column. The incoming orthogonal register can be cleaned by a first check round and conditional bit flips before the permutation.

Specify a biased circuit noise model. In the transported basis each column has an independent coherent post-gate unitary
$$
C_j=\sum_{e\in\{0,1\}^b} c_j(e)X^e,\qquad \sum_e|c_j(e)|^2=1 .
$$
Allow simultaneous multiwire flips within a column. For every row require $\sum_{e:e_i=1}|c_j(e)|^2\le p<1/2$. Check locations are nondemolition projective instruments, with independent classical report errors at most $q<1/2$ on each repetition. Repeat each check $n$ times and take majority. Conditional Pauli correction is exact in this model, or carried as a known frame with adapted next gates. There are no generic phase faults or data faults during check storage. This is a threshold for the stated biased family, not for universal circuits under unrestricted noise.

For ideal reports, measure the output checks and choose in each block the lower-weight string for that syndrome. This string has weight at most $(n-1)/2$. One can leave it on the data as $E_s$ and remove it at the next entry. For a given joint syndrome $s$, denote by $a_{s,u}$ the product of column coefficients for the unique binary error array equal to the chosen representative complemented on the rows in $u$. The corresponding logical operator is $X^u U_g$. No fault amplitudes with different environments are combined.

Define $P=\sum_{s,u\ne0}|a_{s,u}|^2$. This diagonal sum is bounded by $b\exp[-2n(1/2-p)^2]$ by applying independent-column Hoeffding to the squared coefficient table, without interpreting that table as the actual syndrome probabilities. The $u=0$ component is the desired logical isometry times a memory vector of length $\sqrt{1-P}$. Normalize it at cost $1-\sqrt{1-P}$. The remaining coherent terms have operator norm at most $\sqrt{(2^b-1)P}$ by Cauchy–Schwarz within each syndrome followed by orthogonality. If $P=1$ the trivial bound two suffices. Entry cleaning acts coherently on the syndrome register, retaining a separate record. Thus one valid half-diamond budget per gadget is
$$
P+\sqrt{(2^b-1)P}+2b(n-1)e^{-2n(1/2-q)^2}.
$$
The last term covers both check rounds. This proves the positive threshold under repeated composition, including outputs whose residual is not removed until the next gadget.

## Exact coherent calculation

Decoding and ignoring the record yields coefficients $\chi_{uv}=\sum_s a_{s,u}\overline{a_{s,v}}$ multiplying $X^u U_g\rho U_g^*X^v$. For each fixed difference mask $d$ form
$$
F_d(z)=\prod_{j=1}^n\sum_e c_j(e)\overline{c_j(e\oplus d)}
\prod_{i=1}^b z_i^{e_i}.
$$
For each monomial let $u_i=1$ exactly if its exponent exceeds $n/2$. Add its coefficient to $\chi_{u,u\oplus d}$. Indeed two arrays have equal repetition syndromes precisely when they differ by a constant mask in every column. This multiplies their amplitudes **before** collecting row weights. Dense coefficient recursion takes $O(4^b n(n+1)^b)$ arithmetic operations and polynomial space for fixed width. Report failures are handled separately by the preceding bound.

One may include arbitrary coherent errors inside the column gate when computing signatures. For a column matrix $D_j$ in the transported basis, and logical input basis pair $x,y$, replace the two coefficients in the product by
$\langle U_g x\oplus e|D_j|x\rangle$ and $\langle U_g y\oplus e\oplus d|D_j|y\rangle$ (conjugate the latter), writing $U_g x$ for the permuted string. Collect the output matrix units indexed by $U_g x\oplus u,U_g y\oplus u\oplus d$. This evaluates even phase-sensitive non-Clifford fault signatures in polynomial time at fixed width. The biased threshold need not hold for these more general faults.

The supplied script compares the recurrence with direct enumeration for correlated coherent errors on three blocks and checks a nonzero imaginary process coefficient which an incoherent replacement would erase.
