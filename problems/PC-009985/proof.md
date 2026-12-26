# A rank-scale reduction to flat witnesses

**Theorem.** For the thresholds in PC-9985,
$\mathsf{QMA}(2)\subseteq\mathsf{QMA}^{\rm flat}$. This holds relative to every classical oracle. Consequently there is a classical oracle for which the inclusion asked for in PC-9985 fails. An unrelativized positive answer would imply $\mathsf{QMA}(2)=\mathsf{QMA}$. The reduction does not establish an unrelativized separation.

Here flatness concerns Schmidt coefficients across the verifier's prescribed cut. The rank is arbitrary and unknown. In particular it is essential to control non-power-of-two ranks and coherent superpositions leaking outside the encoding.

## Construction

Use the amplification theorem of [Harrow and Montanaro, Theorem 9(2)](https://arxiv.org/pdf/1001.0017). For a polynomial exponent we can obtain a two-proof verifier with both errors at most two to the negative exponent, with polynomial overhead. The construction uses the original verifier as a subroutine and relativizes to classical query gates.

Use three such verifiers on disjoint message pairs $(A_j,B_j)$ for the **same** instance. Put $p_0=0$. Choose the $j$th errors at most
$\epsilon_j=2^{-p_{j-1}-24}$ and let $p_j$ be its second message length, padded with ignored qubits to at least $p_{j-1}+24$. Upper polynomial bounds on lengths may be fixed successively in the uniform construction. There are only three compositions. Write $M_j$ for the acceptance effect on the pair and $M=M_1\otimes M_2\otimes M_3$.

For a joint logical message define four isometries $W_j$. In branch zero put all qubits on the left. In branch $j>0$ put **only** $B_j$ on the right and everything else on the left. Use equal-size padded spaces by filling unused slots with zeros. Attach the branch label to both sides. The encoding is $W=\frac12\sum_{j=0}^3 W_j$. Both its domain dimensions and the cut are fixed by the instance. Copying the computational branch label and controlled routing give a polynomial circuit. Run the inverse, reject if any initialized slot or label is not reset, and accept if all three tests accept. Thus the effect is $WMW^\dagger$ on the whole message space.

On YES take a tensor product of the three honest product messages. Every branch is a product across the prescribed cut. The flags are orthogonal locally on both sides, so the encoded state is exactly flat of rank four. Acceptance is at least $1-\sum_j\epsilon_j>2/3$.

## NO bound uniform in the rank

Let $v$ be an arbitrary unit logical vector and $w=M^{1/2}v$. Regard each $W_j w$ as a matrix $C_j$ across the physical cut. It has Frobenius norm at most one and rank at most $R_j=2^{p_j}$. For $j>0$ its largest singular value is at most $\sqrt{\epsilon_j}$. Indeed the overlap is tested against arbitrary unit product vectors across the branch cut. Restricting to the padded branch gives possibly subnormalized products across $B_j$ versus the rest. On these $M$ has expectation at most $\epsilon_j$ since $M\le M_j\otimes I$, and tracing out the other registers leaves a product with a possibly mixed first message. Apply Cauchy–Schwarz. The vector $v$ itself need not be a product.

For any normalized flat matrix $F$ of rank $r$, trace duality in both directions and the Frobenius bound give
$$
 |\langle F,C_j\rangle|\le\min(1,\sqrt{R_j/r},\sqrt{r\epsilon_j})
$$
with the third estimate omitted at zero. No block-diagonality of $F$ is used. Pick the first $j$ with $r\le 2^{12} R_j$, if it exists. Every earlier branch contributes at most $2^{-6}$ by the rank bound. Every later one contributes at most $2^{-6}$ by the operator norm bound. If no such $j$ exists all four are small. Hence
$$
 \|M^{1/2} W^\dagger F\|^2
 =\sup_{\|v\|=1}|\langle F,W M^{1/2}v\rangle|^2
 \le \tfrac14(1+3/64)^2=4489/16384<1/3 .
$$
Here the same letter denotes a vector and its matrix reshaping. The square root occurs only in the analysis. Permutations, flags and Hadamards do not require approximating the Schmidt spectrum. The strict gaps also absorb negligible circuit errors.

## Consequences

Apply the reduction to [Grewal, Mutreja and Tomer's classical oracle separation](https://arxiv.org/abs/2610.06760). This gives the claimed relativized counterexample. More generally any fixed power-of-two number $K$ of branches works with $K-1$ amplifications and 12 replaced by a sufficiently large constant $b$, 24 by $2b$. Soundness is at most $(1+(K-1)2^{-b/2})^2/K$. This gives arbitrarily small **constant** error. Allowing the number of nested amplifications to grow need not preserve polynomial size.

The question in [Della Schiava and Mataraarachchi](https://arxiv.org/abs/2609.39668) allows every flat pure state. The proof above bounds all of them without assuming that a verifier can certify flatness or the rank.
