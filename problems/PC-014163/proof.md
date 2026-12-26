# Entry-relative synthesis for sparse cores with dense Frobenius tails

Let $N=2^n$. Fix polynomials $K,B\ge1$. There is a uniform circuit generator and **one** language in $\mathrm{NP}^{O}$ that achieve inverse-polynomial diamond error for every unitary family satisfying
\[
 \sum_{ij:\ |U_{ij}|\le 1/K}|U_{ij}|^2\le B^2 . \tag{1}
\]
Polynomial time here includes dependence on $K,B$ and inverse accuracy. The circuit receives no list of large entries and no low-rank factorization. More strongly, Section 4 proves the same conclusion for a unitary within polynomial Frobenius distance of **any unknown polynomially row-and-column sparse matrix**, even when the small-entry condition (1) fails. Only polynomial bounds on degree and distance are needed.

## 1. Counting interface and coherent preparation

Use one tagged universal NP language: on an encoded polynomially time-bounded oracle computation with a unary clock, is there a certificate making it accept? Include the clock and witness length in unary. It handles single-entry bit queries, prefix feasibility, and hash-bucket existence for every deterministic entry predicate below. It does not call an NP subroutine inside a counted predicate.

Round the entries once to complex dyadics $V$ with Frobenius error $\le\epsilon/100$ using $n+O(\log(1/\epsilon))+O(1)$ accuracy bits including guard bits. Comparisons from now on are on those exact dyadics. For any implicit array of nonnegative integer weights of polynomial bit size computed in deterministic polynomial time with $O$, each prefix mass counts witnesses consisting of the remaining bits and an integer strictly below their weight. Use the Stockmeyer approximate counting algorithm with NP queries for multiplicative $1\pm\eta$ estimates, handling zero by existence. Use a common random tape for every possible prefix and conditioning label of the relevant lengths, with failure per query reduced by repetition to $2^{-c(n+\log(1/\epsilon)+1)}$ for sufficiently large $c$. There are at most exponentially many such labels with $O(n)$ bits here. By a union bound one tape is good **simultaneously**, with failure probability at most $\epsilon/100$. Random bits are generated internally by the uniform circuit, not advice.

With the tape fixed, compute the two child weights reversibly, rotate a fresh bit by the square roots of the normalized pair, and uncompute the estimates from the prefix. At zero parents choose any fixed rotation. A multiplicative estimate changes each nonzero normalized amplitude by a relative $O(\eta)$, so the rotation error is $O(\eta)$ in operator norm, including very unbalanced children. On zero branches use the same convention in the ideal circuit. Over $l$ bits the error in preparing the square-root distribution is $O(l\eta)$ plus gate synthesis precision. Conditional preparations keep the conditioning label, hence the isometry error is the maximum over labels. One can stop at a marginal prefix. In particular a row marginal needs no counting oracle inside another counting call. Squared dyadic magnitudes are made integers by a common shift.

## 2. Two block encodings

Split $V=S+R$ by placing magnitudes at least $1/(2K)$ in $S$. Use sufficient rounding precision for entry error below $1/(4K)$ as well. Then $\|R\|_F\le B+\epsilon/100$ by (1), and each row and column of $S$ has at most $D=16K^2$ entries by unitarity. A reversible prefix search lists each such row or column using $O(nD)$ existence queries by walking the pruned binary tree. This uses an entry comparison only. For a block encoding of $S/(2D)$ use two isometries with common labels $(i,j)$. On input $i$ superpose over $D$ slots of row $i$ and on $j$ over $D$ slots of column $j$. On real entries of the list put common-flag amplitudes $1/\sqrt D$ on the row side and $S_{ij}/(2\sqrt D)$ on the column side. Send unused norm to disjoint flags. Uncompute slot indices on common flags by looking up the entry in the list. The cross Gram matrix is as claimed.

For $R$ write $r_i^2=\sum_j|R_{ij}|^2$, $b^2=\sum_i r_i^2$. Take a fixed $C=2(B+1)$ and prepare
\[
 |i\rangle\mapsto \sum_j \bar R_{ij}/r_i\, |i,j,0\rangle,\qquad
 |j\rangle\mapsto \sum_i (r_i/C)\, |i,j,0\rangle+
 \sqrt{1-b^2/C^2}\,|\mathrm{junk}_j\rangle .
\]
Zero rows go entirely to a separate flag. The second map uses a rotation for $b/C$ and the marginal preparation above. If $b=0$ skip the common flag. The slack factor in $C$ keeps the rotation stable. The first map uses conditional preparation followed by the dyadic phase. Their cross Gram matrix is $R/C$. The row factor cancels exactly, even for exponentially small positive row norms.

Both Gram constructions are implemented by extending the two preparations to unitaries and composing the second with the inverse of the first on a common padded space. The clean-ancilla block of this composition is the cross Gram matrix. Select the two blocks with probabilities proportional to $2D,C$ and unprepare the selector, giving normalization $\alpha=2D+C$. Choose all isometry errors $O(\epsilon/(1000\alpha))$ by Section 1. The resulting block times $\alpha$ represents a matrix $W$ within $\epsilon/20$ of $U$ in operator norm, including rounding. There is no factor $\sqrt N$ from adding errors of separately synthesized columns.

## 3. Acting on unknown inputs

Hermitianize the block by selecting the block unitary and its inverse off-diagonally on a flag. This encodes
\[
 H(W)=\begin{pmatrix}0&W\\ W^\dagger&0\end{pmatrix}
\]
with normalization $\alpha$. Standard block-Hamiltonian simulation (qubitization, e.g. [Low and Chuang](https://arxiv.org/abs/1610.06546)) for time $\pi/2$ needs polynomially many queries in $\alpha$ and $\log(1/\epsilon)$, with clean-workspace isometry error chosen below $\epsilon/20$. The ideal evolution for $H(U)$ sends $|1\rangle|\psi\rangle$ to $-i|0\rangle U|\psi\rangle$. Duhamel bounds the simulation-target change by $(\pi/2)\|W-U\|$. These operator bounds tensor with any reference. Twice the isometry error bounds diamond distance after discarding workspace, and averaging over bad tapes costs at most $2\epsilon/100$. The total is below $\epsilon$ for $0<\epsilon\le 1/2$.

## 4. Variants and limits

For an entry-computable baseline with its **own supplied efficient block encoding** and polynomial residual Frobenius norm, subtract the baseline inside the deterministic dyadic predicate, then use only the residual construction and combine as above. This includes a polynomial-rank perturbation of a known efficiently encoded unitary with computable entries, since the residual has norm at most two. A dense reflection about the uniform vector already shows why dropping all small entries can have operator error two.

### Hidden core without even a support predicate

Suppose $\|U-S_0\|_F\le B$ for some unknown matrix with at most $d$ entries per row and column. Partition all nonzero rounded entries of $V$ into polynomially many dyadic bins $[a,2a)$. In each bin mark an entry if **either** its row or its column in that bin contains more than $2d$ entries. Assign the union of marked entries to $R$ and all others to $S$.

For each heavy row-bin at least half the entries are outside the support of $S_0$. Its total squared mass is at most eight times its off-support mass by the bin ratio. Summing first over row-bins, then analogously over column-bins, yields
\[
 \|R\|_F^2\le16\|V-S_0\|_F^2.
\]
Use $C=8(B+1)$. To list $S$ at a row, find up to $2d+1$ entries per bin by prefix search. If heavy, discard the bin. Otherwise test each surviving entry for column heaviness by an existence query for $2d+1$ distinct column entries. Analogous column listing works. Use $D$ equal to $2d$ times the number of bins.

The crucial point is that **marked membership has a positive NP certificate**. The weighted sets of Section 1 for $R$ now have NP predicates. Stockmeyer counting still uses only the same NP language. In each hash occupancy test ask for a primary string (unfixed index bits and the weight-counter bits) meeting the hash condition **and** a marking certificate. Hash only the primary string. The collision probabilities refer to the set of distinct primary strings because the occupancy question is existential. If using Cartesian powering to boost accuracy, include a separate certificate for each component, again outside the hash. Thus multiple proofs of heaviness do not reweight any amplitudes. Phase computation only uses the entry itself. No complement predicate is counted.

This removes the need to know anything about the core beyond the bounds, including its phases or its description complexity. For flat unitaries the mass left after removing any polynomial-degree support is still exponential. The unrestricted problem is open under this method.

### A different sufficient condition

A uniform polynomial bound $D_1$ on the absolute row and column sums also suffices, independently of the preceding promises. Round to error $O(\epsilon/N)$ per entry so these sums increase by at most one. For the two Gram maps use common components $\sqrt{|V_{ij}|/(D_1+2)}$ and the same amplitude times the entry phase. Fill the remaining norm with disjoint flags and use the prefix procedure to prepare the common components with a mass rotation. One may double the denominator for uniform slack and approximate moduli to $O(\epsilon/N)$ on a finer grid. This uses polynomial normalization, so Section 3 applies. This condition can permit a Frobenius-large tail. Conversely a single dense exceptional row need not have bounded absolute sum even though its Frobenius cost is at most one.
