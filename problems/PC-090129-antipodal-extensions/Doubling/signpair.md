# A single sign pair suffices in order eight

**Theorem.** Let an order-eight complex Hadamard have two rows or two columns whose entrywise ratio takes only two values. After normalization, a row permutation and row phases can give an antipodal spectrum.

This extends the scope of the [doubling proof](proof.md). We use its §§1–3 and 5, including transpose and monomial invariance. Only existence is claimed in the present extension.

## 1. Complementary frames

By orthogonality the two values are opposite and occur four times each. Transpose if necessary. After dephasing and reordering, take the first two rows to be all ones and four ones followed by four minus ones. Each half of each remaining row has sum zero. Express the halves in the common orthogonal basis

$$
u_0=(1,1,-1,-1),\quad u_1=(1,-1,1,-1),\quad u_2=(1,-1,-1,1)
$$

of the zero-sum space. Write $X,Y$ for the two $6\times3$ arrays of coefficients. Every row of each has norm one. Moreover

$$
XX^*+YY^*=2I_6,\qquad X^*X=Y^*Y=2I_3.
$$

Indeed the first identity is row orthogonality and the square matrix $[X\ Y]/\sqrt2$ is then unitary. For a row $v$, the entries of $\sum v_i u_i$ all have modulus one. Expanding the squared moduli and using $u_i u_j=u_k$ pointwise for distinct indices gives $\operatorname{Re}(v_i\bar v_j)=0$ for all $i\ne j$. Each row therefore has one or two nonzero coordinates. Call these rows pure and mixed, respectively. Each mixed row has relative phase $\pm i$.

Suppose two rows of $X$ are parallel. After rephasing they coincide, and their $Y$ rows are negatives by the first identity. All other rows of each frame are orthogonal to these two, since the sum of squared overlaps with any unit vector is two. If the common row in either frame is mixed on coordinates $i,j$, an orthogonal row must be supported on the remaining coordinate or on the perpendicular line in the $ij$ plane. Each line occurs twice by the same overlap count. Parallel pairs in one frame are parallel in the other with opposite proportionality factors. Thus including the first two rows we have four twin pairs, giving a doubling. If both common rows are pure, group the four columns in each half into pairs having equal sign in that pure character. On each such pair the first two and the two parallel rows have equal entries. The other four rows have opposite entries, by orthogonality to the constant vector and the pure character in that half. This is a doubling after transposition. Both cases follow from §5 of the doubling proof.

## 2. The support graph when no rows are parallel

Treat each mixed support $ij$ as an edge on three coordinate vertices. Its multiplicity is at least two by orthogonality of columns. Each vertex meets an edge, since a column supported only on pure rows would require two parallel rows. Hence there are two or three distinct edges.

With two edges, label the coordinates along the path $0,1,2$. At least three rows are incident to each end, counting a pure end row as incident. This follows from column squared norm two and the presence of mixed entries. The two groups are disjoint, so each has exactly three rows. Each group contains a pure end row. Indeed, in an end group the end and middle columns have squared norms two and one. By row phases and a phase on the middle column they are real. Normalize the end column by $\sqrt2$ and complete the two columns to a real orthogonal matrix. The squared entry of the third column in each row equals that of the normalized end column, since the original row has norm one. Orthogonality of those two columns partitions the normalized end squares into two sets of sum $1/2$. With three entries some square is $1/2$, giving the claimed pure row. The two remaining rows of each group are an orthonormal basis on the corresponding edge, by the column norms and orthogonality after removing the pure row.

With three edges there are two rows per edge and no pure rows. Orient the edges cyclically $i\to i+1$ modulo three. On each edge let $t$ be the sum of squared moduli at its tail. Column norms force the same $t$ for every edge. If $t=1$, the two rows per edge are orthogonal. If $t\ne1$, the two rows per edge, after row phases, are

$$
 c e_i \pm i s e_{i+1},\qquad c,s>0,\quad c^2+s^2=1,\quad 2c^2=t .
$$

In fact if the two tail squares are $p,q$ then column orthogonality gives $p(1-p)=q(1-q)$ and opposite relative phases. Thus $p=q$ or $p+q=1$.

## 3. Recovering the second frame

Off-diagonal inner products in $Y$ are negatives of those in $X$. The counts of orthogonal partners therefore agree. In the path case the pure rows have three partners each and the mixed rows have two. In the three-edge cases each row has one partner for $t=1$ and none for $t\ne1$. Thus the case is determined in both frames. For the path the pure rows and edge groups are identified by orthogonality. For three edges with $t=1$ the pairs are the orthogonal pairs. For $t\ne1$ use the product of the three cyclic inner products of a triple of rows. It is nonzero purely imaginary for rows on three different edges, since each overlap is purely imaginary in the displayed phases. It is real for rows on just two edges, since the internal overlap is real and the other two are purely imaginary. This product is unchanged by row rephasing and changes sign between frames. Two rows share an edge precisely when no triple containing them gives a purely imaginary product. Thus even in this case both frames give the same pairing.

For a fixed $X$ we exhibit a model $Y_0$ satisfying $Y_0Y_0^*=2I-XX^*$. Necessarily $Y=Y_0 T$ for a unitary $T$ by equality of Gram matrices. In the path case split the rows into two orthonormal triples by grouping each mixed pair with the pure row on the opposite end. Set $Y_0=X$ on one triple and $Y_0=-X$ on the other. In the three-edge case with $t=1$, phase each row to be real at its tail and imaginary at its head and set $Y_0=\bar X$. The inner products between different edges are purely imaginary and those within an edge vanish. In the last case take the model rows $s e_i\mp i c e_{i+1}$. Internal overlaps change sign, and overlaps on consecutive edges change from $\pm i sc$ to $\mp i cs$ as required.

Permute the coordinates of $Y$ to align corresponding support groups. In the path case $T$ preserves the two pure lines. In the three-edge cases it preserves the coordinate planes spanned by each pair, hence their intersections. Thus $T$ is diagonal. Relative phases on each mixed edge force its diagonal entries to agree up to signs. The graph is connected, so only coordinate signs and one common phase remain. Permutations of the four physical columns act on $(u_0,u_1,u_2)$ by arbitrary coordinate permutations and sign patterns of product one. Indeed the four column vectors are precisely the sign triples of product one. An overall sign is absorbed into the common phase. These permutations leave the first two rows unchanged.

In the path case $Y$ now equals $X$ up to the common phase and the signs constant on each orthonormal triple. To handle the common phase, the two special rows require attention. They have right-half ratios $1,-1$, whereas the other rows have ratios $\lambda,-\lambda$. This leaves a separate phase on the special rows. We handle this case below along with the other two families.

## 4. Exact tests for the three remaining forms

Keep the initial two rows as in §1. In the formulas below take $p=u_i,q=u_{i+1},r=u_{i+2}$ with indices modulo three. Products and powers within a half are entrywise. A scalar $z_i=e^{i\theta_i}$ satisfies

$$
p z_i^{pq}=(\cos\theta_i)p+\mathrm i(\sin\theta_i)q,\qquad q z_i^{pq}=\mathrm i[(\sin\theta_i)p-\mathrm i(\cos\theta_i)q].
$$

Thus any orthogonal mixed pair on the edge has these two rows up to phases, since its second line is the orthogonal complement of the first. Let $\lambda$ be an arbitrary common phase. Append the following rows in increasing $i$ order.

* Mode 0, three edges with $t=1$. For $i=0,1,2$ append $(p z_i^{pq},\lambda p z_i^{-pq})$ and $(q z_i^{pq},-\lambda q z_i^{-pq})$. The minus sign results from multiplying the second row and its conjugate-model partner both by $\mathrm i$.
* Mode 1, three edges with $t\ne1$. For $i=0,1,2$ use the same $z=e^{i\theta}$ with $(\cos\theta,\sin\theta)=(c,s)$. For $e=1,-1$ append $(p z^{e pq}, e\lambda q z^{e pq})$. The second half follows from $s p-e\mathrm i c q=-e\mathrm i q z^{e pq}$, with the common factor $-\mathrm i$ absorbed in $\lambda$.
* Mode 2, the path. For $i=0,1$ and $v=p z_i^{pq},q z_i^{pq},r$ in that order append $(v,(-1)^i\lambda v)$.

Use the respective row orders $02436157$, $02341756$ and $01253746$ (digits are original zero-based row indices read from left to right). Run **python3 -BIS signpair.py**. The [exact verifier](signpair.py) applies the Laurent coefficient comparisons of §4 of the doubling proof, now scanning all 35 complementary quartet splits. The [transcript](signpair.txt) shows that the passing splits cover all 56 triples in each case.

Here is why triple coverage suffices. Under the nonvanishing assumption the integers $d_i$ of §2 of the doubling proof sum to three. On a rotating opposite pair the polynomial has degree at most two, so $0\le d_i+d_j\le2$ for every pair. A negative $d_i$ would force each other value to be at least $-d_i$, giving a sum at least six. A value two would force all others to be zero. Thus exactly three values are one and the others are zero. Some passing quartet contains those three indices. Its winding would be three, contradicting the equal-modulus conclusion of §3 of the doubling proof. This completes the single-pair theorem.
