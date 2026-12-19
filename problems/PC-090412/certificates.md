# Order-eight charge ranks in a hypothetical seven-qubit dimension-25 code

Qingyun Qian and Huai-Ming Yu · Partial result for PC-90412

## Claim and dependency

Assume the order-eight conclusions of Chucheng Xiang, [Seven-qubit error detection, v2](https://aixiv.online/pdf/2612.07093), Section 8.1, Table 2 and Proposition 8.1. In particular we use purity, the three canonical signatures, and ranks three on the four charges of the smaller parity side. We do not require the detailed list of 84 profiles in that paper.

For a signature $a$, use the phase $\exp(2\pi i\,a\cdot x/8)$ on a binary word $x$ and write $d_t$ for the code rank in phase sector $t=0,\ldots,7$. Under the above assumptions, three representatives remain after the exclusions here.

| Signature | Remaining rank tuple up to equivalence | Charge of rank four |
|---|---|---|
|1122444|33333433|5|
|1222344|33333433|5|
|1223444|33333343|6|

In each case $2t_*=\sum_i a_i\bmod 8$ for the exceptional charge $t_*$. The necessary character of the generator, after removing the phase at $t_*$, is therefore that of three regular representations plus one trivial representation. In particular every nonidentity power of this adjusted generator has code trace one. This is a constraint on the logical action, with no assertion that any of the three cases exists.

## Why the enumeration covers the cases

The rank-12 side occupies the even charges for the first two signatures and the odd charges for the third. The other four ranks sum to 13. Deleting a site $i$ of odd exponent leaves eight basis words per charge. This can also be counted directly with the function `fibre`. The isometries for its two bit values have orthogonal ranges by pure detection. Thus
$$d_t+d_{t+a_i}\le N_{i,t},$$
where $N_{i,t}$ counts the remaining words of charge $t$. Each unknown rank is at most five. Enumerating from zero through five and checking this inequality for every site gives 32 tuples per signature before equivalence. Flipping an exponent-four bit shifts all charges by four. Complementing all bits sends $t$ to $\sum_i a_i-t$. Both operations preserve the problem and act on the same signature's charge decomposition. Selecting the lexicographically least tuple under these operations gives 12 representatives per signature. The 36 cases deliberately include profiles that could already fail other tests in the cited work.

## Moment construction

Use a hypothetical pure projector $P$. Average it and its second moments over independent local diagonal phases, permutations of positions of equal exponent, even flips of exponent-four bits, and complex conjugation. Each transformation preserves the rank tuple and detection. Only moments are averaged. No symmetry of the individual projector under these extra transformations is needed.

The variables are $x_0=1$, first moments $\mu_x=\mathbb E P_{xx}$, and real moments
$$V(x,y,z,w)=\mathbb E[P_{xy}P_{zw}].$$
Each has absolute value at most one. The latter vanishes unless the two entries preserve their respective charges and the coordinatewise integer sums satisfy $x+z=y+w$. For binary words the latter is equivalent to equality of both XOR and AND. Exchange of factors and simultaneous transposition preserve the expectation. The code uses orbit representatives and zero as the sentinel for a vanishing second moment. The constant index is used separately when assembling affine rows.

Put $h_{xy}=\mathbb E|P_{xy}|^2$, $g_{xy}=\mathbb E[P_{xx}P_{yy}]$. The linear constraints follow from the following identities and inequalities.

* Diagonal entries of $P^2=P$ and $PZ_iP=0$ give total row mass $\mu_x$ and mass $\mu_x/2$ for columns with bit $i$ equal to one. The $(x,x\oplus e_i)$ entry of the compression of the matrix unit taking bit $1-x_i$ to $x_i$ gives the vanishing row sum of $V(x,y,y\oplus e_i,x\oplus e_i)$ over $y_i=x_i$.
* Each charge projector has trace $d_t$ and half that trace at either value of any bit. Multiply by $P_{xx}$ before averaging to obtain the lifted trace equations.
* Principal minors give $0\le h_{xy}\le g_{xy}$. For a deleted site $i$ put $L_b=2\langle b|P|b\rangle$ on its complement. These are orthogonal projections with orthogonal ranges. Thus $Q=I-L_0-L_1$ is a projection. Its nonnegative diagonal can be multiplied by any $P_{yy}\ge0$. Both $Q$ and $I-Q$ have nonnegative principal minors of size two.
* The charge-$t$ block of $Q$ has rank $N_{i,t}-d_t-d_{t+a_i}$. If this is at most one, **all** its two-by-two minors vanish, including off-diagonal minors. An example of a resulting equation is $\mathbb E[Q_{xz}Q_{yw}-Q_{xw}Q_{yz}]=0$.

The positive semidefinite matrices consist of principal blocks of
$$
\mathbb E[P\otimes P],\quad
\mathbb E[P\otimes\bar P],\quad
\mathbb E[\operatorname{vec}(P)\operatorname{vec}(P)^\dagger],
$$
and, for $(A,B)=(L_0,Q),(L_1,Q),(Q,Q)$, of
$\mathbb E[A\otimes B]$ and $\mathbb E[A\otimes\bar B]$ on the remaining qubits. For example the rows and columns indexed by $(x,y),(z,w)$ in the last family have entries $\mathbb E[A_{xz}B_{wy}]$. The proof only needs the blocks included in the verifier. Dropping a principal block weakens the test. Individual matrix entries are integer linear forms in the moments because the only rescaling here is by two. Only the constraints used in the 33 certificates are needed for replay.

## Integer contradiction and reproducibility

The model has the form $Ax=0$, $Bx\le0$, $G_j(x)\succeq0$. The certificate supplies signed integers $u$, nonnegative integers $v$, and integer factors $L_j$. The verifier expands
$$
r\cdot x=u^T Ax+v^T Bx-\sum_j\langle L_j^TL_j,G_j(x)\rangle\le0.
$$
It checks $r_0>\sum_{k\ne0}|r_k|$, which implies strict positivity for every admissible moment vector. This proof tolerates an imperfect dual fit. Matrix products of the certificate factors and accumulation of residuals use arbitrary-precision integers. The solver is used only to find multipliers. Numerical feasibility by itself proves no existence claim.

On a remote CPU in this directory with Python 3.12, NumPy and SciPy, run

    python3 verify_all.py

Leave assertions enabled. No SCS installation is needed for replay. The generator additionally used SCS 3.4.0. Each line beginning with EXACT gives the signature, rank tuple, constant coefficient, and sum of the other absolute coefficients. The [saved replay](verified.txt) checks 33 exclusions, verifies that precisely the listed representatives are left, and runs three numerical positive controls. The latter use dimension-eight spaces spanned by plus combinations of complementary basis words in one self-complementary charge. A one-bit flip changes charge and a single $Z$ interchanges the plus and minus combinations. These controls test construction of the constraints. The integer contradiction does not depend on numerical eigenvalue cutoffs.

The two main analytical inputs are separate. The [equal-spectrum theorem](proof.md) requires no order-eight hypothesis. The computation here addresses only the order-eight branch.
