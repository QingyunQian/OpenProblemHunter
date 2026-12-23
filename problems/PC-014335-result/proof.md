# Eliminating all Y letters at constant normalized gap by a single commuting code penalty

[PC-14335](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14335)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The constant-gap normalized XZ problem is equivalent under deterministic gap-preserving reductions to the corresponding problem allowing every Hermitian Pauli string. This holds separately for lists and for samplers, without a locality assumption. We also give a randomized sampler-to-list reduction. This isolates the Pauli norm obstacle and does not prove QMA-hardness.

## Argument

Use the normalization in PC-14335. Arbitrarily many Y letters may occur in one input term. We avoid a separate penalty for each such letter. The background includes the Pauli-weight issue discussed in [Natarajan and Nirkhe](https://arxiv.org/abs/2403.13084) and the different projector setting of [probabilistically checking quantum proofs](https://arxiv.org/abs/2606.09588).

### One realification

Include one extra qubit. For each signed Pauli leave a real string unchanged with identity on the new qubit, and tensor an imaginary string with Y there. This preserves total absolute weight. The two Y sectors are H and its complex conjugate, so the minimum is unchanged. Every new signed string is real and hence expressible as $\pm X(a)Z(b)$ with $a\cdot b=0$ modulo two, although supports can overlap. Write n for the new qubit count.

### Lifting without overlap

Make a binary matrix G whose columns are all $e_i$ and $e_i+e_j$ for $i<j$ in n dimensions. Use one qubit per column. Encode a computational word x by the uniform superposition of y satisfying $Gy=x$. This is precisely the common +1 space of all $X(h)$ with $Gh=0$.

The logical Z part lifts to $Z(G^Tb)$. For the X part choose a vector u with $Gu=a$ supported entirely on columns orthogonal to b. Use singleton columns on the support of a outside b. Pair up the remaining positions, possible since their number is even, and use one pair column per pair. Now $X(u)Z(G^Tb)$ is a single permitted XZ string. It commutes with every check and acts with exactly the desired phase and shift on the code. All these operations are polynomial time, on individual sampled strings if required. Denote the lift by T. Its norm is at most one on the **whole** enlarged space by the original weight bound.

### One penalty with constant spectral separation

Let S be an average of $X(h)$ checks. For sampler input use a uniform vector of the kernel, sampling in a basis. This is the code projector. For list input we require only that S be one on the code and at most $1/4$ on its orthogonal complement. Here is a deterministic polynomial-size construction. Let l be the kernel dimension. For l zero use identity. Otherwise choose a field of size $q=2^j\ge4l$ minimal, and for each pair of field elements x,y take the binary kernel coefficients
$$
 (\operatorname{Tr}_{q/2}(y x^i))_{0\le i<l}.
$$
The field can be built by testing monic polynomials of logarithmic degree by trial division. On a nontrivial character of the kernel the average over y vanishes unless x is a root of the nonzero binary coefficient polynomial of that character. This uses the nonzero field trace (its polynomial degree is below q) and multiplication by a nonzero field element being bijective. At most $l-1$ roots occur. Simultaneous diagonalization of the commuting checks proves the claimed bound.

Output
$$
 H_{\rm out}=\tfrac14 T-\tfrac34 S.
$$
Its coefficient budget is at most one, and its minimum on the code is $\lambda_{\min}(H)/4-3/4\le-1/2$. Off the code all energies are at least $-1/4-3/16=-7/16$. Thus the global minimum is the displayed affine expression, even for frustrated input. For a sampler, branch with probabilities $1/4,3/4$ and keep null outputs in the first branch. For a list, include the explicit weighted checks including any identity term. The reverse reduction is inclusion. The overhead in sites is quadratic and the loss in gap is exactly four. Unlike splitting long strings into local interactions, this claim concerns unbounded support.

Finally the sampler promise with constant gap g reduces by random sampling to an explicit list with probability at least $2/3$. Averages of $O((n+1)/g^2)$ independent signed strings (zeros for nulls) differ in operator norm from their mean by at most $g/4$ by matrix Hoeffding for centered self-adjoint matrices of norm at most two, with dimension prefactor $2^n$. Shift both thresholds inward. This last observation gives no deterministic conversion of arbitrary sampler descriptions into explicit lists.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
