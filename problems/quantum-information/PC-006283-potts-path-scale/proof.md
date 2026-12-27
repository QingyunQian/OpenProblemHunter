# PC-6283 · Classical additive approximation throughout the physical integer Potts region

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** Fix an integer $q\ge3$. Allow arbitrary rational edge weights $v_e\ge-1$, including mixtures of ferro- and antiferromagnetic edges. For the given planar medial sweep with blocks $T_1,\ldots,T_m$, a randomized classical algorithm estimates $Z_G$ with error at most
$$
  \epsilon q^{|V|/2}\prod_j\|\rho(T_j)\|_2
$$
with probability at least $1-\delta$. Here $\rho$ is the Hermitian Temperley–Lieb path model and the norms are full operator norms. The cost is polynomial in the input length $n$, $1/\epsilon$, $\log(1/\delta)$ and $q^w$, where $w$ bounds the number of active spin positions in any one block (including temporary ones). Thus the entire integer physical region is classically tractable at the elementary scale, and also at the grouped scale for logarithmic width. This includes arbitrary common weights in the stated range. It leaves superlogarithmic block widths and the general parameter classification open.

## Norm-preserving change of basis model

Set $d=\sqrt q$. Use a rooted graph with positive weights $\lambda$ satisfying $\sum_{b\sim a}\lambda_b=d\lambda_a$. The usual path graph starts at its endpoint, with weights $1,d,d^2-1,\ldots$ continued by this recurrence, stopping before the first zero for $q=3$. A basis at width $k$ consists of all length-$k$ paths starting at the root. A cup at path vertex $a$ inserts $a,b,a$ in place of $a$ with coefficient $\sqrt{\lambda_b/\lambda_a}$ for each neighbor $b$. A cap is its adjoint. A closed loop contributes $d$ by the recurrence, and straightening a bent strand multiplies reciprocal factors. These facts give the planar diagram rules by composing and removing adjacent extrema. Write $E_i$ for a local cap followed by its cup on strands $i,i+1$, starting at 1. The two crossing rules are
$$
   X_i(v)=E_i+(v/d)I \quad(i\ \text{odd}),\qquad
   X_i(v)=I+(v/d)E_i \quad(i\ \text{even}).
$$
The scalar for the closed sweep is $Z_G/d^{|V|}$. Indeed smoothing according to an edge subset $F$ gives weight $\prod_{e\in F}(v_e/d)$ and $2c(F)-|V|+|F|$ boundary loops by Euler characteristic of the planar ribbon neighborhood, including isolated vertices. We use the conversion factor in the Commons statement.

Replace the path graph by a **star** rooted at the center, of weight $d$, with $q$ leaves of weight 1. Every block retains the same full norm, even a rectangular block changing the number of strands. To see this, close the $k$ input strands of $(T^\dagger T)^r$ on the right. Its common scalar in either model is
$$
 \sum_{p:\,|p|=k}\frac{\lambda_{p_k}}{\lambda_{p_0}}
 \langle p|(\rho(T)^\dagger\rho(T))^r|p\rangle.
$$
The nested closing cups and caps force equal input and output paths, with their factors telescoping along $p$. The scalar is model-independent since closed loops evaluate identically. At fixed $k$ all these trace weights are strictly positive and finite. The $1/(2r)$ power therefore tends to $\|\rho(T)\|_2$ in both models. This proof uses the full path spaces, with no projection onto a special code. If the scale is taken on all starting vertices one may apply the same argument at each root.

An even-width star path is simply a string of spin labels at its odd vertices. At an odd crossing $E_i$ is the all-ones matrix divided by $d$ on one spin. At an even crossing it is $d$ times the diagonal equality projector on neighboring spins. The first crossing has entries $(1+v\,{\bf1}_{a=b})/d$, the second has diagonal entries $1+v\,{\bf1}_{a=b}$. All entries of cups and caps are also nonnegative. Thus every block in the new model is entrywise nonnegative, even for negative physical weights. Each block acts on its active labels and transports the rest unchanged, up to index shifts. No global width bound is needed. The local matrix $M_j$ after stripping identity wires has the same norm.

## Two-way sampling with no inverse spectral gap cost

We give a finite-bit version of the nonnegative-matrix sampling principle of Stahlke. Each elementary matrix is rational up to a common positive scalar (a power of $q^{1/4}$). Strip and retain those factors for final rescaling. Local multiplication produces rational matrices with polynomial bit size by clearing a common denominator per step. If any block is zero return zero.

For each remaining matrix $M$ choose a rational $s$ satisfying
$\|M\|_2<s\le (1+1/m)\|M\|_2$. Bisection with the positive definiteness test on $s^2 I-M^tM$ suffices, starting with a positive largest-entry lower bound and a strict upper bound from the dimensions. Define positive vectors exactly by
$$
 \binom{u}{v}=\left(I-\frac1s\begin{pmatrix}0&M\\M^t&0\end{pmatrix}\right)^{-1}\mathbf{1}.
$$
The converging matrix series gives positivity, $Mv\le su$ and $M^tu\le sv$. Rational elimination costs polynomial time, with determinant bounds on all bit lengths. No leading singular vector needs to be separated from the others.

For local input $a$ and output $b$ define forward and backward probabilities
$$
 P(b|a)=M_{ba}u_b/(sv_a),\qquad Q(a|b)=M_{ba}v_a/(su_b).
$$
Unused probability kills the sample. Sample in a fair mixture of a forward sweep and a backward sweep from the respective empty endpoints. On any completed path $\gamma$, both full probabilities $P_\gamma,Q_\gamma$ are computable as products. Output
$$
 Y=\frac{2\prod_j M_{j,b_ja_j}/s_j}{P_\gamma+Q_\gamma}
$$
where the numerator means $2\prod_j(M_{j,b_ja_j}/s_j)$. On failure output zero. The product inside the numerator is $\sqrt{P_\gamma Q_\gamma}$, hence $0\le Y\le1$. Summing over paths proves that the mean times $\prod s_j$ is the desired contraction. Since $\prod s_j\le e\prod\|M_j\|_2$, Hoeffding's bound requires only $O(\epsilon^{-2}\log(2/\delta))$ independent trials. Restore the stripped factors and the graph conversion. Rational categorical draws by rejection from the next power of two have failure per attempt at most $1/2$. Capping attempts at $\lceil\log_2(2m\,N/\delta)\rceil$ per draw for $N$ trials costs at most $\delta/2$ total extra failure probability, with the remaining half allocated to concentration. Algebraic output can be retained exactly.

A consequence is that BQP-hardness in this region and at these widths under usual efficient classical promise reductions would imply BQP = BPP. This additive result gives no relative approximation when the normalized signal is small.
