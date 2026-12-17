# Sharing partners under a one-sided marginal condition

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

Partial result for [Physics Commons PC-90138](https://github.com/OpenRSI-Foundation/physics-commons/issues/1730). The target is Conjecture 1 of [Dong et al.](https://arxiv.org/pdf/2612.20358). The proof below uses their Theorem 5 for a fixed matching. The new step compresses **all** incident edges into one edge per input qubit under a condition on the smaller marginal. No condition on the bigger side or on the positive-concurrence graph is needed.

## Result

Let $\rho$ be a state of $m+n$ qubits, with $2\le m\le n$, and put
$$
r_i=\Big(\sum_{j=1}^n C(\rho_{A_iB_j})^2\Big)^{1/2},\qquad y=\sum_i r_i^2,\qquad P=\mathrm{Tr}\,\rho_A^2.
$$
Here $C$ is two-qubit concurrence. The state may be mixed. Write $A=XQ$ with $Q=A_m$ a single qubit. Use any fixed product basis of the other $m-1$ qubits. Define subnormalized two-by-two matrices $R_x=\langle x|\rho_A|x\rangle$ for $x\in\{0,1\}^{m-1}$.

**Theorem.** If $\rho_A=\sum_x |x\rangle\langle x|\otimes R_x$, then $y\le U_m(P)$, where $U_m$ is the symmetric paired maximum in PC-90138. The blocks may have different eigenbases. For $m=2$ this covers any marginal classical on just one qubit. It also includes every locally diagonal marginal for all $m$. The bound is sharp as a function of $P$ in this class, since all the symmetric paired optimizers have diagonal marginal. The block estimate below also gives a test for states with arbitrary off-diagonal blocks, including entangled smaller marginals.

## 1. A row estimate that allows arbitrary sharing

For a qubit $a$ and a register of qubits $B$, the [Osborne–Verstraete monogamy inequality](https://arxiv.org/pdf/quant-ph/0502176) gives
$$
\|(C(a:B_j))_j\|_2\le 2\sqrt{\det \omega_a}.
$$
For a mixed state this follows also by purifying with extra qubits and dropping their nonnegative terms. For an ensemble of unnormalized positive operators $\omega_\ell$ summing to $\omega$, convexity of [two-qubit concurrence](https://arxiv.org/pdf/quant-ph/9709029), componentwise monotonicity of the Euclidean norm on the nonnegative cone, and the triangle inequality give
$$
\|(C(a:B_j))_j\|_2\le 2\sum_\ell\sqrt{\det (\omega_\ell)_a}.
\tag{1}
$$
The right side uses the unnormalized marginal, so the weights are already included. Zero outcomes contribute zero. An ensemble may be obtained by measuring any part of $A$ other than $a$ and forgetting the result. Each row can use a different measurement because each inequality concerns the original reduced states.

Use $f(S,T)=\mathrm{Tr}\sqrt{\sqrt S T\sqrt S}$ for root fidelity, with no normalization. Define $x_b(z)$ by inserting bit $b$ at position $i$ into the other $m-2$ flag bits $z$. For every marginal, even one with off-diagonal blocks, we have
$$
r_m\le b_m=2\sum_x\sqrt{\det R_x},\qquad
r_i\le b_i=2\sum_z f(R_{x_0(z)},R_{x_1(z)})\quad(i<m).
\tag{2}
$$
The first estimate uses (1) after reading all flags. For the second, read all flags except $i$. For each fixed result $z$ let $S,T$ denote the corresponding two diagonal blocks. Measure $Q$ in a basis $u_k$ depending on $z$. The conditional qubit $A_i$ has diagonal entries $s_k=\langle u_k|S|u_k\rangle$, $t_k=\langle u_k|T|u_k\rangle$. Its determinant is at most $s_kt_k$, regardless of the conditional coherence.

For positive definite blocks take an eigenbasis of $M=S^{-1/2}(\sqrt S T\sqrt S)^{1/2}S^{-1/2}$. Then $MSM=T$, so $t_k=m_k^2s_k$ and $\sum_k\sqrt{s_kt_k}=\mathrm{Tr}(MS)=f(S,T)$. This is the fidelity measurement construction of [Fuchs and Caves](https://arxiv.org/pdf/quant-ph/9604001). For singular blocks choose the basis for $S+\epsilon I,T+\epsilon I$. It bounds the original sum above by the regularized fidelity. Continuity as $\epsilon$ decreases to zero proves (2).

## 2. One simultaneous comparison state

Write $q_{x0}\ge q_{x1}$ for the eigenvalues of each $R_x$. Then $\sum q=1$. Direct expansion gives
$$
f(S,T)^2=\mathrm{Tr}(ST)+2\sqrt{\det S\det T}
\le(\sqrt{s_0t_0}+\sqrt{s_1t_1})^2
$$
where now $s_0,s_1$ and $t_0,t_1$ denote decreasing eigenvalues. In the eigenbases the squared overlap matrix is doubly stochastic, proving the trace inequality by the two-term rearrangement. The order within each block is chosen once and works on every incident edge of the cube.

Form the paired state $|\phi(q)\rangle=\sum_v\sqrt{q_v}|v\rangle_A|v\rangle_{B_1\ldots B_m}|0\ldots0\rangle_{B_{\rm rest}}$. Its $i$th matched concurrence is
$$
c_i(q)=2\sum_{v:v_i=0}\sqrt{q_v q_{v\oplus e_i}}
$$
by tracing out the other pairs and using the two-by-two block supported on $00,11$. Thus (2) yields $r_i\le b_i\le c_i(q)$ simultaneously, with $b_m=c_m(q)$. When the marginal is block diagonal, $\sum_v q_v^2=P$. Applying Dong et al., Theorem 5, to this **one** comparison state proves
$$
y\le\sum_i b_i^2\le\sum_i c_i(q)^2\le U_m(P).
$$
This allows correlated spectral weights rather than only products of independent two-qubit pairs. If two adjacent blocks do not commute, the corresponding trace inequality is strict. Hence equality forces commutation along every cube edge, although a degenerate separating block need not enforce a common eigenbasis globally.

## 3. Coherent extensions and a check using the marginal only

In the general case $P_0=\sum_v q_v^2=P-\sum_{x\ne x'}\|\rho_A[x,x']\|_F^2$. One cannot simply substitute $P_0$ for $P$. Let $q_a$ be maximal. Along $q(t)=(1-t)q+t e_a$, purity is
$$
P_0+2(q_a-P_0)t+(1+P_0-2q_a)t^2.
$$
It increases to one, since $q_a\ge P_0$ and the quadratic coefficient is $\|q-e_a\|^2$. Take the root in $[0,1]$ giving $P$ (use zero if $P=P_0$). Each $c_i(q(t))\ge(1-t)c_i(q)$. Two sufficient tests for the conjectured bound are therefore
$$
\sum_i b_i^2\le\sum_i c_i(q(t))^2
\quad\text{or}\quad
\sum_i b_i^2\le 2m(1-P^{1/m}).
\tag{3}
$$
The second benchmark is achieved by a product of $m$ equally entangled pairs of local purity $P^{1/m}$. Neither test entails optimizing over all global states. The first test holds on a relative open neighborhood of any block-diagonal marginal with a noncommuting adjacent pair. Indeed it has strict slack there, and the root tends to zero continuously even when the maximizing index changes. This extends the result to coherent perturbations at every system size.

For an explicit entangled $A$ marginal at $m=2$, set $u=|00\rangle$, $v=(3|10\rangle+4|11\rangle)/5$ and
$$
R=\tfrac7{80}I+\tfrac{13}{40}(uu^\dagger+vv^\dagger)+\tfrac15(uv^\dagger+vu^\dagger).
$$
It is full rank, while the $01,10$ principal minor after partial transpose is $-1233/160000$. Yet $P=697/1600$ and $\sum b_i^2=13071/10000 < 4(1-\sqrt{P})$. Every extension to any $n\ge2$ passes. All inequalities are strict, so this gives a full-dimensional neighborhood with negative partial transpose.

## 4. All edges active at unbounded Schmidt rank

For $0<p<1/m$, use the normalized pure state
$$
\sqrt{1-mp}|0^m0^n\rangle+
\sqrt p\sum_{i=1}^m|e_i\rangle_A\sum_{j=1}^n W_{ij}|e_j\rangle_B
$$
where $e_i$ denotes a one-excitation string and $W$ consists of the first $m$ rows of a normalized Fourier matrix of size $n$. Its smaller marginal is diagonal with rank $m+1$. For each pair the reduced state has coherence of modulus $\sqrt{(1-mp)p/n}$ between $00$ and $11$, zero coherence between $01$ and $10$, and populations $(m-1)p/n$ and $(n-1)p/n$ on those latter two levels. Therefore
$$
C_{ij}=2\max\{0,\sqrt{(1-mp)p/n}-p\sqrt{(m-1)(n-1)}/n\}.
$$
Taking $p=1/(4m)$ makes all $mn$ edges positive. The sum here is $n$ times a full matching score. Arbitrarily small positive weights on the remaining basis strings of $A$, paired with orthogonal unused vectors on $B$ and followed by normalization, give full Schmidt rank with all edges still positive by continuity. This illustrates why a matching of the original state alone is insufficient.

The proof leaves arbitrary coherent marginals failing (3) open. A failed test gives no evidence of violation. Text CC BY 4.0. Original code Apache-2.0. OpenAI Codex assisted with derivation, checks and writing.
