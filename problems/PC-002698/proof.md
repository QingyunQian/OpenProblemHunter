# Fixed-width evaluation budgets for the 6 by 6 brick-wall Heisenberg snake

Figure 11 has comparable best errors at six and eight memory qubits. The data span less than a factor five, with no need to change width to reach the vicinity of the best reported error. The fixed-width statement applies to attained pairs in this window and does not assume that every intermediate accuracy was attained.

[Haghshenas et al., Secs. I and V and Fig. 11](https://arxiv.org/pdf/2107.01307) discuss direct classical simulation, costs, and the finite comparison. The approximate plotted range is as read in the review. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9717#issuecomment-8112492894).

## Answer and window

Yes, for the **refinement dependence** with bounded circuit memory and ordinary shot noise. The structured classical competitor can use the very same optimized blocks. At fixed square side $L$ its energy contraction takes
$$
 O((3L+5)4^q G)
$$
arithmetic operations, where $q$ counts memory qubits, and $G$ counts elementary gates plus site steps. A conventional random-Pauli energy estimate with sampling RMS error comparable to the variational error takes $\Theta(G/\epsilon^2)$ gate and site operations. These costs compare exactly the same variational states. Below I give a finite-window comparison that allows the memory to change, and a separate grouped-measurement limit. The result is about the dependence on accuracy. It does not establish cheaper wall time at each accuracy.

Take an open $L\times L$ square, $L\ge2$, $N=L^2$, $B=2L(L-1)$ bonds, $H=\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j$, spin $1/2$, and $\epsilon=(E-E_0)/|E_0|$. Use $0<\epsilon<1$. A normalized sequential brick-wall network has memory of dimension $D\le 2^q$. Append a fresh spin, apply its block of local gates, emit one spin and keep the memory. A narrower end block can be padded and unused wires left idle. Assume deterministic state preparation, with any residual memory decoupled at the end for a pure output. The argument works for a traced memory too. No variational optimization costs are charged to either evaluation.

## Internally factorized contraction

At a vertical cut of the *snake order* keep the following memory matrices.

1. The reduced density $R$ of the memory.
2. The partial contraction $C$ with the sum of all completed Hamiltonian terms inserted.
3. For each bond crossing the cut, three environments $P_{e,\alpha}$ with one $S^\alpha$ inserted at the earlier endpoint. Sharing a matrix for a common endpoint is optional.

At site $i$, write
$$
 T_O(M)={\rm Tr}_{\rm out}[(I\otimes O) U_i(M\otimes |0\rangle\langle0|)U_i^\dagger].
$$
Transfer $C$ by $T_I$ and add $\sum_{e\ {\rm closing},\alpha} T_{S^\alpha}(P_{e,\alpha})$. Transfer surviving lines by $T_I$, start new ones with $T_{S^\alpha}(R)$ and update $R$ last by $T_I$. Initialize $C=0$ with no lines. Taking the trace of the final $C$ gives $E$ by induction over bonds. A partial row has at most $L$ crossing vertical bonds in total (one per column) and one horizontal, hence at most $2+3(L+1)$ matrices. At the boundary between rows the same bound holds.

A two-qubit gate acts in groups of four rows of a $2D$ square array, then four columns. This takes $O(D^2)$ operations, not a dense matrix-matrix contraction. The output traces for several spin insertions reuse the same evolved array. Thus time has the claimed bound and working storage is $O((3L+5)4^q)$ complex scalars up to a constant. This is a standard double-layer contraction specialized to the internal factorization. Finite precision can be increased as needed. The cost model counts arithmetic, not bits. No stochastic approximation or second variational fit has been used.

## Explicit shot comparison

Choose a uniformly random bond and Pauli axis on each fresh preparation. Return $X=3B s_i s_j/4$ with Pauli outcomes $\pm1$. This has mean $E$ and second moment $9B^2/16$. To make the sample mean's RMS error at most $\lambda\epsilon |E_0|$ requires exactly
$$
 M=\left\lceil\frac{9B^2/(16E_0^2)-(1-\epsilon)^2}{\lambda^2\epsilon^2}\right\rceil .
$$
A Néel product gives $|E_0|\ge B/4$. The star at a site with $z$ neighbours is the coupling of spin $1/2$ to total spin at most $z/2$, hence has minimum at least $-(z+2)/4$. Sum stars and divide by two to get $|E_0|\le (B+N)/4$. Therefore the numerator is between $9/(1+N/B)^2-1$ and 9. The lower bound is at least $5/4$ on the whole family. On the $6\times6$ square it is $2.515625$. This also proves the sampling scale without extrapolating a variance fit. A constant allocation between bias and sampling RMS rescales the error axis by a constant. Here each shot executes the full circuit.

A parallel measurement of every spin in one of the three common axes can change size-dependent factors. At fixed even $L$ it still has inverse-square sampling for the usual three independent sample means as $\epsilon\to0$. In the ground state the Ising part $H_z$ has strictly positive variance. Indeed the bipartite singlet ground state is unique by the Lieb–Mattis result, and in the zero-magnetization sector the Marshall sign change makes the exchange matrix irreducible with nonpositive off-diagonals, so all configurations have nonzero weight. The Néel and a neighbouring exchanged configuration have different Ising energies. By spin rotation this holds on the other axes too. For a fixed finite square the gap gives excited-state weight at most $\epsilon |E_0|/{\rm gap}$. Thus those variances stay bounded below for sufficiently small $\epsilon$ and are bounded above. This argument supplies no size-uniform constant for grouping. It does not bound coherent amplitude estimation, correlated control variates or other measurement schemes.

## The finite data comparison and its limits

Haghshenas et al. plot brick-wall results at **six and eight bond qubits** for their $6\times6$ comparison (Fig. 11). Table II reports a fitted error exponent about 1.1 versus parameter count for those circuits. Use those optimized points as inputs, without guessing missing tensors or redigitizing points. We use open boundaries for the budgets. Closing the horizontal and vertical seams would change only the frontier constant, to at most $2L+2$ bonds. The following are explicit contraction budgets for each such point, measured in memory-matrix entries visited per elementary block step, up to the common small gate-application multiplier above.

| Bond qubits | Bond dimension | Maximum $23 D^2$ | Quantum overhead before rounding |
|---:|---:|---:|---:|
| 6 | 64 | 94,208 | $[2.515625,9]/(\lambda\epsilon)^2$ shots |
| 8 | 256 | 1,507,328 | $[2.515625,9]/(\lambda\epsilon)^2$ shots |

Each row multiplies **the point's actual gate count** on both sides. Memory entries and physical gates are different units. Padding every point to eight gives a single upper envelope proportional to $G$ throughout the reported memory window, including comparisons between the two widths. For a sharper unpadded comparison, between two accuracies with ratio $r=\epsilon_1/\epsilon_2>1$, the ratio of classical budgets divided by the ratio of unrounded quantum costs is exactly
$$
 4^{q_2-q_1} r^{-2}
 \frac{9B^2/(16E_0^2)-(1-\epsilon_1)^2}
      {9B^2/(16E_0^2)-(1-\epsilon_2)^2}.
$$
For any attained pair of the **same width** in the displayed range of roughly $0.016\le\epsilon_2<\epsilon_1\le0.074$, write $V_i=9B^2/(16E_0^2)-(1-\epsilon_i)^2$. Then
$$
 V_1/V_2\le 1+2(\epsilon_1-\epsilon_2)/2.515625
 <1+2(\epsilon_1-\epsilon_2)/\epsilon_2\le r^2 .
$$
Thus the displayed budget ratio is strictly below one for any such refinement before shot rounding. Both six- and eight-qubit points approach similar best errors in Fig. 11. A six-to-eight change instead multiplies the ratio by 16. It need not improve the comparison. Within the quoted window $V_1/V_2\le1+0.116/2.515625$, so $r\ge4.1$ is sufficient even for that change, without asserting such an ordered pair occurs in the figure. The same-width conclusion requires no large jump.

Under the paper's fixed-local-parameter gate-count proxy, inserting its fit gives the **padded evaluation envelope** proportional to $\epsilon^{-1/1.1}$ versus $\epsilon^{-(2+1/1.1)}$ for ordinary sampling, subject to the fit and additive site cost. The first power is not a measured runtime exponent. The dense-MPS estimate in the question uses a different representation of the blocks. In particular it is unnecessary to assume the dense parameter law for the factorized competitor.

More generally the contraction bound matches or improves the random-Pauli cost in order whenever $(3L+5)4^{q(\epsilon,L)}=O(\epsilon^{-2})$. Both budget ratios and this sufficient condition apply on *any* attained window, regardless of how the circuit was trained. A bounded $q$ at fixed size can hit an expressivity floor. No sequence with vanishing error at six or eight qubits has been assumed. For each fixed size the full Schmidt width $q=\lfloor N/2\rfloor$ suffices by successive Schmidt decompositions and unitary completions, at possibly enormous gate cost. Conversely a growing lattice or faster-growing memory may take the structured contraction outside the comparison window. This result removes an inference of an accuracy-power advantage from the stated finite-width fit. It makes no assertion of efficient simulation at arbitrary width.
