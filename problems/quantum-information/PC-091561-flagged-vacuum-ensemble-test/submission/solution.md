# PC-91561 · One vacuum measurement characterizes ensemble simulation for two matched loss sectors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[For complementary marginals, does exact simulation of remote ensembles force a positive trace-preserving map?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091561/)

**Partial result**

For this family, simulating just one three-outcome projective measurement implies a single completely positive trace-preserving conversion. Feasibility is equivalent to two linear matrix inequalities in a single real variable. The two branches may have noncommuting excitation probabilities. An operator-norm error $\delta$ on each pulled-back vacuum outcome suffices for diamond error $\le 4\sqrt{2(1+2/p_{\min})\delta}$.

Both output spaces have orthogonal flags as in (1). This hypothesis is essential to the calculation. I do not claim the general implication or the extension to arbitrary pure states. The stronger completely positive implication is known to fail in general.

## 1. A single measurement decides the preorder on a class of complementary pairs

Consider an input space $D=\mathbb C |0\rangle\oplus X$ and two orthogonal sectors on each side, indexed by $i=1,2$. The sectors are $\mathbb C |a_i\rangle\oplus A_i'$ on $A$ and $\mathbb C |e_i\rangle\oplus E_i'$ on $E$, with unit vacuum vectors $a_i,e_i$. Allow arbitrary finite dimensions. Choose $p_i>0$ summing to one, and linear maps $L_i:X\to A_i'$, $R_i:X\to E_i'$ satisfying
$$
 \sum_i(L_i^\dagger L_i+R_i^\dagger R_i)=I_X.
$$
Define the isometry
$$
 V|0\rangle=\sum_i\sqrt{p_i}|a_i,e_i\rangle,\qquad
 Vx=\sum_i\big(L_i x\otimes e_i+a_i\otimes R_i x\big).                 \tag{1}
$$
The maps already include their branch amplitudes. No joint diagonalization, invertibility or individual branch normalization is required. This describes coherent sharing of one excitation with a pair of matched flags. Orthogonality of sectors on **both** sides is part of the hypothesis.

Take $|\Psi\rangle=(V\otimes I_B)|\Omega\rangle$, up to subsystem ordering, for any purification of a full-rank input on $D$. Equivalently the support of the $AE$ marginal must be the image in (1). Denote by $N,M$ the complementary channels to $A,E$ respectively. Matching the conditional states on $B$ is equivalent to $N^*(G)=M^*(F)$ on $D$ for each corresponding pair of effects. Indeed in Schmidt coordinates the conditional operator is the transpose of the pulled-back effect sandwiched by the invertible square root of the input density on its support. Likewise matching the joint states by $Q$ is equivalent to $QN=M$, by comparison on every matrix unit.

Put $U_j=L_j^\dagger L_j$ and $W_i=R_i^\dagger R_i$. The following are equivalent in this family.

1. All finite measurements in the question can be simulated.
2. One three-outcome projective measurement can be simulated. Its effects are the two vacuum projections $|e_j\rangle\langle e_j|$ and the remaining projection.
3. There exists $0\le t\le\min(p_1,p_2)$ such that
$$
 \sum_i \frac{c_{ij}}{p_i} W_i\preceq U_j,\qquad
 c=\begin{pmatrix}p_1-t&t\\t&p_2-t\end{pmatrix}.                       \tag{2}
$$
4. A single completely positive trace-preserving $Q$ works.
5. A single positive trace-preserving $Q$ works.

Thus in this family the desired implication holds in the stronger, completely positive form. Equation (2) involves two linear matrix inequalities in just one real parameter. Below I also prove a quantitative variant for approximate simulation.

## 2. Necessity from the vacuum test

Let $G_j$ be the simulating vacuum effects of the one measurement, and set
$h_{ij}=\langle a_i,G_j a_i\rangle$. Their row sums are at most one. The input vacuum requires $\sum_i p_i h_{ij}=p_j$, so every row sum is one. Hence $c_{ij}=p_i h_{ij}$ has both marginals $p$. **Every two-by-two coupling with the same marginals is symmetric**, giving exactly the matrix in (2).

On $x\in X$,
$$
 N(|x\rangle\langle x|)
 =\bigoplus_i \left(|L_i x\rangle\langle L_i x|
              +\|R_i x\|^2 |a_i\rangle\langle a_i|\right).
$$
The probability of the $j$th outcome on $E$ is $\|L_j x\|^2$. On $A$ the displayed second terms already contribute $\sum_i h_{ij}\|R_i x\|^2$, and the remaining terms contribute nonnegatively. This proves (2). In particular no linearity of the rule choosing simulating measurements was used.

## 3. Sufficiency, including coherences

Keep $h_{ij}=c_{ij}/p_i$. For each input sector $j$ define operators $T_{ij}: A_j'\to E_i'$ by
$$
 T_{ij} L_j x=\sqrt{h_{ij}} R_i x
$$
on the range of $L_j$, extended by zero on its orthogonal complement. Inequality (2) gives kernel inclusion and the joint contraction bound $\sum_i T_{ij}^\dagger T_{ij}\preceq I_{A_j'}$. Use one Kraus operator per ordered pair from sector $j$ to sector $i$,
$$
 K_{ij}=\sqrt{h_{ji}}\,|e_i\rangle\langle a_j|+T_{ij},
$$
where operators are extended by zero off their indicated inputs. Also use the positive residual $D_j=I_{A_j'}-\sum_i T_{ij}^\dagger T_{ij}$ to send $\operatorname{Tr}(D_j \rho)$ to $|e_j\rangle\langle e_j|$ for each $j$. These reset terms are completely positive by diagonalization, and the total is trace preserving by the row sums.

On a vacuum input the resulting channel sends the sector law $p$ to $p$. For $x\in X$ the excitation density in sector $i$ of $QN(|x\rangle\langle x|)$ is $\sum_j h_{ij}|R_i x\rangle\langle R_i x|=|R_i x\rangle\langle R_i x|$. The vacuum weight there is
$$
 \sum_j h_{ji}\|R_j x\|^2+\|L_i x\|^2-\sum_j h_{ji}\|R_j x\|^2
 =\|L_i x\|^2 .
$$
Finally $N(|x\rangle\langle0|)=\sum_j\sqrt{p_j}|L_j x\rangle\langle a_j|$. The coefficient of $|R_i x\rangle\langle e_i|$ after conversion is
$$
 \sum_j\sqrt{p_j h_{ji}h_{ij}}=\sqrt{p_i}\sum_j h_{ij}=\sqrt{p_i}
$$
by symmetry of $c$. This is the needed coefficient for $M$. Adjoint and polarization finish the verification. The remaining implications follow by inclusion and by pulling measurements back under the unital positive adjoint of a positive trace-preserving map.

For more flags the same necessity gives a coupling with equal marginals, and the construction works if a **symmetric** feasible coupling exists. Equal marginals alone do not force symmetry in that case.

## 4. Stability of this single test

Suppose the two pulled-back vacuum effects are matched in operator norm to within $\delta\ge0$, using one measurement with the three outcomes. This is an error on $D$. If the conditional operators on $B$ are compared in operator norm, one can divide that error by the smallest nonzero eigenvalue of the input density to obtain such a $\delta$ by the Schmidt formula above.

Write $p_{\min}=\min_i p_i$. A channel $Q$ then exists with
$$
 \|QN-M\|_\diamond\le4\sqrt{2(1+2/p_{\min})\delta}.
$$
To prove this take $c_{ij}=p_i h_{ij}$ as before. Row sums are at most $p_i$ and column sums differ from $p_j$ by at most $\delta$. The total row deficit is at most $2\delta$. Replace both off-diagonal entries by their minimum and fill the diagonals to achieve the required marginals. The off-diagonal difference is at most $3\delta$ by comparing the first row and column. Hence in either column only the diagonal entry can increase and it increases by at most $5\delta$. In fact the sharper bound $2\delta$ holds: if row $i$ has the smaller off-diagonal entry its increase is the row deficit, and if its entry is larger then the new diagonal is $p_i-c_{ji}$ with $j\ne i$, so its increase is at most $\delta$ by column $i$.

The old inequalities (2) held up to $\delta I$ by the test on $X$. Since $W_i\preceq I$, the repaired inequalities hold up to $\kappa I$ with $\kappa=(1+2/p_{\min})\delta$. Enlarge $A_j'$ by an orthogonal copy of $X$ in each sector, denote the inclusion of $A$ by $J$, and replace
$$
 L_j\mapsto(L_j\oplus\sqrt{\kappa}I_X)/\sqrt{1+2\kappa},
 \qquad R_j\mapsto R_j/\sqrt{1+2\kappa}.
$$
This preserves the isometry and makes the repaired inequalities exact. The new isometry differs in operator norm from $(J\otimes I)V$ by $\sqrt{2-2/\sqrt{1+2\kappa}}\le\sqrt{2\kappa}$ for nonzero $X$, by overlap on the excitation space. Both reduced channels therefore change in diamond norm by at most $2\sqrt{2\kappa}$, by expanding the difference on arbitrary reference extensions and using trace-norm contraction. Use the exact converter of §3 after the inclusion $J$ and apply the triangle inequality. The trivial vacuum-only case needs no estimate.

## 5. A noncommuting example

Take $p_1=p_2=1/2$ and all excitation spaces two-dimensional. Put
$$
 Z=\tfrac15\begin{pmatrix}3&4i\\4i&3\end{pmatrix}.
$$
For branch one let $\sqrt2 L_1,\sqrt2 R_1$ be diagonal with entries $(3,4)/5,(4,3)/5$ respectively. For branch two take the diagonal matrices with entries $(12/13,24/25),(5/13,7/25)$ respectively and conjugate each by $Z$ to give $\sqrt2 L_2,\sqrt2 R_2$. The two gain matrices $U_1,U_2$ do not commute. The identity coupling fails since $U_1-W_1$ has a negative first diagonal entry. The swapping coupling works because $2(U_1+U_2)-I$ has positive leading principal minors $677504/2640625$ and $8684928/66015625$. This is a case where exchanging the sectors is useful. The verifier checks the stated inequalities and the resulting conversion on all nine input matrix units.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091561/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15715)

[1] Alimuddin, Zambrano and Acín, [arXiv:2611.25504](https://arxiv.org/abs/2611.25504), Eq. (21), the example and open question on p. 9, and the amplitude-damping case. The two-sector criterion below concerns a different class.

[2] Matsumoto, [A statistical comparison without a positive trace-preserving map](https://arxiv.org/abs/1409.5658), for the unrestricted comparison problem.
