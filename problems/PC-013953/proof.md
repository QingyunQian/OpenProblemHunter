# Recovering several pointers with a dimension-independent approximation guarantee

The subsystems and preparation are part of the model selection. I give a finite peaked preparation test, a joint short-time objective, a certified spectral algorithm and a bound for the same preparations at every later time. This does not identify a privileged physical tensor product from a spectrum alone. The procedure returns candidates, and can certify that **no** candidate attains a given quality in the chosen test.

## 1. The test

Fix dimensions as in PC-13953 and omit a trivial environment. Write $K=UHU^\dagger$ and use distinct integer pointer values in each displayed standard basis. This absorbs choice of local bases into $U$. Set $\hbar=1$. Choose a peak leakage $0<\eta<1/2$ and write $u=\eta(1-\eta)$. On each factor of dimension $d$, including the environment, draw independent pure states
\[
 x=\sqrt{1-\eta}\,|j\rangle + i^r\sqrt{\eta}\,|l\rangle ,
 \qquad j\ne l,\quad r\in\{0,1,2,3\},
\]
uniformly in ordered pairs and phase. The joint preparation is the product. Every observed factor is peaked with probability $1-\eta$ in a designated pointer bin. The mean input density is $I/D$.

For each observed $a$, define two costs
\[
 E_a=\tfrac14\mathbb E S_{\rm lin,a}''(0),\qquad
 P_a=\tfrac14\mathbb E_{\rm basis} S_{\rm ptr,a}''(0).
\]
In the second calibration use the uniform product of exact basis states, the sharpest peaked preparations. Minimize
\[
 J(U)=\max_{a\le k}\max(E_a,P_a).
\]
This is a worst-subsystem criterion. Both costs are nonnegative. Below the returned $U$ also controls pointer spreading on **the same finite-width ensemble** as the entanglement test, exactly for all times. I give a variant that explicitly tests this second ensemble for pointer motion as well.

Let $P=|x_a\rangle\langle x_a|$ and $R=|x_{\bar a}\rangle\langle x_{\bar a}|$ for the input on the other factors. Then
\[
 E_a=\mathbb E\|[(I-P)\otimes(I-R)]Kx_{\rm all}\|^2.
\]
Indeed one can cancel the two single-side tangent terms by local unitaries to first order without changing entanglement. In this frame the squared norm outside the product row and column is $t^2$ times the displayed squared norm to leading order. The purity loss is twice this contribution, by expanding the reduced density or summing twice the squared two-row minors of the coefficient matrix. For an input basis tuple $z$, write $\Pi_{a,z_a}$ for the projector onto its local label. Then $P_a=D^{-1}\sum_z\|(I-\Pi_{a,z_a})K|z\rangle\|^2$, since leakage is quadratic and the pointer purity loss begins at twice the leakage probability.

## 2. A second-moment bound for the entire tensor product

Use normalized Hilbert–Schmidt inner products $\operatorname{tr}(A^\dagger B)/d$ on each factor. The form $M(A)=\mathbb E|\langle x|A|x\rangle|^2$ has the following eigenvalues on mutually orthogonal operator spaces:
\[
 \begin{array}{c|c}
 I&1\\
 \text{traceless diagonal}&1-2ud/(d-1)\\
 \text{off diagonal}&2u/(d-1).
 \end{array}
\]
The phase average kills diagonal/off-diagonal cross terms and the cross term between opposite off-diagonal entries. On a traceless diagonal the mean ordered cross product of the two entries is minus the mean squared modulus divided by $d-1$. This proves the table including for $d=2$. Every nonidentity eigenvalue $m_i$ lies between zero and $1-2u$.

Expand $K=\sum_\nu c_\nu A_{\nu_1}\otimes\cdots\otimes A_{\nu_f}$ in product operator bases adapted to the table, with the identity the first vector. The corresponding eigenvalue is denoted $m_{\nu_j}$. Independence gives the exact formula
\[
 E_a=\sum_\nu |c_\nu|^2(1-m_{\nu_a})
 \left(1-\prod_{j\ne a}m_{\nu_j}\right).
 \tag{1}
\]
Indeed on either side of the cut the averaged form with its perpendicular projector is the normalized Hilbert–Schmidt form minus its scalar-expectation form. The latter factorizes over all sites on that side, including when applied by polarization to different operators.

Let $\mathcal L$ be the linear space of sums of single-factor Hermitians including a scalar, with an independent term on the environment allowed. Terms of support two or more give exactly the normalized squared distance $R(K)^2$ from $\mathcal L$. Every such term touches an observed site because there is at most one environment factor. Its weight in (1) for that site is at least $4u^2$. Thus
\[
 \max_{a\le k}E_a\ \ge\ (4u^2/k)R(K)^2 .
 \tag{2}
\]

## 3. Spectrum only, with an output factorization

Form all assignments $\lambda_z$ of the multiset of energies to the rectangular grid of factor labels, one eigenvalue per tuple. For an assignment let $\bar\lambda$ be the overall mean and $\bar\lambda_{j,l}$ the mean on the slice $z_j=l$. Compute
\[
 L_z=\bar\lambda+\sum_{j=1}^f(\bar\lambda_{j,z_j}-\bar\lambda),
 \qquad \Delta^2=\min_{\text{assignments}}\frac1D\sum_z(\lambda_z-L_z)^2 .
\]
This is finite, including degeneracies. The formula for $L$ is least squares, since the residual has zero mean on every one-factor slice. Moreover $\min_U R(UHU^\dagger)^2=\Delta^2$. Every additive Hamiltonian has an additive grid spectrum after independent local diagonalizations. For fixed two spectra the squared matrix distance is minimized by matching eigenvalues in sorted order, since the squared overlaps of eigenbases form a doubly stochastic matrix and the trace product is maximal for sorted matching. Conversely every grid matching can be realized by assigning eigenvectors.

Take a minimizing assignment, map the corresponding energy eigenvectors to the grid basis, and output the local diagonal pointers pulled back by this same $U_*$. Then
\[
 \boxed{\quad (4u^2/k)\Delta^2\le\min_U J(U)\le J(U_*)\le\Delta^2.\quad}
 \tag{3}
\]
The upper bound follows from (1) with weights at most one, since the additive part drops out and every pointer probability is conserved. Another way to see it gives a finite-time guarantee. With $L$ now the diagonal additive operator, $e^{-itL}x_{\rm all}$ is product and
\[
 \mathbb E\|(e^{-itK}-e^{-itL})x_{\rm all}\|^2
 \le t^2\Delta^2
\]
by diagonal comparison and the average input. For any product reference with squared overlap $F$, the largest reduced eigenvalue is at least $F$, so the linear entropy is at most $2(1-F)$, itself at most twice the squared vector error. Thus simultaneously on every observed site,
\[
 \mathbb E S_{\rm lin,a}(t)\le 2t^2\Delta^2,\qquad
 S_{\rm ptr,a}(t)=S_{\rm ptr,a}(0)
\]
with the latter identity for every input. Even the expectation of the maximum linear entropy obeys the same bound, as the same product comparison works on every cut. A worst-input version replaces $\Delta$ by $\max_z|\lambda_z-L_z|\le\sqrt D\,\Delta$.

Consequently zero cost is possible exactly for an additive grid spectrum of the chosen dimensions. Approximate recovery has a two-sided certificate. At fixed $k,\eta$ its approximation factor is independent of local dimensions. The comparison is deliberately for finite nonzero leakage. At zero width a diagonal assignment passes the basis-only test for any spectrum.

## 4. Exact optimization, variants and a benchmark

For known algebraic entries and algebraic $\eta$, one may in addition solve for a true minimizer of $J$. Introduce real and imaginary parts of $U$, the polynomial unitarity equations, and an epigraph variable bounding the finite costs in Section 1. Quantifier elimination over the real closed field of real algebraic numbers gives the minimum and a witness, by compactness. The same works after adding to the maximum the costs
\[
 \mathbb E\left[(S'_{\rm ptr,a}(0))^2+|S''_{\rm ptr,a}(0)|\right]
\]
on the finite-width ensemble, using extra variables for absolute values. Equation (3) still holds since these extra costs vanish for $U_*$. This option explicitly includes both tests on every type of preparation. Exact minimization is separate from the spectral algorithm, whose guarantee for all later times applies to $U_*$. For computable real inputs one can instead evaluate the objective on successively finer unitary nets using its elementary polynomial continuity bounds. For example conjugating $H$ at two unitaries within operator distance $s$ changes $K$ by at most $2s\|H\|$ and each original squared projection cost by at most $4s\|H\|^2$. No efficiency or exact real comparison oracle is needed for an additive-accuracy search. The grid enumeration can be factorial.

For two qubits and a two-level environment, let the energies be seven zeros and one $g$. The outlier location does not affect the grid residual. The total variance is $7g^2/64$, and each binary coordinate explains $g^2/64$. Thus $\Delta^2=g^2/16$. For two observed factors of dimensions $(2,4)$ and no environment, the second coordinate instead explains $3g^2/64$, giving $\Delta^2=3g^2/64$. More generally one outlier in dimension $D$ gives
\[
 \Delta^2=\frac{g^2}{D^2}\left(D-1-\sum_j(d_j-1)\right)
\]
where the sum includes the environment if present. This is positive for two or more nontrivial factors. In contrast, the eight energies of a sum of three independent binary splittings give zero for the first dimensions, even after a hidden arbitrary global rotation.

The construction permits stationary pointer probabilities. It does not demand motion on an emergent lattice or locality of the recovered observables in a pre-existing laboratory basis. Spectral degeneracies, different optimal assignments and the entire commutant of $H$ can make the answer highly nonunique. These distinctions matter when additional physical data are available.
