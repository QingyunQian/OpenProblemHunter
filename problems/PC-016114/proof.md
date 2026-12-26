# Smooth spectral rank and nonexpansive simulation of PPT trajectories

Suppose the mixed product input has a set of at most $R$ eigenvalues, counted with multiplicity, carrying mass at least $1-\delta$. For a polynomial-size bounded-arity unitary circuit it suffices that the actual mixed state at each gate boundary be PPT across all prefix cuts of **one fixed qubit ordering**. Given $R$, the decision probability is then deterministically approximable to additive $\delta+\epsilon$ in time polynomial in $n$, circuit size, $R$ and $1/\epsilon$. In fact one may replace PPT by a polynomial bound $B$ on the trace norm of the corresponding partial transposes, with running time polynomial also in $B$. Full separability gives $B=1$.

All qubits including workspace count towards the input. Assume the usual efficient entry access to gates and input factors at requested bit precision. The assertion permits full-rank input with a diffuse small tail. It does not require an algorithm for finding product decompositions of the later mixed states.

### A trajectory estimate

Use any product input eigenbasis. Its vectors propagate unitarily to trajectories $\psi$, and at every step $\rho\succeq\lambda|\psi\rangle\langle\psi|$ for the original eigenvalue $\lambda$. For the Schmidt decomposition $\psi=\sum s_i|a_i b_i\rangle$ across any tested cut put $\Omega=\sum |a_i b_i\rangle$ without normalization. Then
\[
  \lambda(\sum s_i)^2\le\langle\Omega|\rho|\Omega\rangle
  \le\|\rho^\Gamma\|_1\,
       \|(|\Omega\rangle\langle\Omega|)^\Gamma\|_\infty
  \le B.
\]
The transposed witness swaps the two Schmidt indices in the corresponding conjugated product subspace and vanishes on its orthogonal complement. The inequality holds for every chosen eigenbasis even at degeneracies. No assertion of PPT for a pure trajectory is used.

### Stable polynomial compression

Retain at most $R$ largest weights and drop any below $\lambda_*=\epsilon/(8R)$, for $0<\epsilon<1$. This costs at most $\delta+\epsilon/8$. For each retained trajectory the ideal Schmidt coefficient sum is bounded by $L=\sqrt{B/\lambda_*}$. After every original gate perform a sweep through all cuts on the current matrix product state. At each cut flatten into a matrix and soft-threshold its singular values $s\mapsto(s-\tau)_+$. Keep the vector subnormalized.

The map is 1-Lipschitz in the vector 2-norm. Indeed it minimizes $\|Y-X\|_F^2/2+\tau\|Y\|_*$ over $Y$ for input $X$, by the trace inequality and scalar minimization. Subtract the two stationarity conditions and use monotonicity of the nuclear-norm subgradient. On the **ideal** vector, the squared perturbation is at most $\sum_i\min(s_i,\tau)^2\le\tau L$. Thus each compression adds at most $\sqrt{\tau L}$ to the error already present. Using a rank cutoff without this stability argument could multiply old errors at every step.

For $N=\max(1,\#\text{gates}\,(n-1))$ take $\tau=(\epsilon/(16N))^2/L$. Total vector error is at most $\epsilon/16$. Every thresholded bond has rank at most $\tau^{-2}$ by the norm bound. The cut operation in Schmidt form replaces the bond diagonal only, so the other bond dimensions need not increase. A bounded-arity gate, even on nonadjacent sites, has a constant-size product-operator expansion and grows each bond by at most a constant factor before the sweep. In particular there is no PPT requirement at artificial swap intermediates. Final one-bit expectations are direct contractions. For norm-at-most-one vectors their difference is bounded by twice the vector error.

### Implementation and scope

Top weights of a product spectrum are obtained by expanding the retained top $R$ prefixes at each site and retaining the top $R$ again. Every discarded prefix has $R$ better or tied competitors with the same possible suffix. For finite precision one may sort computed products to additive $\zeta$ at each step. The total mass loss relative to exact top $R$ is at most $2nR\zeta$ by induction, since each step loses at most $2R\zeta$ and extending a discarded mass cannot increase it. Use $\zeta\le\epsilon/(100nR)$ and discard estimated weights below $2\lambda_*$, retaining true weights at least $\lambda_*$. This extra drop costs at most $R(2\lambda_*+\zeta)$.

For clarity one can diagonalize the input factors to backward error first. An approximate orthonormal eigensystem gives product branches whose weighted mixture differs by arbitrarily small trace norm $\xi$ from the true input. The witness estimate might amplify this by the Schmidt rank, at most $2^n$. Choosing $\xi\le 2^{-2n}\epsilon/100$ and replacing $B$ by $B+1$ avoids any input eigengap requirement. Unitary evolution preserves that trace error, and the top-$R$ mass changes by at most $\xi$.

All bond operations use isometric left and right blocks and ordinary polynomial-size QR and SVD on the center. Backward-stable factorizations suffice. Equivalently approximate each center by a nearby matrix with a computed unitary singular decomposition, then threshold that decomposition. No separation between singular values is needed by nonexpansiveness. With vector roundoff per sweep operation and per gate at most $\epsilon/(100(N+\#\text{gates}+1))$, errors add as above. Keep entries in canonical gauges with center norm below two, giving a safe bond bound $4/\tau^2$. Local QR transfers on normalized blocks introduce errors bounded by the sum of their residuals times polynomial block norms, so inverse-polynomial residuals suffice for this budget. The final contraction and weights can each be evaluated within $\epsilon/100$. These allowances fit the claimed bound.

For example, polynomial effective support with an exponentially diffuse residual of negligible total mass is enough for arbitrary inverse-polynomial requested accuracy. The theorem does not cover a maximally mixed register with one clean qubit, whose smooth rank remains exponential. It leaves the unrestricted semi-grand challenge open.
