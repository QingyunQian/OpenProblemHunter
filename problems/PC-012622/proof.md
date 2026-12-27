# Exact-count obstruction and a sharp interval limit for coherent records

**Negative answer to selection by recordability alone.** I use two geometric tests. For the entire list of individual counts demand the correct orthogonal record for every nonzero normalized history, with a uniform vector-norm tolerance less than one. This cannot even cover a growing central window at fixed dimension. For macroscopic frequency intervals, demand the stronger dynamical identity that projection of the actual unmeasured state recovers the coherent history in each bin with vanishing error. For almost every Haar step in any fixed dimension with both sectors nonempty, there are bins a fixed distance from the mean frequency that pass this test. One can demand the identity in operator norm, uniformly over initial states. No conversion of overlaps to success probabilities is involved.

The quantifiers matter. Fixed finite dimension with $L\to\infty$ satisfies $2^L\gg D$. A finite-time pattern of overlaps in a more restricted scaling regime does not imply universal selection in that regime of the question.

## 1. Two obstructions at exact resolution

Let $C_{Ln}$ be the sum of class operators at count $n$ and $\psi_n$ the normalized output on the chosen input when nonzero. For orthogonal record projections $R_n$ with $\|(I-R_n)\psi_n\|\le\epsilon<1$ each $R_n$ has rank at least one. Moreover any pair so recorded has overlap at most $2\epsilon$ by inserting $R_n$ and its complement. But near orthogonality pair by pair cannot remove the dimension obstruction. For a fixed nonzero input and Haar-generic $U$, all $C_{Ln}\Psi$ are nonzero simultaneously for all finite $L,n$. Each is polynomial in entries of $U$ and not identically zero. To see the latter, evaluate on an arbitrary matrix with all entries positive and choose sector coordinates with nonnegative input components. Every count then has a contributing path. A holomorphic polynomial vanishing on all unitaries vanishes on all matrices by analytic continuation in exponential coordinates (the skew-Hermitian generators are a real form). Apply the analytic null-set property and countable union. Thus even central windows of growing cardinality cannot all be recorded.

Conversely the exact extreme counts 0 and $L$ always have orthogonal final sectors when nonzero. This last pair by itself would be a weak test, since it omits the other histories. The following bins form a complete partition.

## 2. Coherent frequencies

Write
$$
 V(t)=(\Pi_0+e^{it}\Pi_1)U,\quad
 V(t)^L=\sum_{n=0}^L C_{Ln}e^{int}.
$$
Suppose $U$ is simple, with eigenvectors $u_j$, and put $p_j=\|\Pi_1u_j\|^2$. For a fixed cut $0<a<1$ different from every $p_j$ and from any exactly linear eigenphase slope of $V$,
$$
 \left\|\sum_{n\le aL}C_{Ln}
       -U^L\sum_{p_j<a}|u_j\rangle\langle u_j|\right\|\longrightarrow0. \tag{1}
$$
Only finitely many slopes need be avoided. This is an amplitude statement, distinct from a weak limit of squared quantum-walk amplitudes.

Here is a proof including the sharp cutoff. On a real parameter interval one can choose local analytic eigenphases $\phi_j$ and orthogonal eigenprojections $P_j$ by taking a local Hermitian logarithm and applying one-parameter Hermitian analytic diagonalization. A finite cover suffices. At zero the phase derivatives are $p_j$ by $V'=i\Pi_1 V$. For integer $M=\lfloor aL\rfloor$ we have the exact identity
$$
 \sum_{n\le M} C_{Ln}=\tfrac12 U^L+
 \operatorname{pv}\int_{-\pi}^\pi
     \frac{e^{-iMt}V(t)^L}{1-e^{it}}\frac{dt}{2\pi}.
$$
Indeed the principal-value kernel has constant coefficient $1/2$, and multiplying by $1-e^{it}$ gives 1, fixing the other Fourier coefficients by recursion.

Off zero, each phase $\phi_j(t)-at$ is nonconstant on the relevant chart. The oscillatory integral tends to zero by deleting arbitrarily small neighborhoods of its finitely many critical points on compact subcharts, then integrating by parts. The bounded phase remainder $e^{i(aL-M)t}$ has uniformly bounded derivatives. Near zero change coordinate to $\phi_j(t)-\phi_j(0)-at$. The pole $i/t$ contributes
$$
 -\tfrac12\operatorname{sgn}(p_j-a)e^{iL\phi_j(0)}P_j(0)
$$
by the Dirichlet integral, with the sign from the orientation. The smooth remainder tends to zero by the same oscillatory estimate. Adding the half term proves (1) entry by entry, hence in norm. This argument also works for two cuts tending to fixed regular cuts by uniformity near the simple pole and away from critical sets.

For any finite partition with such endpoints, differences give
$$
 C_L(I)=\sum_{n/L\in I} C_{Ln}=R_I U^L+o(1),
 \qquad R_I=\sum_{p_j\in I}|u_j\rangle\langle u_j|.
$$
Use half-open bins and include zero in the first one. These $R_I$ are orthogonal, sum to the identity and commute with $U$. If $R_I\Psi\ne0$ the error also tends to zero relative to the history norm. The records persist under further unmeasured steps. They require no alteration of the dynamics and no ancillary register.

## 3. Locating a far bin relative to the specified mean

By Parseval $\sum_n q(n)=1$. Differentiate the polynomial and use Parseval again:
$$
 \frac{\bar n}{L}=
 \int\left\langle\Psi,\frac1L\sum_{r=1}^L
    V(t)^{-r}\Pi_1 V(t)^r\Psi\right\rangle\frac{dt}{2\pi}
 \longrightarrow \mu .
$$
The integral runs over a period. Existence follows by finite-dimensional Cesàro dephasing at each $t$ and dominated convergence. This uses $q$ as the stipulated algebraic centering convention only.

For Haar $U$, its eigenframe is generic. Every $p_j$ is interior and almost surely the $p_j$ are pairwise distinct since equality is a nontrivial real analytic constraint on the frame. Each input component is nonzero almost surely for fixed input. At least one $p_j$ has distance at least $(\max p-\min p)/2>0$ from $\mu$. Even if one also designates a second target frequency, at dimension at least three one can pick a level distinct from both. Put a narrow fixed bin about the chosen level with admissible endpoints and complete it into a partition. All counts in that bin are at distance $\Omega(L)$ from the mean, yet its record passes (1) with nonvanishing norm. By diagonal extraction over successively finer partitions the bin width can even tend to zero sufficiently slowly. At fixed $D$ the squared-norm distribution itself need not concentrate on a square-root window.

## 4. Interpretation

The count at exact resolution and a disjunction of counts are different physical questions. Coarse graining in closed histories sums amplitudes. Discarding the interference terms changes the question to a monitored experiment. The limit (1) makes macroscopic off-center records available even in a random unitary ensemble. Their availability does not privilege their frequency as probable, either. Thus selective pairwise recoherence cannot by itself implement the stated orthogonal-record selection of Born-typical frequencies. Additional requirements such as redundant local records, a specified joint size limit, or a rule weighting records would be extra inputs. No general impossibility of all Everettian probability arguments is asserted.

See [Strasberg et al.](https://arxiv.org/abs/2601.19703) for the histories motivation and [Grimmett, Janson and Scudo](https://arxiv.org/abs/quant-ph/0309135) for the distinct weak-limit method.
