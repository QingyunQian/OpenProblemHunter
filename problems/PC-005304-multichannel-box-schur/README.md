# PC-5304 | A channel-space quantization condition above the four-body threshold

We give an off-energy-shell version. It trades a minimal on-shell parametrization for a larger set of infinite-volume kernels and a particularly simple treatment of simultaneous subchannels. The theorem below states the locality and gap requirements explicitly. A physical threshold separation by itself is not a proof of a gap for an arbitrary projected Hamiltonian.

## Channel space

Use a local massive hadron Hamiltonian representation with a UV regulator, renormalized one-particle masses and asymptotic stable species. Fix total momentum $\mathbf P$ and the internal quantum numbers. Let $P$ denote the model-space projection onto the direct sum of **entire** free channels needed on a compact energy interval $I$. Include all permitted multiplicities and internal labels, and any necessary stable bound-particle channels with double counting removed. Keep off-energy-shell relative momenta. Let $Q=1-P$. Free channel energies are $e_a(k)=\sum_j\sqrt{m_j^2+\mathbf k_j^2}$ with $\mathbf k_{n_a}=\mathbf P-\sum_{j<n_a}\mathbf k_j$. Use delta normalization with $2\omega$ factors absorbed into states. In a labelled symmetric convention use measure
$$
 d\mu_a=\frac{1}{S_a}\prod_{j<n_a}\frac{d^3k_j}{(2\pi)^3}
$$
where $S_a$ is the product of identical-particle factorials and the identity kernel includes the corresponding permutation sum. Equivalently work on normalized occupation states. Use the same convention in every convolution.

Define the infinite-volume driving operator
$$
 U(z)=PHP-H_{0P}+PHQ(z-QHQ)^{-1}QHP .                          \tag{1}
$$
The **parameters** can be the kernels of (1) themselves, resolved into terms with spectator delta functions, with no reference to the eliminated Hamiltonian in fitting or in recovering scattering. Their definition prohibits any intermediate complete $P$ state. This is stronger than irreducibility under cutting just four lines. In particular it removes a propagating pair with two spectators. Retain terms with one or more untouched particles, and disconnected cluster kernels if induced by the elimination. No pairwise-force assumption is made.

## Quantization and scattering

To obtain $U^{[L]}$ sample each reduced kernel at box momenta, replacing $(2\pi)^3\delta^3(k-k')$ by $L^3\delta_{kk'}$ for each independent spectator delta. Use the box measure $\prod_{j<n_a}L^{-3}/S_a$. In orthonormal matrix coordinates put a square root of the quadrature weight on each side. The quantization condition is
$$
 0\in\operatorname{spec}\,[E-H_{0P,L}-U^{[L]}(E)].                 \tag{2}
$$
With finite basis use a determinant. For channels 2 and 4 its diagonal blocks are $E-e_2-U_{22}^{[L]}$ and $E-e_4-U_{44}^{[L]}$, the off-diagonals $-U_{24}^{[L]},-U_{42}^{[L]}$. Additional open channels enlarge this very matrix. In particular the four-body sector has three independent momentum sums. A spectator delta in a two-body interaction reduces these sums before iteration. Keeping the inverse-free form (2) retains free levels at zeros of the interaction. Near an isolated crossing with energy-independent mixing $v$ it yields $(E-E_2)(E-E_4)-|v|^2=0$ in the two-state compression. Dropping either channel would miss the leading splitting.

For the infinite-volume answer solve with the **same** kernels
$$
 T_{ab}(z;k',k)=U_{ab}(z;k',k)+
 \sum_c\int d\mu_c(l)\,
 \frac{U_{ac}(z;k',l)\,T_{cb}(z;l,k)}{z-e_c(l)} .                 \tag{3}
$$
Take $z=E+i0$, then $e_b(k)=E=e_a(k')$. The convention is $S=1-2\pi i\,\delta(E_f-E_i)T$ with total momentum delta restored. Remove spectator and disconnected cluster distributions for the connected amplitude and restore external relativistic state factors if desired. Hermiticity on the real interval gives $T-T^\dagger=-2\pi i T^\dagger\delta(E-H_{0P})T$ by subtracting the two boundary resolvent equations. Derivatives of $U$ enter pole normalization, not this jump.

## Proof and controlled range

Exact block elimination in the box gives (2) with $U_L^{\rm exact}$ defined by (1) in the box. Given a null vector $v$, the missing component is $(E-QH_LQ)^{-1}QH_LPv$. Conversely an eigenvector projects to a nonzero null vector if the eliminated block has no spectrum on $I$. The same elimination in infinite volume gives
$P(z-H)^{-1}P=G_0+G_0TG_0$ with $G_0=(z-H_{0P})^{-1}$ and (3). These are resolvent identities, with no expansion in the coupling. Projecting onto asymptotic states assumes the standard stable-particle scattering identification in this representation.

Here is a sufficient, verifiable short-range hypothesis for replacing $U_L^{\rm exact}$. After factoring untouched translations, suppose the direct local terms periodize, and the eliminated block including its endpoint vertices admits a local configuration-space regulator with the following properties.

* The eliminated resolvents in the cover and box have distance at least $\delta>0$ from their spectra on $I$. The hopping has bounded weighted row and column sums with an exponential weight in configuration distance, uniformly in $L$.
* Local patches of radius proportional to $L$ lift to the cover, allowing independent translations of separated clusters. Interior matrix elements agree under these lifts up to exponentially small tails. The number of configurations in distance shells and the number of relevant external labels grow at most polynomially, or the corresponding weighted norm estimates hold. Apply this condition to each cluster piece, with vacuum and disconnected translations removed.

For clarity, the gap gives a resolvent bound $1/\delta$. Conjugate the eliminated operator by $\exp(\mu f)$ with $f$ a truncated distance function. By the weighted sums the perturbation has norm at most $C\mu$ for small $\mu$. Choose $C\mu<\delta/2$. The resolvent identity bounds the conjugated resolvent by $2/\delta$, giving exponential decay on separation. Cut both lifted resolvents off in a common patch. Their difference between inner endpoints is a product of resolvents with a commutator with the cutoff, plus the local mismatch. The commutator is a distance of order $L$ from the inner endpoints for finite-range hopping, and the longer hops cost an exponential by the same weighted estimate. Thus short paths give the periodized kernel. Contributions not captured by a local lift have a long leg. Summing the tails, with polynomial losses absorbed into a smaller exponent, gives
$$
 \|U_L^{\rm exact}-U^{[L]}\|\le C'e^{-\mu' L}.                  \tag{4}
$$
Equivalently one can take exponential wrapping of the irreducible cluster kernels as the input to the channel theorem. No such estimate is imposed on propagation in $P$.

For the exact pencil its derivative is $1+PH_LQ(E-QH_LQ)^{-2}QH_LP\ge1$ on $P$. Ordered eigenvalues therefore cross zero with slope at least one in the min-max sense. Equation (4) brackets the ordered zero crossings to the same exponential accuracy away from the ends of $I$, including near degeneracies. This proves retention of all power laws. No expansion in $E-E_{\rm threshold}$ occurs.

If an eliminated pole lies in the interval, expose that degree of freedom as a new block, or retain the full exact box block equation. Discarding a singular Schur complement can lose states. For massless exchange, nonlocal sharp cutoffs or missing thresholds one must keep additional wrapping terms. A continuum use requires matched kernels and control of (4) in the regulator limit. The construction does not establish such uniformity for arbitrary microscopic QCD projections. This is the limitation of the off-shell approach.

For comparison see [relativistic three-body quantization](https://arxiv.org/abs/1408.5933), [coupled two and three channels](https://arxiv.org/abs/1701.07465) and [perturbative four-pion effects](https://arxiv.org/abs/2603.23609). The present formulation addresses the unrestricted channel matrix under the explicit short-range conditions, without reducing it to a minimal four-hadron on-shell kernel.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
