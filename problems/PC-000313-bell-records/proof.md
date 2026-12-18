# Identical thermodynamic histories with opposite record outcomes

## A matched pair of thermodynamic boundary conditions

Use orbital two-level systems with time reversal complex conjugation. A pointer S starts in $|+x\rangle$. There are $N$ two-site cells. In each put $A_\pm=(00\pm11)/\sqrt2$ or $B_\pm=(01\pm10)/\sqrt2$ in ket notation. Use the **same** coarse graining in both experiments. Bin the two extensive commuting observables counting $XX=+1$ and $ZZ=+1$ cells. Include the pointer X reading at preparation (keeping or ignoring it later costs at most $\log 2$). Allow an unconstrained internal degeneracy $D$ such as a spin per cell. Use exact count bins for simplicity.

In the two initial macrostates all cells are respectively $A_+$ or $B_+$. Each has dimension $D$, exponentially small as a fraction of $2D4^N$ even for exponential $D$. Draw a uniform vector in the respective macrospace. Every internal vector works. The pointer is initially uncorrelated and every individual environmental site has the same marginal $I/2$ in both cases. The cell correlations differ.

Use the same real, autonomous, two-body Hamiltonian
$$ H={1\over2}\sum_j g_j[ Z_S(Z_{j1}+Z_{j2})+(Z_{j1}-Z_{j2})]. $$
An independent real Hamiltonian on the internal degrees is immaterial. This is a central system with a star of environmental cells. No locality in cosmological space is presumed. The interaction is nonzero in both experiments as an operator.

In A, conditioned on $Z_S=z=\pm1$, the evolved cell is
$\cos(g_jt)A_+-iz\sin(g_jt)A_-$. In B it is $\cos(g_jt)B_+-i\sin(g_jt)B_-$ independently of z. Thus even the **full single-time probability laws** for the number $k$ of flipped XX parities agree at every t. They are sums of independent Bernoulli variables of parameters $\sin^2(g_jt)$. The fixed Z parity counts differ, but their multiplicity factors are both one. The log dimension for k is $\log D+\log {N\choose k}$ up to the common pointer factor. A joint reading with X on the pointer does not change the k marginal or split the bins unequally in dimension.

For $g_j=g>0$, $k/N$ concentrates at $\sin^2(gt)$ with variance at most $1/(4N)$. From zero to $t_*=\pi/(4g)$ the entropy increases by $N\log 2+o(N)$ in probability, with the same limiting entropy density history. This is an ensemble of closed-system preparations, with no repeated monitoring of the evolving state.

## Physical records and persistence

The surviving pointer interference in A relative to the initial value is $\prod_j\cos(2g_jt)$. A fragment F sees conditional pure states of overlap $\prod_{j\in F}\cos(2g_jt)$. For equal priors the minimum decoding error is
$[1-\sqrt{1-|\prod_F\cos(2g_jt)|^2}]/2$ by diagonalizing the difference of the two rank-one projectors. In B the visibility is one, entropy of S zero, and the error is $1/2$ on every fragment. In A at $t_*$ even a single pair is a perfect record and the entanglement entropy of S is $\log 2$.

Throughout $[\pi/(6g),\pi/(3g)]$ the A visibility is at most $2^{-N}$ and each of $\lfloor N/m\rfloor$ disjoint m-cell fragments has error at most $4^{-m}/2$. A fixed measurement of cell Pauli Y in the $(A_+,A_-)$ basis also suffices throughout this interval. Its conditional expectations have opposite signs and magnitude at least $\sqrt3/2$, so majority error is at most $\exp(-3m/8)$ by the bounded Bernoulli tail bound. This supplies a formation and storage window, with a physical reader independent of the exact read time. At $\pi/(2g)$ the model recoheres. Irreversibility for infinite time is neither needed nor obtained. Small detunings preserve a uniform visibility bound on a slightly shorter interval and preserve the matched thermodynamics exactly. The entropy grows away from the boundary in both time directions, as expected from time reversal.

## Testing a general macrospace

For any specified rank-D projector P let $\omega=P/D$. Fix K bounded tests $O_i$ of norm at most one at chosen times, pulled back unitarily. For a Haar vector in P the mean is $\mathrm{Tr}(\omega O_i)$ and variance for Hermitian tests is at most $1/(D+1)$, by the two-copy average $(P\otimes P)(I+\mathrm{Swap})/[D(D+1)]$. Thus the probability that any test differs by more than $\epsilon$ is at most $K/[(D+1)\epsilon^2]$. Test pointer X,Y,Z, pointer outcome frequencies and agreement with specified local decoders. This suffices for qubit entanglement and for positive record witnesses. Use full matrix-element tomography for absence on bounded fragments. A time mesh works on an interval with interpolation error at most mesh spacing times $\|[H,O_i]\|$. It is the evolved projected ensemble on the actual observables that matters, even when its rank is known.

The construction rules out an implication from low entropy or its subsequent growth alone. Even low initial pointer entanglement is insufficient. Additional information about the correlations of the reservoir relative to the recording interaction is necessary for this inference. In a particular thermodynamic coarse graining that information may already be implicit in the macroprojector.
