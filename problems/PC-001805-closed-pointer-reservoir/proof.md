# A conservative discrete-time hidden-configuration model

This is an existence construction. It uses an ontic pointer configuration and a conditional physical matter state. The universal wave does not collapse. The microscopic law is a closed quantum automaton with a conserved additive energy, not a derivation of the DP kernel or of initial quantum equilibrium.

## Microscopic degrees of freedom

Use a finite matter space with free Hamiltonian $H=\Delta\sum_{j=0}^J j P_j$ (allow degeneracies). The mass observable $A$ is bounded, for example the signed mass imbalance of two wells. Take a ring of $M$ internal pointer coordinates $y$ with zero free energy, initially independent real Gaussian packets of position variance $\sigma^2$, and a battery ladder $0,\ldots,B$ with energy $\Delta n$. The step law is fixed. Apply $e^{-iHh}$, couple to the current pointer, then advance the ring by one. Ring translation commutes with the energy. No experimenter refreshes the pointers. Statements for $M$ steps use them once; longer intervals can be treated by increasing the initially prepared ring.

The bare coupling would be $U=\exp(-ig A p_y)$, $p_y=-i\partial_y$. In every total-energy sector $E/\Delta=l$ with $J\le l\le B$, identify $|j,\alpha\rangle|l-j\rangle$ with $|j,\alpha\rangle$ and implement exactly $U$ in this identification. Use identity on incomplete sectors. This is unitary and commutes with total energy, even along the pulse obtained by varying $g$ continuously. In particular every matter energy increase is paid by the ladder. Use the normalized battery superposition on $n=J,\ldots,J+K-1$ with $B\ge 2J+K$. There are no boundary errors, since the occupied total sectors never change.

Specify the hidden variables as actual pointer positions initially distributed by the squared wave norm. During the pulse the generator in each complete sector is first order in $p_y$ with constant Hermitian matrix $gA$ in sector coordinates. Use unit pulse parameter and velocity $j_y/\rho$, where $\rho$ sums the squared wave over internal indices and $j_y$ sums the forms $\Psi_l^\dagger g A\Psi_l$ in complete sectors. Other coordinates stay fixed during the pulse. This is a deterministic equivariant law by the continuity equation. Equivalently transport the conditional one-dimensional cumulative quantile at fixed spectator coordinates, ignoring null sets. The ring shift permutes positions. Take the normalized wave evaluated at the actual positions, tracing out the ladder, as the matter state. Thus a single closed realization has a definite conditional state without an external readout. Omitting this ontology would give only decoherence.

## Origin of the noise and localization

First ignore the ladder shifts. In the conditional state a fresh coordinate produces the Gaussian multiplier
$$M(y)=(2\pi\sigma^2)^{-1/4}\exp[-(y-gA)^2/(4\sigma^2)]$$
after the free step. Its conditional density is the squared norm of this update by equivariance. For $[A,H]=0$ the joint record is exactly the mixture of independent Gaussian streams of means $ga$ with weights $\|P^A_a\psi\|^2$. This follows by multiplying the commuting updates. Under stream $a$ the sample mean tends to $ga$; the log posterior odds per step against a different $a'$ tend to $g^2(a-a')^2/(2\sigma^2)$ for nonzero initial weights. Thus the state localizes in individual histories with Born frequencies in the increasing-ring limit. This case is exact with the battery because no shifts are needed. Increasing mass separation accelerates localization quadratically. At $g=0$ matter evolves exactly by ordinary quantum mechanics.

For noncommuting free motion the ideal record-averaged step multiplies an $a,a'$ coherence by $\exp[-g^2(a-a')^2/(8\sigma^2)]$ after free evolution. Taking $g^2=8\lambda\sigma^2 h$ gives generator $-i[H,\cdot]-\lambda[A,[A,\cdot]]$ by finite-dimensional product convergence. The fluctuations are positions of the internal packet stream. Initial equilibrium is a postulate; independent white noise in the matter equation is not.

## Finite battery error and energy bookkeeping

In a complete sector the entire ideal matter-pointer circuit is the same. Relative to a history starting in energy $j$ and finishing in $k$ the net battery shift is exactly $j-k$, irrespective of intermediate transitions. For $K\ge J$ this changes its initial vector in norm by at most $\sqrt{2J/K}$. Split the input and output into their $J+1$ components each and use the triangle inequality. The full output vector differs from the ideal output times unchanged battery by at most
$$\eta=(J+1)^2\sqrt{2J/K}.$$
This holds also at every prefix. Recording all positions and retaining the conditional matter density is a quantum-to-classical-quantum channel, so the resulting record and state trace distance is at most $\eta$. In particular the ideal and actual record laws are within $\eta$ in TV, and the actual mean conditional trace distance at the same record is at most $2\eta$ by adding and subtracting the ideal conditional state weighted by actual probabilities. This gives a controlled finite-resource approximation even for noncommuting motion.

For a double well choose $A=Z$, $H=\Delta(I-X)/2$ and initial $X=+1$. One ideal pulse raises mean energy by $\Delta(1-e^{-g^2/(2\sigma^2)})/2$. At finite $K$ the error is at most $\Delta\eta$ and the exact battery loss equals the actual gain. The full energy distribution is unchanged step by step. This is conservation of the closed system's quantum energy, not constancy of the energy expectation obtained by conditioning on a single pointer record. Conditioning updates information about the sector too. The model needs a prepared low-entropy internal reservoir, does not create an unlimited heating supply, and does not claim that observed matter actually contains these variables.

## Check

Directly sum the one-pulse two-level transition probabilities, including endpoint shifts, and compare the energy ledger and overlap estimate.

## A smoother battery with prefix error of order 1/K

For the same support prepare a sine profile
$$
 \beta_{J+l-1}=\sqrt{2/(K+1)}\sin(\pi l/(K+1)),\quad 1\le l\le K.
$$
Extend by zero to the integer line and denote translation by $S$. The adjacent overlap is $\cos(\pi/(K+1))$ by the Dirichlet path eigenvector equation. Thus $\|(S^d-I)\beta\|\le |d|\pi/(K+1)$ by telescoping. In fact this profile minimizes the unit-shift error among normalized vectors on that support: the real part of the overlap is the Rayleigh quotient for the path adjacency divided by two, whose sine eigenvectors have eigenvalues $\cos(j\pi/(K+1))$.

Let $j_*=\lfloor J/2\rfloor$ and $D=\sum_j P_j\otimes S^{j-j_*}$ for matter-energy projectors $P_j$. The physical lifted circuit at every prefix agrees on the given initial states with $D^\dagger (U_{\rm pref}\otimes I)D$, where $U_{\rm pref}$ includes the ideal matter dynamics and pointer motions. The shifts cancel at intermediate steps and the occupied physical total sectors are complete. The infinite line serves only to compare vectors, with final shifts at most $J$ on the finite ladder. For every unshifted product of the battery with an arbitrary matter–pointer state the norm error under either controlled shift is at most $\lceil J/2\rceil\pi/(K+1)$ by orthogonality. Inserting the unshifted input and output in the factored expression gives the improved bound
$$
 \eta_{\rm sine}=2\lceil J/2\rceil\pi/(K+1).
$$
This also bounds record TV and joint record–matter trace distance, with the same factor of two for the mean conditional comparison. It holds for the first $M$ steps regardless of prefix length. It does not renew the finite pointer supply.

The lift follows [Åberg's ladder construction](https://arxiv.org/abs/1304.1060). Environmental hidden variables in stochastic wavefunction descriptions are discussed by [Gambetta and Wiseman](https://arxiv.org/abs/quant-ph/0307078), and conditional wavefunctions by [Dürr, Goldstein and Zanghì](https://arxiv.org/abs/quant-ph/0308039). Here these ideas are combined in a finite prepared ring with an explicit prefix estimate and an energy ledger. This is conditional localization of a bounded observable. It does not produce a spatial mass-density noise law, CSL or Diósi–Penrose dynamics.
