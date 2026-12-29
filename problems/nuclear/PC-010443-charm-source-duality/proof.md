# Compact–molecular duality under resolved production and reversible transport

## A negative identifiability result

Production data cannot determine the structure across the model class in the question. Even absolute yields admit a degeneracy with the same source, color probabilities and bath parameters. There is a resolution criterion for leaving this degeneracy.

CMS gives a prompt visible ratio $\rho=\mathcal B_X N_X/(\mathcal B_\psi N_\psi)$ of $1.08\pm0.49\pm0.52$ in PbPb at 5.02 TeV for $15<p_T<50$ GeV/$c$, compared with about 0.1 in pp. Both branching fractions refer to $J/\psi\,\pi^+\pi^-$. LHCb's proton–lead results use different rapidity and momentum cuts. I test the size and sign of the enhancement without combining the experiments into a single centrality scan.

## Two production channels

In the compact hypothesis take a diquark and antidiquark coupled to a singlet. In the molecular one use the charge-even combination of two colorless open-charm mesons. Couple both channels to the same $1^{++}$ quantum numbers. Retain their relative coordinate and use normalized form factors
$$
 \phi_s(r)=(\pi s^2)^{-3/4}\exp(-r^2/(2s^2)),\qquad
 s=c=0.8\ {\rm fm}\ \text{or}\ s=m=5\ {\rm fm}.
$$
The rms separations are $\sqrt{3/2}\,s$. This is a Gaussian size model, with no claim to the exact molecular scattering tail.

Use a normalized Gaussian density operator for the incoming relative degree of freedom with zero mean, one-axis variances $R^2,K^2$ in position and momentum and no mixed covariance. It exists for $RK\ge1/2$ in natural units (a rescaled thermal oscillator). Color neutralization is explicit. With probabilities $g_X,g_\psi$ the environment prepares the respective singlet branches, otherwise the pair stays open. One realization uses orthogonal bath flags and a rotation within the total singlet space to the required normalized color tensor in each branch. The two structural hypotheses use exactly the same probabilities, with unresolved spin and light degrees of freedom included in the weights.

In the selected branch the projection probability is
$$
 W_s=\langle\phi_s|\rho_{\rm rel}|\phi_s\rangle
 =[(R^2+s^2/2)(K^2+1/(2s^2))]^{-3/2}.
$$
Indeed the Wigner densities have covariances $(R^2,K^2)$ and $(s^2/2,1/(2s^2))$ per axis. Integrating their product times $(2\pi)^3$ gives the formula. Both momentum resolution and normalization matter. For illustration use $W_c$ as the short-distance production filter of the reference channel. This choice concerns the source coupling, without approximating the $2S$ eigenfunction by the oscillator ground state. Any common reference filter works for the equivalence.

### Energy accounting

Implement the projection in a fixed total four-momentum sector including the environment. The incoming relative Hilbert space is an internal multiplicity space of the source. Concretely take a countable orthonormal basis of internal configurations dressed with complementary spectator states at a common total energy. In this space map the normalized vector $\phi_s$ to the successful outgoing channel plus recoil, and an orthonormal basis of its orthogonal complement to distinct open-charm scattering states with bath records. There are infinitely many scattering directions and spectator labels on the same allowed shell. This isometry extends with auxiliary channels to a unitary within that shell. Equivalently the relative coordinate is an effective collective coordinate of an interacting source. No unbounded free kinetic energy of an isolated asymptotic pair is postulated at fixed total energy.

For example in the rest frame at energy $E=4.50$ GeV the outgoing momenta of a particle of mass $M_i$ and a massless recoil are opposite, of magnitude $(E^2-M_i^2)/(2E)$. For masses 3.872 and 3.686 GeV this gives 0.584 and 0.740 GeV, respectively. A neutral multiparticle recoil can instead have any kinematically allowed invariant mass, using the corresponding two-body phase space. The environment carries the complementary quantum numbers. This model permits energy redistribution in forming the hadron. Boost and acceptance selections can be identical under the two hypotheses.

## The duality

Writing $D_s=W_s^{-2/3}$,
$$
 D_m-D_c=\tfrac12(m^2-c^2)\left(K^2-\frac{R^2}{m^2c^2}\right).
$$
All sources with $R/K=mc$ are blind to the assignment, including mixtures with varying volumes and pair numbers. Equivalently the canonical rotation $(r,k)\mapsto(mc\,k,-r/(mc))$ exchanges the normalized states up to phase and preserves the source. This extends to any density operator invariant under that rotation. Across this locus the yield ordering reverses. At $R=4.4$ fm a $-10\%$ or $+10\%$ change in $K$ from $1.10$ fm$^{-1}$ gives $W_m/W_c=1.135$ or $0.903$, so the ambiguity can matter at finite precision too.

## Reversible evolution and numerical predictions

Let $p=(x,y,o)$ give the probabilities of $X,\psi$ and open charm for one correlated pair. Start at $(g_XW_s,g_\psi W_c,1-g_XW_s-g_\psi W_c)$. For integrated exposure $t$ in fm/$c$ at unit density use
$$
 x'=d_X(e_Xo-x),\qquad y'=d_\psi(e_\psi o-y),\qquad o'=-x'-y'.
$$
The generator conserves charm pairs, has nonnegative off-diagonal entries and is reversible with weights $(e_X,e_\psi,1)$. In a shell with rational relative bath weights, take corresponding numbers of microstates in each sector. Connect each hidden state uniformly to every open state at total exit rate $d_i$, and use symmetric reverse edges. Aggregation gives these equations with energy conserved at every edge. A common density multiplier merely changes the exposure.

For a resolved collision kernel take $d_X=0.060\,W_s(2,0.5)/W_c(2,0.5)$ and $d_\psi=0.43$ in inverse exposure units. The specified bath also lies on the duality locus. Even varying sequences of such kernels give identical generators under the two assignments. By uniqueness of evolution the two yield vectors coincide for all exposure histories. Both breakup and regeneration occur. A geometric breakup cross section would be an additional assumption.

Set $g_X=0.10$, $g_\psi=0.15$, $e_X=10^{-6}$, $e_\psi=3.2\cdot10^{-6}$ and use an illustrative $\mathcal B_X/\mathcal B_\psi=0.15$. These are scenario parameters held fixed in every row. The small regeneration weights permit a transient enhancement through stronger depletion of the denominator. At very large exposure the enhancement disappears.

|source|$R$ (fm)|$K$ (fm$^{-1}$)|$t$|$x$|$y$|$\rho_c$|$\rho_m$|
|---|---:|---:|---:|---:|---:|---:|---:|
|pp-like|1.6|.40|0|.02241|.03361|.100|.100|
|intermediate|2.4|.60|3.5|.004435|.001824|.365|.365|
|intermediate|3.2|.80|5|.001274|.0003033|.630|.630|
|PbPb-like|4.4|1.10|7|.0002682|.00003318|1.212|1.212|

The values are per correlated source opportunity. Common source multiplicities preserve equality of absolute yields. The enhancement factor is 12.1 for either structure. The comparison in scale illustrates overlap of the hypotheses, without a joint fit to nuclear modification factors or an inference of the actual formation rates.

## What removes the ambiguity?

For a calibrated common generator, its finite-time exponential is invertible. Given total pair yield and both absolute hidden yields one recovers the initial fractions. Even with only the ratio and fixed initial $y$, the final ratio is strictly increasing in initial $x$. Indeed propagate an initial perturbation $(+1,0,-1)$. After eliminating $o$, the pair $(\delta x,-\delta y)$ evolves by a matrix with nonnegative off-diagonals, so $\delta x>0,\delta y\le0$ at finite times. Thus a source off the locus separates the sizes for common calibrated collision dynamics. With a common unknown overall capture factor, two unfolded sources with unequal $W_m/W_c$ eliminate it by division. Independently calibrated collision kernels off the locus could also break the symmetry. An increase in the observed yield ratio alone cannot do so.

[References and reproducibility](README.md)
