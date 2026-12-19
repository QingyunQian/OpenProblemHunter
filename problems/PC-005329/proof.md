# Integer and fractional local carriers with identical pressure at every uniform BQS source

[PC-5329 · Diagnosing hadronic versus partonic degrees of freedom from gauge-invariant thermodynamic observables](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5329) · Full solution

## What the uniform equation of state can identify

For physical-mass QCD, uniform chemical potentials couple to total conserved charges. In finite volume, sufficiently complete dependence on imaginary chemical potentials determines canonical weights of integer total charge sectors by Fourier inversion. This information need not identify the charges of local carriers. Here is a counterexample retaining positive Boltzmann weights, finite range and the three physical flavor charge assignments. The motivation is the distinction between bulk thermodynamics and delocalization in Fukushima, Kojo and Weise. The construction is independent of any dense-matter approximation.

Consider a periodic array of cells with oriented links. Give a link an internal state $e=0,\pm1$. Write $D_i$ for outgoing minus incoming link values. A cell in the first model is empty or carries one of $u,d,s$ or their antiparticles. Let $t_i=0,1,-1$ be its signed quark count. Define
$$q_i=(B_i,Q_i,S_i)=(t_i/3,n_{u,i}-t_i/3,-n_{s,i}),$$
where flavor counts are signed. Impose the local constraint $t_i-D_i=0\bmod 3$. Use, for example, a sum of positive flavor costs, a link cost $J e^2$ and a nearest-neighbor occupation repulsion. Keep every allowed configuration at finite energy. Opposite endpoints of a string can carry fractional charges. All three total charges are integral since $\sum D_i=0$.

In the second model keep the internal states, allowed configurations and energies. Couple the probes to **integer** local carriers
$$q'_i=q_i- (1,-1,0)D_i/3.$$
Equivalently tabulate at each vertex the allowed integer multiplets conditional on the incident link states. This defines an interacting integer-charge gas with internal multiplicities. On a ring $|D_i|\le2$ so its baryon numbers are only $0,\pm1$ and the nonzero ones include neutron-like, proton-like and strange assignments. One can stack such rings in three dimensions with finite transverse occupation interactions. Link states are neutral in the second description. No signed or complex species coefficients are required.

For every allowed configuration $\sum q_i=\sum q'_i$. Therefore the two traces of $\exp[-H/T+\sum_i h\cdot q_i]$ agree term by term for every uniform $h$, including imaginary sources. This survives all temperature derivatives, arbitrary common finite-range changes in the energy on the allowed configurations, and any thermodynamic limit where pressure exists. At zero source the two systems have identical configuration probabilities.

## Why local measurements distinguish them

Use an array of at least three cells. A single link of value one with a quark and antiquark at its ends and all other links and cells empty is allowed. At positive temperature the probability $p_i$ of nonempty occupation is positive. The real part of the one-cell expectation of $\exp(2\pi i B_i)$ is exactly $1-3p_i/2$ in the fractional model and one in the integer model. A unitary preserving each local charge measurement cannot interchange them. The models differ in their specified local source couplings, even though the zero-source energies agree. This freedom to shift charge by a lattice divergence is precisely the ambiguity. It is absent if the full local probe dictionary is supplied independently.

Take $m$ independent copies, each with the same pressure contribution, using the fractional prescription for $k$ of them. Uniform pressure per copy is fixed, while the share assigned to that prescription is $k/m$ and its mean local characteristic-function deficit is $3kp_i/(2m)$. The possible shares are dense in the unit interval. This statement concerns attribution by carrier description, not a claim that a decomposition of interacting pressure is intrinsically defined.

A useful contrast is a positive independent Boltzmann gas with only baryon magnitudes $0,1/3,1$. In that restricted model the share of baryon variance from fractional carriers is $9(1-\chi_4^B/\chi_2^B)/8$ for nonzero variance, by differentiating the cosh terms. The construction shows why promoting this formula to a model-independent fraction fails even given every higher uniform derivative.

## Scope

This answers the non-identifiability alternative for effective interacting carriers. It does not assert either Hamiltonian is microscopic QCD or extract a numerical crossover fraction from lattice data.

## Sources

- [Fukushima, Kojo and Weise, Hard-core deconfinement and soft-surface delocalization](https://arxiv.org/abs/2008.08436)
