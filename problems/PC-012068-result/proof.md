# Positive curved-spacetime flash histories by reference splitting and bounded linear probes

A constructive extension on a fixed globally hyperbolic spacetime with a chosen Hadamard reference and specified probe programs.

I give an invariant positive realization of dynamical subtraction when a component of the reference is dark for the available probes. I also construct a linear Klein–Gordon probe model in finitely many curved spacetime laboratories with unbounded Poisson counts. In the latter model a uniform likelihood comparison gives positivity of every flash history and causal marginals even though the field representative after projection may be signed.

## Evolution and records

Use a real free Klein–Gordon field on a fixed globally hyperbolic spacetime, with ordinary propagation absorbed into the interaction picture via the causal propagator. Use finitely many relatively compact laboratories. The number of qubits in each realization is finite but need not be bounded over realizations. Initially the registers are in the all-zero state $`o`$. Denote the chosen field reference by $`\omega`$, set $`\Omega=\omega\otimes o`$ and let $`\mathcal U`$ be ordinary joint conjugation. Define

```math
D_{\mathcal U}(X)=\mathcal U(X-\Omega\,\mathrm{Tr}X)+\Omega\,\mathrm{Tr}X.
```

Equivalently use the dual action on normal functionals. In a picture with free evolution the two references at the input and output cuts are the ordinary free transports of the same state. The map fixes that reference, preserves trace and satisfies $`D_{\mathcal V}D_{\mathcal U}=D_{\mathcal V\mathcal U}`$. Thus it has the same spacelike interchange law as the ordinary dynamics.

For a cylinder of completed records with projector $`\Pi_h`$, use the trace of $`\Pi_h D_{\mathcal U}(\rho\otimes o)\Pi_h`$. Completed records never interact again. Writing $`p_\nu`$ for ordinary history probabilities, this is

```math
p(h)=p_\rho(h)-p_\omega(h)+{\bf1}_{h\text{ all silent}}. \tag{1}
```

The last term also equals one for the empty history. Each of the three laws is consistent under summing out records. Hence normalization and consistency are linear identities, and positivity is the issue to prove. For a positive-probability history keep its projector, the initial data and the ordinary evolved branches. Append records by the joint projectors, dividing the new joint weight by the old weight. The conditional field functional is the corresponding projected joint expression divided by $`p(h)`$ and traced over completed registers. Never restart subtraction using that normalized field functional alone.

## A positive realization on ordinary states

Suppose $`\delta`$ is a field state for which every allowed probe leaves $`\delta\otimes o`$ invariant. Choose a fixed $`0<c<1`$ and another state $`\eta`$, and let

```math
\omega=(1-c)\eta+c\delta,\qquad \rho=(1-c)\eta+c\tau
```

for arbitrary normal $`\tau`$. Substitution gives the exact identity

```math
D_{\mathcal U}(\rho\otimes o)=(1-c)\eta\otimes o+c\,\mathcal U(\tau\otimes o).
```

This is a positive instrument with a retained classical branch. The passive branch never clicks. The active branch uses ordinary instruments. After any history use Bayes weights proportional to $`(1-c){\bf1}_{h\text{ all silent}}`$ and $`c p_\tau(h)`$ and condition the active state by its ordinary Kraus map. This supplies actual positive conditional states. The reference corresponds to $`\tau=\delta`$. The subtraction is nonzero if $`\eta`$ clicks ordinarily. The admissible convex set contains arbitrary finite-energy excitations or coherent displacements in the active part, including states entangled between laboratories.

For explicit probes choose pairwise spacelike small double cones $`O_i`$ with slightly larger pairwise spacelike buffers. Set $`X_i=\Phi(f_i)`$ for real smooth compact smearings in $`O_i`$, chosen with independent causal solutions. A qubit rotation $`\exp[-ia F(X_i)\otimes\sigma_y]`$ with smooth bounded $`F`$ zero on $`[-1,1]`$ and nonzero on $`[2,3]`$ gives the common dark state by the preparation below. Allowed settings include any strengths and rotations of this form with the same dark interval. Treat a whole buffered coupling as the operation region. Operations in different laboratories commute. A change of settings in a spacelike laboratory drops out on summing its records, separately in each branch. No pointlike control of an extended operation is assumed.

## A family of Hadamard preparations

Start with a centered regular quasifree Hadamard state. The mutually commuting $`X_i`$ have a nonsingular joint Gaussian law. Indeed any real null combination has zero commutator with all test fields by the uncertainty inequality, contrary to the independent solution condition. One may choose independent smearings by using nonzero solutions with disjoint Cauchy supports. Act on the cyclic vector by a nonzero product of smooth compactly supported spectral functions of the $`X_i`$ and normalize. This gives positive states supported in any desired product of open intervals. Use intervals inside $`(0,1)`$ for $`\delta`$ and inside $`(2,3)`$ for $`\eta`$.

The two-point singularity is unchanged. Fourier expand both spectral factors flanking the two fields in the expectation. In a Gaussian expectation the contraction of the two inserted fields gives their original two-point function times the squared norm of the new vector. Every other term pairs each insertion with a smooth smeared two-point function or smeared commutator. The coefficients integrate absolutely by rapid Fourier decay, since at most quadratic factors of the Fourier variables occur in addition to bounded Weyl expectations. The difference after normalization is smooth. Finite mixtures retain the Hadamard property. These arguments also cover finite smooth rotations of the prepared vectors.

## A second realization with linear field couplings

Here even a common dark component is unnecessary. Choose the reference supported on $`0<X_i<1`$ for all cells and a signal state on $`2<X_i<3`$ as above. Allow their convex mixtures and mixtures within the signal class. Sprinkle readout points with the spacetime Poisson measure in relatively compact future subregions of each buffer chronologically after its coupling region. Each point carries a fresh qubit. Conditional on the exogenous geometry, use angles $`a_j`$ with $`\sum_j a_j^2\le 1/100`$ over all cells. For example allocate each of $`M`$ cells a budget $`1/(100M)`$ split evenly among its realized candidates, allowing any setting to reduce each share. All geometry and budgets are sampled before the experimental settings. There is no conditioning on a bound for the count.

Use $`\exp[-ia_j X_{i(j)}\otimes\sigma_y^{(j)}]`$. All these operators commute. They may be implemented using spatially smeared initial data on a small Cauchy patch in each laboratory. For a smooth spacetime implementation put the pulses in successive short time strips in that buffer, before the readouts. The same field observable can be represented in each strip. For a solution $`u=E f_i`$ apply the wave operator to $`\chi u`$, where $`\chi`$ switches from zero to one across that strip. Retarded and advanced solutions are $`\chi u`$ and $`(\chi-1)u`$, respectively, up to the convention for $`E`$. Finite propagation and the buffer allow the same local patch to be enlarged slightly over this short interval. Smooth switching works for any finite number of strips. The time-ordered linear coupling within one strip differs from the Weyl pulse by a scalar phase since the field commutator is central and $`(\sigma_y^{(j)})^2=I`$. Its interaction densities commute at spacelike separation. This establishes independence of interpolating cuts, with no common foliation needed to order the different laboratories. The physical switching supports are part of the apparatus.

For fixed field values $`z_i`$ the ordinary history kernel is a product of $`\sin^2(a_j z_i)`$ on hits and $`\cos^2(a_j z_i)`$ on misses. Integrate against the joint spectral law, without assuming independent field values. For a nonempty hit set $`H`$, reference probability is at most $`\prod_{j\in H}a_j^2`$. On the signal window each hit has probability at least $`(2-8/600)^2 a_j^2`$ by monotonicity and the cubic sine bound. The entire silent product is at least $`1-9\sum a_j^2\ge0.91`$. Thus signal probability dominates reference probability for every such string, including zero-strength settings. All silent strings have nonnegative weight in (1) directly. Affinity and marginalization prove the assertion for all mixtures and cylinders. A single active probe distinguishes a signal from the reference with positive probability. This second construction guarantees positivity for the stated records, without asserting positivity for an arbitrary subsequent field POVM.

## Operational scope

The variable settings are local probe strengths, omission and local processing of records. They do not redistribute unused budgets. A marginal in any set of cells is independent of all settings in the other spacelike cells because summing a bit replaces its factor by one. This holds before Poisson averaging and separately in both ordinary laws of (1). Later choices on fresh probes cannot change earlier marginals. The same argument applies to any additional allowed spacelike operations with normalized, commuting ordinary instruments in both branches that preserve the indicated domain. The detector region includes its past field coupling. Treating a late readout as a remote control over an earlier pulse is excluded. No conclusion for an unrestricted algebra of interventions on signed field functionals is needed or asserted.

## Context and sources

The subtraction and whole-history rule follow Piccione, Eqs. (19) and (43)–(45). The additions are two sufficient positivity mechanisms, a Hadamard preparation construction, and explicit control of the settings on which the operational statement holds. Juárez-Aubry, Kay and Sudarsky provide related background on Hadamard regularity of collapse models.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12068) · [arXiv 2610.10980](https://arxiv.org/abs/2610.10980) · [arXiv 1708.09371](https://arxiv.org/abs/1708.09371)
