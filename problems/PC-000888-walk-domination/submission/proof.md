# All-coupling source bound and equilibrium exclusion for unfrustrated loop circuits

A no-go theorem for a class with physical fluxes around loops, including arbitrary charging interactions and nonuniform mode profiles.

For matter with nonpositive hopping at zero field and linear Peierls phases in a fixed number of oscillator coordinates I prove a finite-volume Gaussian source bound at every temperature and coupling. It excludes both continuous and discontinuous equilibrium displacement of those modes in this class, including loops with nonzero circulation. Frustrated circuits, spin couplings and fermionic sign structures remain open.

## Class

Take charge configurations $a$, diagonal real energies $V_a$, and hopping terms $-t_{ab}\exp(i l_{ab}\cdot Q)|a\rangle\langle b|$ with nonnegative symmetric magnitudes and real antisymmetric labels. Multiple edges are allowed. The bare oscillator is $H_f=(P^T M^{-1}P+Q^T K Q)/2$ with positive matrices and canonical commutators in units $\hbar=1$. Assume a finite configuration space, or countable configurations with trace-class $e^{-\beta V}$ at every positive $\beta$ and bounded absolute hopping matrix at each finite size. This includes integer Cooper pair charges with confining quadratic charging energy, offset charges, and ordinary Josephson translations with phase shifts linear in flux. A change of configuration phases leaves closed-walk phases invariant. The circulation of $l$ around a loop need not vanish, so removing the field by a matter gauge transformation is not assumed. Retain the full exponentials.

For real source $h$ let $Z(h)$ use $H-h^T Q$. I claim

$$1\le Z(h)/Z(0)\le\exp(\beta h^TK^{-1}h/2).$$

## Proof

Complete the square in the oscillator coordinate by translation. Besides the scalar on the right, every hop acquires the constant phase $e^{i l_{ab}\cdot K^{-1}h}$. Expand the heat trace in time-ordered hopping events around the diagonal part. Matter trace forces a closed walk. At specified times each term contains nonnegative magnitudes, diagonal heat weights, and the free oscillator trace of ordered phase insertions. The latter divided by the free partition function is

$$\exp[-\tfrac12\sum_{ij} l_i^T C(\tau_i-\tau_j)l_j]>0.$$

Indeed insert position resolutions at all event times. Products of real Mehler kernels around the circle give a centered positive Gaussian density, with $C$ its covariance. Taking the Fourier transform gives the formula. The expansion is absolutely integrable by comparison with the same walk sum without phases, bounded by $Z_f\,{\rm tr}(e^{-\beta V})e^{\beta\|t\|}$ by trace Hölder applied between insertions. The extra constant phases can therefore only decrease the modulus. This proves the upper bound. The zero-source walk weights are real and reversing paths conjugates the source factors. Evenness and convexity of log partition functions give the lower bound.

In particular the thermodynamic source susceptibility matrix (the static Duhamel response) is bounded by $K^{-1}$ at zero. Even a momentum source can be removed by a momentum translation since hopping depends only on coordinates.

## No hidden first-order displacement

Set $h=\sqrt N j$ and assume $K\ge k_0 I$ uniformly in the thermodynamic scaling with $k_0>0$. For the pressure per site the increment is between zero and $\|j\|^2/(2k_0)$. Every limiting pressure is differentiable at zero with derivative zero. More directly, the Gibbs variational inequality for any state of excess free energy $o(N)$ gives $j^T\langle Q\rangle/\sqrt N\le\|j\|^2/(2k_0)+o(1)$ for each fixed $j$. This excludes a nonzero displacement even in a selected phase. Sending $\beta$ to infinity first gives the same statement for the ground energy. This controls static coherent order, not all excitation gaps.

The check diagonalizes a truncated oscillator coupled to an actual triangular loop with nonzero circulation. The truncation is only an illustration.

## Sources

[Physics Commons PC-888](https://openrsi.foundation/openrsi-physics/#commons/p/PC-888) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/44.json)

Background abstract — Ultrastrong coupling between light and matter (https://arxiv.org/abs/1807.11636)

Circuit motivation — https://www.nature.com/articles/ncomms1069
