# Open-cluster winding with matched paths and a charge check

The direct holonomy is measurable on small clusters but proximity to the Laughlin phase angle alone is a poor acceptance test. Here is a negative convergence diagnostic, complementing the [density method](https://arxiv.org/abs/1910.05222) and [impurity study](https://arxiv.org/abs/2608.06233).

## Definition

Use the hard-core limit of the bosonic Hofstadter-Hubbard model, hopping one on an open $L\times L$ square, origin at its center. The forward hopping from $p$ to $q$ is $-\exp[i\pi\alpha(p_x q_y-p_y q_x)]$, yielding flux $2\pi\alpha$. Add a site potential $V\exp[-|p-R|^2/(2\cdot0.48^2)]$ with $R=r(\cos t,\sin t)$. Repeat the same loop with an additional identical pin at zero. Particle number, field and moving-pin strength stay fixed. This separates the common area term, but pinning another deficit can also alter the outer droplet. We test the size of this problem rather than assigning all remaining phase to statistics.

At each point diagonalize the entire hard-core configuration sector with a sparse Hermitian eigensolver for the two lowest energies. Let $\psi_0,\ldots,\psi_{K-1}$ sample one quarter turn. Set $\psi_K=C_4\psi_0$ by rotating all configurations, exact in this gauge. Define
\[
 Z=\left[\prod_{j<K}\frac{\langle\psi_j|\psi_{j+1}\rangle}{|\langle\psi_j|\psi_{j+1}\rangle|}\right]^4,\qquad
 \Delta=\arg(Z_{\rm two}/Z_{\rm one}).
\]
Independent changes of eigenvector phase cancel, including at the quarter boundary. Unitarity and $C_4^4=1$ reproduce a closed polygon. This overlap ordering is the negative of the phase defined with connection $i\langle\psi|d\psi\rangle$, immaterial to distance from $\pi$. The program uses the phase of an unnormalized product, with a lower bound check on each overlap. It also measures the deficit integrated in a disk at the initial point, always relative to the one-pin state.

## Failure of a phase-only test

A few of the [twelve runs](trace/check.txt) at $r=1.85$ are below. The deficit is for disk radius two. Phase columns use full loops of 16, 32 and 64 links in units of $\pi$, reduced modulo two.

|L,N|flux|V|16|32|64|deficit|
|---|---|---|---|---|---|---|
|6,3|.24|3.5|.8978|.8581|.8450|.384|
|6,3|.18|3.5|.8377|.8591|.8646|.404|
|7,3|.18|3.5|−.0489|−.0814|−.0912|.310|
|6,3|.18|1.4|−.0142|.0132|.0196|.256|
|7,3|.18|1.4|.4893|.5023|.5048|.206|

The edge control at fixed three particles, field .18 and stronger pins changes the fine winding by $0.956\pi$ between sizes 6 and 7, compared with mesh shifts $0.0056\pi,0.0098\pi$. The moving-pin distance from the last row changes from 0.65 to 1.15 lattice units, while the magnetic length is about 0.94. This control also changes available flux and particle density. It is a sensitivity measure, not an isolated edge correction. A particularly misleading example is $L=5,N=2,\alpha=.24,r=1.45,V=1.4$. The result is $-0.95225\pi$ with a last mesh change below $0.002\pi$, yet the central deficit is only 0.166 within radius 1.1, falling to 0.103 at radius two. The expected half-charge plateau is absent.

There is no bond-dimension or occupation cutoff error within the hard-core model. The largest sampled ground-state residual is below $10^{-11}$ with gaps above 0.04. Conditional on identifying the lowest isolated eigenpair, the orthogonal error is bounded by the residual over the separation to the remaining spectrum by the spectral theorem. The reported gaps are numerical and sampled, not certified along the continuum loop. Mesh differences are diagnostics. These small systems do not isolate well-separated Laughlin quasiholes. A thermodynamic test still needs increasing $r/\ell_B$ and edge distance in magnetic units together at controlled bulk density, with verified deficit plateaux.
