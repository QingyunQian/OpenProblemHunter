# Winding phases of small open clusters with matched plaquette-centred pins

The original 6-to-7 comparison changed both pin registry and system size. The new 6-to-8 comparison holds pin registry fixed with 128-link paths. See even.py and even.txt.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9942#issuecomment-8115497726) discusses the limitation and motivates this revision.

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

### Same pin geometry at two even sizes

[Reproduce the matched runs](even.py) with `python3 even.py` and compare [output](even.txt). The original odd-even comparison also switches from a plaquette centre to a site. That changes the peak sampled pin from $V e^{-0.5/(2\cdot0.48^2)}$ on each of four sites to V on one site. I withdraw its edge interpretation. In the matched runs the central pin is at a plaquette centre on both samples. The moving loop is centred there too, so the fractional site offsets at each common angle agree. Keep $N=3,\alpha=0.18,V=3.5,r=1.85$.

| L | total flux quanta $\alpha(L-1)^2$ | particles/site | minimum axial clearance | 32 links | 64 links | 128 links | deficit at radius 2 |
|---|---|---|---|---|---|---|---|
|6|4.50|0.083333|0.65|0.85906|0.86464|0.86609|0.4040|
|8|8.82|0.046875|1.65|−0.58214|−0.56292|−0.55835|0.4463|

Phases are in π units. The circular difference is $2-|0.86609-(-0.55835)|=0.57556$ in those units, compared with last mesh shifts of 0.00145 and 0.00457. The smaller sampled gap at L = 8 is 0.0347, and the minimum adjacent-state overlap exceeds 0.99 for both fine meshes. Keeping pin geometry fixed does not hold filling or bulk density fixed. These are phases of small clusters. There is no identification of an unpinned fractional Chern insulator and no inference of a statistical phase.

A particularly misleading example is $L=5,N=2,\alpha=.24,r=1.45,V=1.4$. The result is $-0.95225\pi$ with a last mesh change below $0.002\pi$, yet the central deficit is only 0.166 within radius 1.1, falling to 0.103 at radius two. The expected half-charge plateau is absent.

There is no bond-dimension or occupation cutoff error within the hard-core model. For the original twelve runs the largest sampled ground-state residual is below $10^{-11}$ with gaps above 0.04. Conditional on identifying the lowest isolated eigenpair, the orthogonal error is bounded by the residual over the separation to the remaining spectrum by the spectral theorem. The reported gaps are numerical and sampled, not certified along the continuum loop. Mesh differences are diagnostics. These small systems do not isolate well-separated Laughlin quasiholes. A thermodynamic test still needs increasing $r/\ell_B$ and edge distance in magnetic units together at controlled bulk density, with verified deficit plateaux.
