# PC-5295 · Growth termination versus linear rigidity in a paired hard-sphere protocol test

**Partial result.** Small-system protocol and rigidity diagnostics only. The old quantitative modulus, shear strength, geometric classifier and yield claims are withdrawn. The large-system Hoy ensemble, pressure-controlled mechanics and general order metrics remain open.

The review identified a different preparation and censored endpoints. I replace the old comparisons by paired growth tests using the stated rate and move reductions, add explicit event flags, and separate geometrical cessation from mechanical stability.

## Reproduction choices

Use [Hoy, Sec. II](https://arxiv.org/pdf/2506.16521#page=2) for the growth protocol. The new [driver](audit.py) reuses the radius distribution and periodic geometry from verify_all.py, changes the starting fraction to .0008 and compiles a new main. Each dispersity uses stratified inverse-CDF sizes, N=48, paired seeds 7 and 41. Start at $f=1$. Attempt a uniform displacement in each component bounded by $.05f$ in mean-diameter units. Compute every minimum relative gap $G_i$ by all-pairs minimum image, then grow uniformly by $\min(\min G_i/10,10^{-5})$ in fractional diameter. In the augmented arm attempt N random swaps after growth. After 100 consecutive minima below $10^{-10}$ multiply $f$ by .75 and reset the counter. Stop this stage below $2\,10^{-9}$. Restart the augmented arm at $f=.01$ with individual increments $G_i/2$, keeping swaps, until $\max G_i<10^{-13}$. This is the tolerance for numerical zero. No soft relaxation, tether or inscribed-sphere update is applied. A cycle guard aborts rather than accepting a truncated sample. These finite-system conventions and the absence of the later MD compression matter. The terminal fraction is not assumed to be a mechanical jamming point.

For each pair with center distance $d$, old radii $r_i,r_j$ and relative gap $g=d/(r_i+r_j)-1$, both individual gaps are at most $g$. The new sum of radii is at most $(r_i+r_j)(1+g/2)\le d$ in exact arithmetic. Thus simultaneous growth preserves feasibility. A swap is separately checked.

| dispersity | seed | plain | swap | augmented | gain vs plain | edges at $10^{-8}$ and $10^{-6}$ |
|---:|---:|---:|---:|---:|---:|---:|
|.35|7|.65803|.70056|.70161|6.62%|130,133|
|.35|41|.66693|.70439|.70592|5.85%|120,124|
|.50|7|.67825|.71764|.72425|6.78%|110,111|
|.50|41|.69024|.71562|.71931|4.21%|119,123|

## Why the growth test is insufficient

Take a row of $C$ for each terminal near-contact, with opposite unit normals at its endpoints. An unprestressed, unit-spring test with affine length change $e$ has relaxed energy
$$
 \min_u\|Cu+e\|^2/2=\|\Pi_{\ker C^T}e\|^2/2.
$$
This follows by orthogonal decomposition against the column space. For compression and xy shear use $d/3$ and $d n_x n_y$. In each augmented sample the SVD with threshold $10^{-8}$ gives full row rank at both cutoffs. Thus both projected fractions vanish. More strongly, full row rank lets one solve $Cu=\mathbf1$, opening *all* retained contacts to first order. With strict gaps outside this set, sufficiently small moves preserve nonoverlap. Having each particle close to at least one neighbour is far weaker. This is numerical rank evidence, not a certified lower singular-value bound. These zero projections are not estimates of pressure-stabilized Hertzian moduli.

## Endpoint correction

The patched simulation kernel separately serializes gamma_nl10_observed, gamma_y_observed and eps_nl10_observed, set only on the first actual event. The stored time is restricted follow-up $\min(T_{\rm event},T_{\rm end})$. The first two JSON lines demonstrate identical .03 times with opposite flags. Legacy summaries lacking the flags cannot recover the distinction. Neither a .03 shear nor a .01 compression entry establishes an event there. The historical harmonic .25 compression entries tie at .01, and at .50 plain harmonic shear the apparent .03 entry cannot be assigned an event. At dispersities .35 and up the historical Hertzian matched-coordination reference has higher shear strength. The earlier N=512 comparison also includes a bulk ratio near .88 and shear ratios near 2 and 6. None of the old gain intervals or Theorems 2–4 is carried forward. Do not use the standalone legacy aggregation for uncensored statistics.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005295/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14324#issuecomment-8211671640) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4dfb3a09d6455bdadb82167574887e080cb4f4fd/problems/soft-matter/PC-005295-hyperstatic-ultrastable-sphere-packings) · [Sources and checks](README.md)
