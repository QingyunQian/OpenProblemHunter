# Contact between Kelvin–Helmholtz layers need not flatten magnetic strength

## Answer and criterion

Two growing Kelvin–Helmholtz layers can overlap and mix extensively without making the strength nearly uniform across the reversals. In the experiment below they do **not** reduce the typical variation relative to a contemporaneous widely separated control. The extra condition concerns the variation of accumulated stretching and compression along the parcels that make up a complete reversal. It does not follow from exchange of material between the two interfaces.

Consider the induction equation with constant magnetic diffusivity $\eta$. Write $B=|\mathbf B|$, $\mathbf b=\mathbf B/B$ wherever $B>0$, and $D_t=\partial_t+\mathbf u\cdot\nabla$. Taking the scalar product with $\mathbf b$ and using $\nabla\cdot\mathbf B=0$ gives
$$
 D_t\ln B=G,\qquad
 G=b_i b_j\partial_j u_i-\nabla\cdot\mathbf u+
 \eta\left(\frac{\Delta B}{B}-|\nabla\mathbf b|^2\right).
$$
Here $\mathbf b\cdot\Delta\mathbf b=-|\nabla\mathbf b|^2$. In ideal MHD the direction instead evolves by $(I-\mathbf b\mathbf b^{\rm T})(\mathbf b\cdot\nabla)\mathbf u$. Strong turning is compatible with either large or small change of magnitude.

Take the material preimages $A$ of every point on an observed cut through a reversal, from forward field through backward field and back to forward field. Write $X(a,t)$ for the trajectory with initial position $a$. Define $D=1-B_{\min}/B_{\max}$ on this whole cut. Then
$$
 D\le\varepsilon
 \ \Longleftrightarrow\
 \operatorname{osc}_{a\in A}
 \left[\ln B(a,0)+\int_0^t G(X(a,s),s)\,ds\right]
 \le-\ln(1-\varepsilon),
$$
where oscillation is maximum minus minimum. This follows by integration and exponentiation. If the field vanishes on a nontrivial final cut it fails the test directly. The trajectory expression assumes nonvanishing fields along the histories. Oscillations in the initial log strength plus the time integral of the oscillation in $G$ below the right side are sufficient by the triangle inequality. For a uniform initial field and a 10% criterion the accumulated strain, compression and diffusion contributions together must vary by at most 0.10536. Large individual terms can cancel. Nearly constant **total** pressure alone allows gas and magnetic pressure variations to cancel and does not enforce this requirement.

The condition is attainable. In ideal incompressible MHD a transverse vector $B_1(\cos\phi,\sin\phi,0)$ depending on the third coordinate plus a uniform longitudinal field $B_g\hat z$ can propagate as one Elsasser sign with constant strength. Choose $\phi$ to turn from zero through $\pi$ and back and let $B_1>B_g$. The middle field then has negative dot product with the starting field. Uniform strength coexists with full turning when stretching is controlled. This example identifies the missing property, without attributing its production to a layer collision.

## Controlled layer comparison

Use the periodic square of side $2\pi$ in the frame moving with the mean stream. Take incompressible MHD with the field in velocity units,
$$
 \partial_t\mathbf u+\nabla\cdot(\mathbf u\mathbf u-\mathbf B\mathbf B)
 =-\nabla P+\nu\Delta\mathbf u,\qquad
 \partial_t\mathbf B=\nabla\times(\mathbf u\times\mathbf B)+\eta\Delta\mathbf B ,
 \qquad \nabla\cdot\mathbf u=\nabla\cdot\mathbf B=0 .
$$
The planar solution is also a translation-invariant solution of the corresponding 3D equations. It represents a subsonic, super-Alfvénic **velocity contrast**, and the absolute radial streaming speed can be increased by a uniform boost. There is no solar expansion or imposed relaxation. Both runs start with the same $\mathbf B=.15\hat x$ and stream jump about 2, well above twice the Alfvén speed. Use $\nu=\eta=.003$.

The stream profile is a pair of periodically continued $\tanh$ interfaces of width .115 centered at $a=\pi-s/2$ and $b=\pi+s/2$, with the spatial mean removed. Compare $s=.8$ with $s=\pi$ on the same box. Superpose the incompressible perturbation $(\partial_y\psi,-\partial_x\psi)$ with
$$
 \psi=.035\sum_{(y_i,\phi_i)=(a,0),(b,1)}
 [\cos(3x+\phi_i)+.35\sin(2x+\phi_i)]\,
 \exp[-d(y-y_i)^2/(2\cdot.32^2)],
$$
where $d$ is the shortest periodic displacement. Two passive markers $c,e$, initially unit-height Gaussians of width .15 centered on the respective interfaces, obey advection and diffusion with diffusivity .003. Use Fourier pressure projection, a strict two-thirds mask in each coordinate and three-stage third-order strong-stability-preserving Runge–Kutta. The two runs at $144^2$ and two at $192^2$ use 140 and 180 steps per unit time respectively. All comparisons use the same phase, viscosity and field. The separation changes the stream filling fraction and the proximity of each layer to its partner. This is a controlled spacing comparison, not an isolation of a force switched on exactly at first contact.

### How contact and reversal are measured

Measure local overlap $J=\int\min(c,e)/\int c$, using positive parts only in diagnostics to suppress small negative Fourier ringing. Also report the same formula after averaging each tracer along $x$, which overestimates pointwise overlap when the interfaces are wrinkled. We take $J>.1$ as substantial contact. A separate cut-level flag asks whether both dyes reach .1 at a common point on that cut. Neither threshold by itself is enough to distinguish mixing from diffusion. For diffusion alone the profiles have width $\sigma=(.15^2+2\nu t)^{1/2}$ and near-pair overlap $\operatorname{erfc}(.8/(2\sqrt2\sigma))$ up to negligible periodic images. This gives a check independent of the separated simulation.

At each sampled time and every $x$, traverse the periodic $y$ direction. Use consecutive forward samples $B_x/B\ge.8$ as boundaries and retain the intervening arc, **including both endpoints**, when its minimum $B_x/B\le-.6$ and its length is at least .15. This captures a full passage from within 37° of ambient through at least 127° and back. It imposes no strength cut, nor a requirement of an exact 180° field angle. Each distinct arc counts once even if several points reverse. Measure $D$ over the entire passage. We quote medians, the tenth percentile and the fraction with $D\le.1$. Adjacent cuts sample the same structures. Their counts measure sampling coverage, not independent statistical trials.

## Outcome

Here is the finer-grid result. The near and far columns are median $D$ for each spacing. The last column restricts the near case to arcs with both dyes locally present. The first and last rows compare the earliest recorded reversals with the end of the calculation.

| Time | $J$, near | $J$, far | diffusion alone, near | near | far | near arcs with both dyes |
|---:|---:|---:|---:|---:|---:|---:|
|1.5|.0248|<.001|.0242|.8088|.7499|none|
|3.0|.0619|<.001|.0469|.9311|.8652|.9512|
|3.5|.0846|<.001|.0551|.9423|.8921|.9663|
|4.0|.1069|<.001|.0636|.9428|.9139|.9718|
|5.0|.1350|<.001|.0809|.9411|.8774|.9555|
|6.0|.1484|<.001|.0982|.9371|.8243|.9506|

At $t=4$, 93 of 245 near arcs meet the two-dye criterion. Their median variation is .9718. The near ensemble's tenth percentile is .8824, so the large variation is not driven by just a few outliers. By $t=6$ the near ensemble still has 363 arcs but only seven meet the local marker threshold within their boundaries. The separate marker-restricted medians are most informative near $t=3$–4. No retained complete arc in either run at any sampled time met the 10% flatness criterion.

The near median does fall slightly between 4 and 6. The far median falls much further. A direct way to subtract the early difference is to compare $[D_{\rm near}-D_{\rm far}]_t-[D_{\rm near}-D_{\rm far}]_{1.5}$ using the medians. At $t=4$ the result is −.0300 at $192^2$ but +.0023 at $144^2$. A small initial flattening relative to the pre-existing contrast is unresolved. At $t=6$ it is **+.0539 and +.0521**, respectively. The raw near median is larger than the far median at all five sampled times from 4 through 6 at both resolutions. At the end $J=.1484$ at both resolutions compared with .0982 for diffusion alone. Hence the observed mixing neither establishes near-uniform strength nor produces a persistent reduction relative to the separated control. The values are measurements of this simulation family. Grid sensitivity of the individual cuts and changes in which arcs survive preclude treating the last digits as continuum error bounds.

The conclusion is that interaction alone is insufficient. It leaves open regimes where 3D propagation, compressive response or Alfvénic relaxation supplies the necessary cancellation. The exact trajectory criterion makes that qualification testable and specifies which terms a different successful regime would have to control.
