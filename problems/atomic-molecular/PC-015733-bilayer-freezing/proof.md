# PC-015733 | The large-separation freezing law and layer locking of an antidipolar bilayer

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Regime and prediction.** At zero temperature and large separation $h$, the leading shift of a nondegenerate monolayer coexistence point is algebraic, proportional to $h^{-5}$, despite the zero uniform dipolar interaction and exponentially small energy of static lattice registry. In the acoustic regime the layers freeze together. A homogeneous liquid–solid pair of layers lies above the coexisting two-liquid and two-solid states. The preferred translation of aligned triangular solids at first order in interlayer coupling is hollow stacking. This is an asymptotic prediction, not a numerical phase diagram around $h/r_0=0.75$.

## Inputs and expansion

Let $D=C_{\rm dd}/(4\pi)>0$, $m$ the particle mass, and $n$ the **per-layer** density. Hold the intralayer potential including $C_{12}$ fixed. Across the layers,
\[
 W_h(r)=D\,\partial_h^2(r^2+h^2)^{-1/2},
 \qquad W_h(q)=2\pi Dq e^{-qh}
\]
using the planar Fourier transform without normalization on the forward transform. This follows by Fourier transforming the three-dimensional Coulomb equation in the plane. If a direct core $C_{12}(r^2+h^2)^{-6}$ is also included its spatial integral is $\pi C_{12}/(5h^{10})$, subleading here.

Assume the isolated phases are an ordinary Galilean superfluid and a defect-free triangular crystal with one particle per cell, with a single longitudinal sound pole exhausting the leading density weight and positive speeds. At frequencies of order $q$ the magnitude of the imaginary-frequency density susceptibility in phase $i$ is then
\[
 X_i(q,i\omega)=\frac{n_i q^2/m}{\omega^2+c_i^2q^2}+o(1).
\]
This follows by writing $\delta n=-n\nabla\cdot u$ and kinetic energy density $mn|\dot u|^2/2$. Only longitudinal displacement couples at this order. For monolayer energy per area $f_i(n)$,
$c_l^2=n f_l''/m$ and $c_s^2=(n^2 f_s''+G_s)/(mn)$ with shear modulus $G_s$ in two dimensions. Using only compressibility for the solid would miss an essential effect.

The squared-velocity matrix has diagonal $c_i^2,c_j^2$ and off-diagonal $b=\sqrt{n_i n_j} W_h(q)/m$. The sum of its two positive eigenvelocities is
\[
 [c_i^2+c_j^2+2\sqrt{c_i^2c_j^2-b^2}]^{1/2}
 =c_i+c_j-\frac{b^2}{2c_i c_j(c_i+c_j)}+O(b^4).
\]
The transverse branch cancels. Integrate the difference times $\hbar q/2$ over $d^2q/(2\pi)^2$. The $q^4$ moment of $e^{-2qh}$ is $3/(4h^5)$, so the correction per area for **both layers together** is
\[
 -A_{ij}/h^5+o(h^{-5}),\qquad
 A_{ij}=\frac{3\pi\hbar D^2 n_i n_j}{8m^2c_i c_j(c_i+c_j)} .
\]
The sign is independent of reversing the dipolar coupling in this term. The same coefficient follows directly from second order in the interlayer density coupling, $-\hbar\int d^2q\,d\omega\,W_h^2 X_i X_j/[2(2\pi)^3]$, with full monolayer responses. The transform selects $q=O(1/h)$, where the coupling relative to the elastic constants is $O(h^{-1})$. The acoustic measure contributes $h^{-3}$. Higher harmonic interactions thus contribute smaller powers, and nonlinear local strain vertices are irrelevant by derivative counting in $2+1$ dimensions (each strain has scaling dimension $3/2$). This uses nonsingular elasticity away from additional soft modes. It does not require a weak intralayer interaction.

## Coexistence and simultaneous freezing

Let $n_s>n_l$ solve the isolated common tangent at $\mu_0$, with positive $f_i''$. Set $B_i(n)=3\pi\hbar D^2 n^2/(32m^2 c_i(n)^3)$, half the identical-pair coefficient. The corrected symmetric branch per layer is $f_i(n)-B_i(n)/h^5$. Equating the two minimized grand potentials gives
\[
 \mu_*=\mu_0+\frac{M}{h^5}+o(h^{-5}),\quad
 M=\frac{B_l(n_l)-B_s(n_s)}{n_s-n_l},\quad
 n_i(h)=n_i+\frac{M+B_i'(n_i)}{h^5 f_i''(n_i)}+o(h^{-5}).
\]
Here smooth acoustic data on each metastable branch are assumed. These formulas expose the dependence on the core through only isolated-layer inputs. The chemical potential increases when $c_s/c_l>(n_s/n_l)^{2/3}$. No specific shear modulus is inferred from liquid data. A small density jump amplifies this shift and requires correspondingly larger $h$ for perturbation theory to apply.

An asymmetric pair cannot preempt this crossing at this order. Indeed,
\[
 A_{ls}/\sqrt{A_{ll} A_{ss}}=2\sqrt{c_l c_s}/(c_l+c_s)\le1.
\]
The mixed grand potential exceeds the average of the two pure bilayer potentials by $[(A_{ll}+A_{ss})/2-A_{ls}]/h^5$ to leading order, strictly positive for different densities. This comparison allows separate optimization of both densities, whose reoptimizations cost only second order in the small shift. Hence, assuming no other degenerate phase, a nonzero monolayer jump persists for sufficiently large separation. At equal conserved mean densities between the endpoints both layers can meet the constraint by sharing liquid and solid regions. Macroscopic interface cost per area vanishes for the integrable interaction tail.

## Registry is a distinct, smaller effect

For two identical translated triangular lattices of broken-symmetry mean density with coefficients $n_{\bf G}$, first order in $W_h$ gives
\[
 E_{\rm reg}/\text{area}=\sum_{\bf G\ne0}|n_{\bf G}|^2\,2\pi D|{\bf G}|
 e^{-|{\bf G}|h}\cos({\bf G}\cdot d).
\]
The nonzero first star dominates this sum at large $h$. With $d=s a_1+t a_2$ in direct primitive vectors separated by $60^\circ$, the first-star factor is $2[\cos(2\pi s)+\cos(2\pi t)+\cos(2\pi(s+t))]$. Its minimum is $-3$ at $s=t=1/3$ or $2/3$, from the squared modulus of $1+e^{2\pi i s}+e^{-2\pi i t}$. Symmetry fixes these stationary points, and the positive Hessians and exponentially smaller derivative tails keep them minimal at large $h$. Generic irrational twists lose the negative first-star energy. In the long-wave second-order energy any angular structure of the identical longitudinal responses also favors alignment by the autocorrelation inequality $\int X(\theta) X(\theta+\phi)d\theta\le\int X^2 d\theta$. The leading isotropic acoustic term alone is indifferent to translation and orientation. The stacking prediction is at leading static order only, with no all-orders bound on the exponentially small translation dependence.

The script tests the acoustic coefficient by unexpanded velocity integration and evaluates a converged reciprocal sum for point sites. Its example sound speeds are test inputs. Actual numerical shifts at $C_{12}/(E_0r_0^{12})=0.103$ require accurate branch derivatives, longitudinal solid speed and the small density discontinuity. No extrapolation to closely spaced layers or a supersolid with multiple sound poles is made.
