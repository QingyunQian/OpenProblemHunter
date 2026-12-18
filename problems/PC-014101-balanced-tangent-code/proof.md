# Balanced link tangents and the scalar constraint on a flat slice

I use two spatial dimensions and a local lattice matter theory with a specified improvement of its energy density. The result concerns the spatial, linearized Hamiltonian constraint, not Lorentz invariance or a dynamical Einstein equation. The improvement is an explicit model choice. There is no assumption that a generic lattice vacuum has half-space boost modular flow.

## One code for all cuts

A logical link consists of two endpoint qubits. In its matter basis use
$$m_0=\cos u|00\rangle+\sin u|11\rangle,\quad m_1=\partial_u m_0,\qquad 0<u<\pi/4.$$
Write $c=\sin(2u)\log\cot^2u>0$ for the endpoint entropy derivative in nats. The geometry link is a pair of dimension $D+1$ with
$$g_0=\cos v|00\rangle+\sin v\,D^{-1/2}\sum_{k=1}^D|kk\rangle,\quad
g_1=\partial_v g_0,\qquad v=\pi/4.$$
Its endpoint entropy is $s=\log 2+(\log D)/2$ with derivative $b=\log D$. Choose $A=b/\sqrt{b^2+c^2}$, $B=c/\sqrt{b^2+c^2}$ and $\cos\theta=A,\sin\theta=B$. Map
$$m_0\mapsto m_0 g_0,\qquad
e^{i\theta}m_1\mapsto A\,m_1 g_0-B\,m_0 g_1.$$
The two other basis states map to themselves times $g_0$. This is an isometry. Group all factors by endpoint, with a local erasure code if desired: embed each qudit in odd prime dimension $q$ and encode $|i\rangle\mapsto q^{-1/2}\sum_x|x,x+i,x+2i\rangle$ modulo $q$. Any two shares recover by linear inversion and subtracting the missing affine share value from the redundant coordinate (equivalently each missing share is maximally mixed with zero cross terms). Spatial cuts keep entire endpoint groups together.

Even erasing the geometry registers, the decoded matter channel differs from identity by at most $2\sqrt{2}B$ in diamond norm per link: compare the two isometries on the exceptional vector, whose difference has norm $\sqrt{2}B$, then trace. On $n$ links use telescoping and choose $D$ so $nB\to0$. For any spatial split each side can decode its own endpoint matter with the same bound, discarding the other side. This is approximate complementary recovery of the respective subsystems, not recovery of all matter from either half.

Take vacuum $\bigotimes m_0$ and product perturbations with link tangent $f_e e^{i\theta}m_1$ for arbitrary real $f_e$, normalized at finite parameter. On a crossing link both the input and the decoded matter entropy have derivative $Ac f_e$. The geometric contribution has derivative $-Bb f_e=-Ac f_e$. Indeed the encoded state agrees through first order with the product of the two individually varied states. Endpoint entropies there are differentiable on full support. Noncrossing links give zero derivative (new squared Schmidt weights of order $t^2$ contribute $O(t^2|\log t|)$). Thus the entropy split and cancellation hold through first order **exactly on every finite cut**, even if the logical rather than decoded entropy is used. The small recovery error coexists with a finite entropy derivative because dimension grows.

## Spatial realization and matter energy

Put short links of length $\ell$ at uniformly spaced midpoints in a large planar box with equally spaced unoriented directions at each midpoint. Denote density counting directions by $\rho$ and set $\kappa=2\rho\ell/\pi$. Use $f_e=f(x_e)$ for arbitrary smooth compactly supported real $f$. Take midpoint mesh $o(\ell)$, angular mesh tending to zero and then $\ell\to0$, with the box large enough around the support. The number of crossing links weighted by $f$, divided by $\kappa$, tends to $\int_C f\,dl$ for every straight line $C$. For direction $w$ the midpoints lie in a strip of width $\ell|w\cdot n_C|$. The grid area error for a bounded strip is $O(\text{mesh})$, the line averaging error after rescaling is $O(\ell)$ and the angular mean of $|w\cdot n_C|$ is $2/\pi$. The same rule on finite segments calibrates length. Thus the reference area law is flat with $1/(4G)=\kappa s$ in cutoff units.

For clarity specify the local matter density independently of the cut. Let the Hamiltonian be the sum of gapped bond projectors $h_e=1-|m_0\rangle\langle m_0|$ and choose
$$T_{00}(x)=\sum_e\left[h_e\,\delta(x-x_e)+\frac{\kappa c}{2\pi\rho}O_e\,\Delta\delta(x-x_e)\right],\quad
O_e=(|m_0\rangle\langle m_1|+\mathrm{h.c.})/2.$$
This is a local distribution, or one may use smooth compact mollifiers shrinking with the cutoff. Its integral is exactly the positive Hamiltonian with the stated unique vacuum. The improvement is a spatial divergence; a local continuity current for it is minus the same coefficient times $\dot O_e\nabla\delta$, since each $h_e$ is conserved. It makes the vacuum-to-excitation energy matrix element a quadrupole. No choice of density depending on the cut or on $f$ is made.

The first variation of $h_e$ vanishes and that of $O_e$ is $Af_e$. Consequently in the smooth continuum description
$$\delta\langle T_{00}\rangle/\kappa=Ac\,\Delta f/(2\pi),\qquad
\delta S_m(C)/\kappa=Ac\int_C f\,dl.$$
These formulas mean convergence of the normalized densities against smooth tests and the strip limit above. In particular for every half-space the continuum matter first law on these tangents equals $2\pi$ times the first moment of the energy variation about the cutting line, by two integrations by parts. This is verified for this stress choice rather than inferred from a relativistic vacuum theorem.

## Scalar constraint

The isotropic length variation determined by all cuts is reproduced by $h_{ij}^{\rm geom}=-2Ac f\,\delta_{ij}/s$ about the Euclidean metric. At a time-symmetric slice
$$\delta R=\partial_i\partial_j h_{ij}^{\rm geom}-\Delta h_{ii}^{\rm geom}
=2Ac\,\Delta f/s=16\pi G\,\delta\langle T_{00}\rangle.$$
Equivalently take two normal derivatives of the line data and invert the scalar Radon transform. Fourier slices recover every nonzero wave number; these compact variations have zero integrated energy at first order as required at a vacuum minimum. The coefficients agree at leading **nonzero** order: multiply both sides by $s$ before the continuum limit. The construction is weak gravity with cutoff-dependent $G$, not a fixed-$G$ continuum limit. It realizes all compact conformal test profiles, not arbitrary state perturbations or a universal microscopic derivation of the improvement.

## Check

The script checks the entropy derivatives by independent finite differences and the angular normalization for oblique and axial cuts.
