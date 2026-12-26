# Four integral magnetic charges on a round sphere and a lattice of transition parameters

I use the two-dimensional traceless scalar-charge theory with a specified **multipole compactification**. On a round sphere of radius $R$ the sectors in this version are $\mathbb Z^4$. Only the first axis comes from ordinary circle bundles. All four integers can be read off from the magnetic field, even if the transition data are suppressed. The same descent on a lattice-compatible flat torus gives the known quadrupole unit.

## Choice of compact theory

Use an oriented constant-curvature metric, Gaussian curvature $K$, $\Delta=\nabla^i\nabla_i$, and define
$$
D\alpha=\nabla^2\alpha-\tfrac12g\Delta\alpha,\quad
P\alpha=\tfrac12\Delta\alpha+K\alpha,\quad
u_j=\nabla^ia_{ij},\qquad b\,dS=du .
$$
The Ricci identity gives $\operatorname{div}D\alpha=dP\alpha$, proving local gauge invariance of $b$. The restriction on geometry is material, as in [Symmetric Tensor Gauge Theories on Curved Spaces](https://arxiv.org/abs/1807.00827).

On each small simply connected patch $\ker D$ consists of the functions determined by the value, first derivatives and Laplacian at one point: the Hessian is pure trace and $P\alpha$ is constant. These equations propagate the indicated data uniquely along paths. Four independent examples below give a basis. Specify a full lattice $\Lambda$ of these functions preserved by continuation around loops, with constant subgroup $2\pi\mathbb Z$. This is extra ultraviolet data.

On a good cover take trace-free real symmetric potentials $a_i$, with $a_i-a_j=D\alpha_{ij}$. The transition parameters are smooth real lifts, antisymmetric in the chart labels, modulo $\Lambda$ on overlaps. Require
$$
c_{ijk}=\alpha_{ij}+\alpha_{jk}+\alpha_{ki}\in\Lambda.
$$
Thus smooth local angular gauges include the usual $2\pi$ identification, and finite changes by the specified invisible multipole periods also count as changes of lift. In particular a probe transforming by the point phase alone at every continuum point need not descend. This is **not** a claim that ordinary circle-valued transition functions with an ordinary cocycle already give the extra sectors. With only that cocycle one gets only the inherited classes. In the chosen theory the undetectable local shift space divided by its periods is a compact four-torus.

Allowed transformations are chart gauges $a_i\mapsto a_i+D\beta_i$, $\alpha_{ij}\mapsto\alpha_{ij}+\beta_i-\beta_j+\lambda_{ij}$ with $\lambda_{ij}\in\Lambda$, and refinements. The label is
$$
[c]\in H^2(M;\Lambda)
$$
with local coefficients. Changes of lifts add a coboundary. Every class occurs: include a representative into smooth functions, solve the triple equation for real lifts using a partition of unity, then solve the resulting difference equations for $a_i$ by the same argument since $Dc=0$. Equivalently these two smooth sheaves are fine. Two representatives of one class can be brought to identical transition data by this argument in degree one. Their potentials then differ by a global smooth tensor, and linear interpolation connects them. These are discrete flux sectors, not a classification of individual gauge orbits.

For an ordinary connection with $A_i-A_j=d\alpha_{ij}$, put $a_i=(\nabla_{(k}A_{l)})_{\rm tf}$, with symmetrization of weight one. Its label is the image of the ordinary Chern class by the constant-period inclusion. Conversely every label in this image contains such a representative. Thus the quotient by that image detects precisely sectors with no ordinary origin.

## A flux functional for each global invisible shift

For $Df=0$ define
$$
J_f(a)=f\,u-a(\nabla f,\cdot),\qquad
B(f,\alpha)=f P\alpha+\alpha P f-K f\alpha-\nabla f\cdot\nabla\alpha .
$$
Then
$$
dJ_f(a)=f b\,dS,\qquad J_f(D\alpha)=d B(f,\alpha).
$$
In a normal oriented frame write the tensor rows as $(A,B_0),(B_0,-A)$. The curl of $a(\nabla f,\cdot)$ is $df\wedge u$ in two-form notation, since the Hessian terms cancel. For the second identity differentiate the displayed scalar and use $dP f=0$ and $\nabla^2 f=g\Delta f/2$. In particular $B(f,c)$ is locally constant for any invisible $c$.

Stokes' theorem applied first on faces and then on edges yields
$$
\int_M f b\,dS=\langle B(f,[c]),[M]\rangle .
\tag{1}
$$
Indeed assign a patch to each face of a sufficiently fine dual cellulation. Across an edge the difference is $dB(f,\alpha_{ij})$. At a trivalent vertex the endpoint sum is $B(f,c_{ijk})$ in the cyclic orientation. We take this orientation for the integer Chern number also.

## Sphere

Fix an ambient orthonormal frame and let $n_i=x_i/R$ be its three direction cosines. Choose periods $2\pi(1,n_1,n_2,n_3)$, meaning their integral span. These functions are global, and $\nabla^2 n_i=-K n_i g$ with $K=R^{-2}$. Thus the lattice is constant in this basis and $H^2(S^2;\Lambda)=\mathbb Z^4$. The pairing is diagonal:
$$
B(1,1)=K,\quad B(1,n_i)=0,\quad B(n_i,n_j)=-K\delta_{ij}.
$$
The last equality uses $\nabla n_i\cdot\nabla n_j=K(\delta_{ij}-n_i n_j)$. Hence the exact four labels are
$$
m_0=\frac{R^2}{2\pi}\int b\,dS,\qquad
m_i=-\frac{R^2}{2\pi}\int n_i b\,dS .
$$
They are independent by the existence argument. For example $(0,1,0,0)$ has zero total flux but cannot descend from any ordinary connection. The period frame need not be invariant under continuous spatial rotations. It is part of the compactification.

## Flat rectangular torus

Normalize the quadrupole phase as $\exp(i\ell\Theta\Phi/2)$ for total flux $\Phi$, with positive generator $\Theta_0$ of the allowed trace group. In the cover coordinates take the integral span of
$$
2\pi,\quad 2\pi x/\ell,\quad 2\pi y/\ell,\quad
2\pi(x^2+y^2)/(\ell\Theta_0).
$$
Choose the two periods $L$ so $L/\ell,2L/\Theta_0,L^2/(\ell\Theta_0)$ are integral for each. Translating a generator by either period then adds only integer multiples of earlier generators, so this is a lattice local system. Here $B(1,c)=\Delta c/2$, vanishing on the first three generators and taking value $4\pi/(\ell\Theta_0)$ on the last. Top cohomology on an oriented closed connected surface with these coefficients is the group of coinvariants by Poincaré duality. Equivalently use one face of the torus with its two pairs of translated opposite edges: the coboundaries in degree two are sums of the two translation differences. These cannot alter the last coordinate, and every last coordinate occurs. Thus
$$
\frac{\ell\Theta_0}{4\pi}\Phi\in\mathbb Z
$$
with the primitive unit attained, as in [Fractons on the edge, Eqs. (B.5)–(B.6) of the arXiv version](https://arxiv.org/abs/2411.19620). Constant ordinary cocycles have zero total flux here. To test ordinary origin including any lower-coordinate torsion, reduce the lattice label modulo both translation differences and the constant generator. This test does not require the total flux to detect every sector.

This answers the construction question for a choice of transition laws. There is no inference that the same lattice or the four sphere periods are forced in every microscopic model. See also the general setting in [Fracton Matter](https://arxiv.org/abs/2211.05130).
