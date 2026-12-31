# PC-91508 · A negative AdS₄ free-energy difference with a reducible UV boundary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the renormalized free energy in AdS₄ nonincreasing along boundary flows at fixed bulk theory?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091508/)

**Full solution**

The stated hypotheses permit a reducible local boundary condition. Two conformal scalars with an exchange-symmetric two-sector UV boundary, a positive Robin perturbation and a relevant sector splitting give $\Delta F=\zeta(3)/(8\pi^2)-\log 2<0$. The splitting is coupled to a local central projector distinguishable by bulk correlators.

This answers the universal question as written. The UV boundary has more than one dimension-zero operator and its symmetric state fails cluster decomposition. If a unique boundary vacuum or an elementary boundary is separately required, the sign in that narrower class remains open.

## The boundary theory and its local algebra

Take two independent conformally coupled real scalars in the same fixed bulk, with effective mass squared $-2/L^2$ each. Write $N,D$ for the two unitary conformal quantizations, of dimensions 1 and 2 respectively. In the flat conformal half-space frame these are ordinary Neumann and Dirichlet. Include the conformal improvement when transforming $N$ to other frames. Put
$$
B_0=(N_1D_2)_+\ \oplus\ (D_1N_2)_- .
$$
This specifies a single path integral. An explicit local implementation is a color $\sigma=\pm$ at every boundary vertex, with an equality delta on each boundary edge. Sum colors at every integrated vertex with counting measure and use the indicated scalar boundary condition locally. The coloring part survives subdivision exactly. On a connected boundary there are two constant assignments. With a cut it is the boundary values at the cut that are matched and summed. In particular the cylinder on a connected spatial section propagates the two labels by the identity matrix. A closed connected component has color weight two in the absence of other fields. No factor per partition function has been inserted by hand.

Equivalently the Hilbert space on a connected spatial sphere is the orthogonal sum of the two scalar Hilbert spaces with the indicated domains. The transfer kernel is block diagonal. Reflection positivity follows by summing the two positive forms and the commutator of spacelike separated local observables vanishes separately on each block. The color projectors $P_\pm$ are local scalar operators, transported trivially, with $P_+P_-=0$ and $P_++P_-=1$. The stress tensor and the AdS isometries act sectorwise. The UV exchange of the two scalars accompanied by reversal of color is a symmetry. The sectors can be told apart even without measuring the label, for example by the sign of the image term in the bulk two-point function of field 1.

This is a reducible, unitary boundary. In the symmetric state $\langle P_+\rangle=1/2$ and $\langle P_+(x)P_+(y)\rangle=1/2$ at arbitrary separation. This is exactly where an additional cluster hypothesis would exclude the example.

## A single relevant deformation and both scaling limits

In the boundary representative with metric $h$, let $\varphi_i$ be the conformally rescaled boundary trace. Consider the trajectory obtained by adding
$$
\int \sqrt h\,d^3x\,\left[
 \frac g2(P_+\varphi_1^2+P_-\varphi_2^2)+\lambda P_-
\right],\qquad g,\lambda>0 .
$$
One may take $\lambda=cg^3$ with fixed $c>0$ in physical units. The operators have dimensions 2 and 0. The second term has a component along the ordinary identity, which can be subtracted everywhere. Its relative part changes the two energies by different amounts. At finite volume it changes normalized bulk correlators as well. It is a physical coupling.

For the fluctuating trace the flat boundary quadratic kernel is $|p|+g$, positive with these signs. Solving the half-space Green function with inward normal derivative $g\varphi$ gives reflection coefficient $(|p|-g)/(|p|+g)$. Its UV and IR values are $+1$ and $-1$. There is no unstable surface mode. This is the usual $N\to D$ flow on the fluctuating field, with the other field kept at $D$.

Use a round boundary of radius $R$ as conformal representative, varying the dimensionless boundary couplings $gR,\lambda R^3$ at fixed bulk data and $L$. With the same regulator on both fields, relabeling gives exactly
$$
Z(g,\lambda;R)=Z_{\rm Robin,D}(g;R)
 (1+\exp[-2\pi^2\lambda R^3]).
$$
The common scalar vacuum terms, including any induced along the flow, factor out. The label factor tends to 2 in the UV and 1 in the IR. One also sees the decoupling directly on a spatial two-sphere. The label gap from the splitting is $4\pi R^2\lambda$, which diverges in units of $1/R$. The low-energy theory has a single label and both fields at $D$. Thus the IR endpoint is $D_1D_2$. These limits are finite-size scaling limits of the same local perturbation. There is no postselection on the UV state.

## Matched endpoint subtraction

For clarity compute the elementary difference. For a conformal scalar one may use the conformal ball frame for the relative determinant. The common bulk Weyl anomaly cancels, and on a conformally flat round ball the boundary terms involving the traceless second fundamental form or bulk Weyl tensor vanish. The Euler completion has the common bulk coefficient. Equivalently one can compute the ratio by integrating the boundary trace in the bulk Gaussian integral. The Dirichlet fluctuation determinant cancels against the fixed-trace one. Regular harmonics of degree $\ell$ extend as $(r/R)^\ell$, so the conformal Dirichlet-to-Neumann operator has eigenvalues $\ell/R+1/R$ with multiplicity $(\ell+1)^2$. The extra $1/R$ is the conformal Robin curvature term. Its spectral zeta function is $R^s\zeta(s-2)$ and $\zeta(-2)=0$. Thus
$$
F_N-F_D=-\tfrac12\zeta'(-2)=\frac{\zeta(3)}{8\pi^2}.
$$
This agrees with the hemisphere computation in the cited scalar example. For instance the even-minus-odd multiplicity at harmonic degree $n-1$ on the four-sphere is $n(n+1)/2$ with eigenvalue $n(n+1)$ at unit radius. Collecting the two adjacent contributions to $\log n$ reproduces the $n^2$ weight of the boundary spectrum.

The bulk and holographic subtractions are common or local. On a round conformal three-boundary the real universal constant cannot be shifted by a parity-even analytic local metric counterterm of weight three. The volume and curvature terms have powers $R^3$ and $R$, and the round equidistant cutoff expansion has only odd powers of the radial scale and its inverse. A parity-odd framing phase is immaterial to the real free energy. The same statements apply on each color sector. UV exchange fixes equal scalar subtractions. A relative volume term is precisely a relevant coupling, fixed to zero at the UV endpoint. Shifting it changes the UV theory. A multiplicative weight for a connected component independent of its metric would be nonlocal as a metric counterterm, and changing the trace of the identity on the two-dimensional color space violates the specified sewing. Hence the constant from the sum survives the allowed prescription.

## Sign

The UV has $Z_{\rm UV}=2Z_N Z_D$, whereas $Z_{\rm IR}=Z_D^2$ in the matched prescription. In the sign convention of the question,
$$
\boxed{\Delta F=\frac{\zeta(3)}{8\pi^2}-\log 2
       =-0.677922952030748674\ldots .}
$$
Even $\zeta(3)<3/2$, $\pi>3$ and $\log 2>1/2$ suffice. The failure arises entirely from the nontrivial dimension-zero algebra. The elementary scalar contribution is positive as expected.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091508/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14687)

* [Bason et al., F-theorem for Quantum Field Theories in Anti-de Sitter Space](https://arxiv.org/pdf/2512.18392), Eqs. (1)–(3) for the observable and sign.
* [D. Gaiotto, arXiv:1403.8052](https://arxiv.org/pdf/1403.8052), §3 for the hemisphere scalar normalization.
* [Minimal model boundary flows and c=1 CFT](https://www.sciencedirect.com/science/article/abs/pii/S0550321301002425) and [E. Sharpe, Topological operators, noninvertible symmetries and decomposition](https://arxiv.org/abs/2108.13423) for the lower-dimensional precedents of boundary superpositions and local projectors. The four-dimensional example below uses a direct construction.
