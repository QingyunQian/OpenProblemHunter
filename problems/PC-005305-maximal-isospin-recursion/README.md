# Threshold matching and a finite-order four-pion omission estimate

## Revised result

Separating negative-energy exchange from the positive-energy pair iteration reconciles the canonical triple coupling with the divergence-free threshold amplitude. An explicit nonexceptional four-body pair-tree sum gives a local error window. No relativistic all-orders quantization claim is made.

### Prescription and exact regulated identity

Fix $`N`$ and total momentum, use labeled lines followed by Bose projection and a finite momentum cutoff. Let $`H=H_0+\sum_a V_a`$ with each unordered pair and triple present once. If stored by triples give each embedded pair weight $`1/(N-2)`$ in each containing triple. A genuine triple vertex excludes the pair iterations. Work with energy-independent canonical interactions, free dispersion expanded to the same order, and threshold matching. Write $`D=E-H_0`$, let $`S`$ sum component vectors and put $`(Vx)_a=V_a x`$. For invertible $`D`$ the rectangular determinant lemma gives

```math
\det(E-H)=\det D\ \det(1-V D^{-1}S).
```

Use the permutation-equivariant component space when restricting to symmetric states. The diagonal blocks on the right are $`1-V_aD^{-1}`$. Factoring them out leaves identity on the diagonal and $`-t_aD^{-1}`$ off diagonal with $`t_a=(1-V_aD^{-1})^{-1}V_a`$. Keep **all** factors. At free or pair poles use the original finite determinant or clear removable singularities by the polynomial identity. No separate zero of a factored determinant can be counted there. Infinite-volume formulas here mean only finitely many Born words at fixed perturbative order with the positive imaginary prescription and smeared data away from exceptional thresholds. Alternating disjoint pairs preserve spectator deltas. There is no Fredholm or uniqueness assertion.

### Threshold convention and triple matching

Use $`f\simeq92.2`$ MeV in the physical convention and rest mass $`m`$. In charged Cartesian pion coordinates $`\Phi`$ put $`n=|\Phi|^2`$. The leading constrained sigma model has kinetic addition $`(\partial n)^2/[2f^2(1-2n/f^2)]`$ and potential $`m^2 f^2(1-\sqrt{1-2n/f^2})`$. With incoming and outgoing charges the derivative vertex depends on the sums of transfer squares. For three on-shell legs and one with virtuality $`D_q=q^2-m^2`$, the four-leg vertex is $`(t+u-2m^2)/f^2=(2m^2-s+D_q)/f^2`$. At threshold the six-leg derivative contact vanishes and the potential gives $`-(3!)^2m^2/(2f^4)=-18m^2/f^4`$.

For each of nine choices of left incoming pair and left outgoing singleton the exchange is $`-(A_L+D_q)(A_R+D_q)/(f^4D_q)`$, $`A_{L,R}=2m^2-s_{L,R}`$. Subtracting the on-shell pole leaves $`-(A_L+A_R+D_q)/f^4`$, hence $`+4m^2/f^4`$ each. Total $`-18+36=18`$ in units $`m^2/f^4`$, matching [Baeza-Ballesteros et al., eq. (2.38)](https://arxiv.org/abs/2303.13206) at $`\Delta=0`$ where the LO divergence-free kernel and amplitude coincide. The $`27\Delta`$ term requires derivative matching beyond this threshold coefficient.

The canonical pair iteration instead uses the positive-energy pole and the actual spatial transfer vertex. At soft momentum $`Q`$, transfer energies are $`O(Q^2/m)`$, so discarding their squares changes a numerator by $`O(Q^4/m^2)`$ and leaves no constant after one soft propagator. Retain the $`O(Q^2)`$ spatial transfer terms, the external $`1/\sqrt{2\omega}`$ factors and the $`Q^4`$ dispersion correction in that iteration. Those are precisely the on-shell normalization and energy-dependence contributions of the positive pole in

```math
D_q^{-1}=(2\omega_q)^{-1}[(q^0-\omega_q)^{-1}-(q^0+\omega_q)^{-1}].
```

The negative pole leaves $`-1/(4m^2)`$ and thus $`+m^2/f^4`$ per graph including the exchange sign. Canonical remainder $`-18+9=-9`$ gives $`-(2m)^3\,3!g_3=-9m^2/f^4`$ or $`g_3=3/(16mf^4)`$. Equivalently insert $`\Phi=e^{-imt}\psi/\sqrt{2m}`$. The bare sextic energy coefficient is $`1/(16mf^4)`$. Removing $`|\dot\psi|^2/(2m)`$ in the Lagrangian with the leading slow equation $`i\dot\psi=g_2|\psi|^2\psi`$ subtracts $`g_2^2/(2m)`$ from this energy coefficient, giving $`g_3/6=1/(32mf^4)`$. These are two accounts of the same correction.

For the four-body coefficient use the leading homogeneous pressure $`f^2\mu^2(1-m^2/\mu^2)^2/2`$ from [Son and Stephanov](https://arxiv.org/abs/hep-ph/0005225). In the charge-density convention $`x=n_{\rm charge}/(mf^2)`$ one obtains $`x=1+t-(1+t)^{-3}`$ with $`t=\mu/m-1`$. Inversion yields $`t=x/4+3x^2/32+x^3/32+\cdots`$. Integrating $`\mu`$ against density gives $`g_2=1/(4f^2)`$ and $`g_4=3/(16f^6m^2)`$ with energy density $`\sum g_j n_{\rm charge}^j/j!`$. The direct level correction is $`\binom N4g_4/L^9`$ and its ratio to the leading pair shift is $`(N-2)(N-3)/12`$ times $`g_4/(g_2 L^6)`$.

### Nonexceptional tree sum

In units of a common soft scale $`Q`$, take incoming x components $`(-11,-6,6,11)`$ and outgoing y components $`(-12,-5,8,9)`$ with other coordinates zero. Both squared norms sum to 314. With labeled pair potential $`g_2`$ and final Bose sum, enumerate the 16 spanning trees on four trajectories, six edge orders and 24 final permutations. The transfer into the component at one end of a deleted tree edge is the sum of final minus initial momenta on that component. Let $`d_i`$ be the initial sum of squares minus the intermediate one after $`i`$ moves. Thus

```math
\mathcal F=4\sum_{\pi,T,\sigma}(d_1d_2)^{-1},\qquad
T_{\rm pair}=\mathcal F g_2^3m^2/Q^4 .
```

The factor four comes from the two kinetic denominators. The exact test gives minimum $`|d_i|=4`$ and $`\mathcal F=-1.5083619\ldots`$. On the on-shell neighborhood where every $`d_i`$ changes by less than $`10^{-4}`$ the variation is below $`4\cdot2304\cdot2\cdot10^{-4}/3.99^3<.03`$. Use $`F_{\min}=1.45`$. Thus the leading $`4!g_4`$ omission relative to that sum is at most $`(288/F_{\min})(Q/m)^4`$. Require $`12Q\ll m`$ and no nearby bound-state enhancement. This estimate is local in momentum ratios.

For example use the smooth transfer factor $`\exp(-|\mathbf q|^2/\Lambda^2)`$ at a vertex and a separate large finite basis cutoff before taking limits. Poisson summation gives Gaussian sum-minus-integral $`(\Lambda/(2\sqrt\pi))^3\sum_{\ell\ne0}e^{-(\Lambda L)^2|\ell|^2/4}`$ for this factor alone. It does not remove power-law effects of on-shell denominators. The one-loop two-triple topology has a linear local term of order $`g_3^2m\Lambda`$ and two-loop three-pair/one-triple topologies permit a logarithmic $`g_2^3g_3m^3`$ term by superficial counting (six integration dimensions and three quadratic denominators). These are relative orders $`\xi\Lambda/m`$ and $`\xi^2`$ up to constants with $`\xi=m^2/(4\pi f)^2`$. No beta coefficient is inferred from counting. Large NLO effects in §§3.1–3.2 of the cited chiral calculation preclude a numerical accuracy guarantee from nominal $`O(\xi)`$ power counting.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
