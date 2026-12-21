# Exact worst-case electron negativity from a path of fringe lower bounds and all populations

Phase-sensitive certification on two addressable outputs with unresolved long-range phases.

In the short-arc regime the minimum negativity consistent with the measured populations and just $d-1$ nearest-neighbor fringe lower bounds has a closed formula including asymmetric leakage. A planar completion saturates every inferred partial-transpose block simultaneously. Preparation and the electron data are outstanding.

## Measurements

Condition on a predefined sector with one electron in each distinguishable output, and fixed local mode filters, before choosing bases. Label the second arm in reverse energy order if appropriate. Use every joint population $p_{ij}$ and lower bounds $l_i$ for $|\rho_{ii,i+1\,i+1}|$. For each neighboring pair use the two embedded Pauli quadratures on both arms (zero on the complement). The modulus of $\langle(X+iY)\otimes(X+iY)\rangle/4$ gives the desired modulus. This cancels the exchange coherence that would contaminate an $XX$ fringe alone. With independent random settings one can bound the real and imaginary terms by simultaneous confidence intervals and take the minimum modulus over their rectangle. A separable source remains separable through fixed local filtering. Basis-dependent coincidence selection would invalidate this interpretation.

## Sharp completion

Put $a_i=p_{ii}>0$, $\theta_i=\arccos(l_i/\sqrt{a_i a_{i+1}})$ with feasible nonnegative bounds. Define

$$h_{ij}=\sqrt{a_i a_j}\max(0,\cos(\min(\pi,\sum_{k=i}^{j-1}\theta_k))).$$

Then the negativity (sum of absolute negative eigenvalues of the partial transpose) is at least

$$\sum_{i<j}\frac{[\sqrt{(p_{ij}-p_{ji})^2+4h_{ij}^2}-p_{ij}-p_{ji}]_+}{2}.$$

Indeed the matched principal submatrix is a Gram matrix. Normalize its vectors, gauge consecutive overlaps positive along the path, and use the spherical triangle inequality on the underlying real unit sphere. This bounds each absolute overlap from below. After partial transpose pinch onto each unordered pair $ij,ji$ and the singleton diagonals. Pinching cannot increase trace norm by convexity under random block signs. The displayed expression diagonalizes the two-by-two blocks and uses monotonicity.

If $\sum_i\theta_i\le\pi/2$, take real planar unit vectors at the successive cumulative angles. Scale them by $\sqrt{a_i}$, use their Gram matrix on the matched subspace and diagonal entries alone elsewhere. This is a physical state that realizes every lower bound and whose partial transpose already has exactly those blocks. Prescribed adjacent phases can also be restored by rephasing. The lower bound is therefore optimal for this data model. No optimality is asserted beyond the arc.

For simultaneous population intervals use upper endpoints in angle denominators and leakage diagonals, lower endpoints in the prefactor (adding positive diagonal blocks cannot increase negative mass). This gives a conservative confidence certificate. For eight matched bins of weight 0.11 each with 0.12 uniform total leakage and normalized adjacent contrast 0.98, the example computes both the measured-edge certificate and the much larger forced negativity. The witness tests inseparability. Attribution to Coulomb interaction additionally needs separate incident-state and interaction-off controls.

## Sources

[Physics Commons PC-5959](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5959) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/189302807de5630d1e746be837e976127fda4b39/data/commons/p/297.json)

Background abstract — Two-electron quantum walks can probe entanglement and decoherence in an electron microscope (https://arxiv.org/abs/2505.03707)
