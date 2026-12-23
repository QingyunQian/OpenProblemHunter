# Ten pulses are necessary for an exact linear six-spin subsystem CNOT

[PC-90469](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90469) · [Prior result #4323](https://github.com/OpenRSI-Foundation/physics-commons/issues/4323) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/1c98ea513a436d82511f8513e05a91719e7c621d/problems/PC-090469-exchange-cut-obstructions)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The exact gauge-independent leakage-free CNOT needs at least ten nearest-neighbor exchange pulses. If bond 1 is absent and there are at most three bridge pulses then at least three pulses are needed on bond 4. This excludes the last nine-pulse count vector of #4323. The optimum up to the known construction remains open.

## Argument

Number spins and bonds from the control end as in [#4323](https://github.com/OpenRSI-Foundation/physics-commons/issues/4323). Remove identity pulses and normalize each exchange to be identity on the symmetric pair and phase z on the singlet. Use the exact computational logical convention in the question, with control and target bits given by pair spins 23 and 45 respectively.

We use the **proved count restrictions** of #4323. The bridge 3 occurs at least three times, 2 and 4 at least twice each, and 5 at least once. When 5 occurs just once, 1 occurs at least twice. Thus the only possible count vector of size at most nine is
$$
 (0,2,3,2,2).
$$
We exclude it analytically, allowing arbitrary pulse phases. The crucial sector used below is not a sector on which the original six-spin gate was specified. We first explain why the gate condition nevertheless determines it.

### Removing the untouched spin

With bond 1 absent the operation is $I_1\otimes V$. For control bit zero, sites 23 form a singlet and spin 1 is the control gauge. The stipulated gauge unitary must therefore act as identity on that gauge tensored with a target gauge unitary. Simultaneous spin-rotation invariance forces the latter to be scalar by irreducibility. Drop this common phase. Hence on 23 singlet times the entire target code, V acts as identity. On 23 triplet times that code it acts as identity on the triplet and logical X on the target. Indeed projecting the two encoded control-one gauge states against the two physical spin-1 basis bras gives vectors spanning the triplet, by the displayed Clebsch–Gordan vectors in the question. Projection through the untouched spin therefore gives the asserted action on the entire product space.

Consider the five-spin one-down sector with position basis $e_2,\ldots,e_6$. Put $A=\operatorname{span}(e_2,e_3)$, $B=\operatorname{span}(e_4,e_5,e_6)$, and $B_0=B\ominus\mathbb C(e_4+e_5+e_6)$. The vectors in $B_0$ have pair 23 fully up, and the target spin one-half with gauge up. Thus V maps $B_0$ to itself. Its transfer block from $B_0$ to A vanishes.

### The transfer block

Let m be the bridge count. All other pulses act block diagonally on $A\oplus B$ and preserve $B_0$. Pull these internal unitaries to the end in the one-down sector. The remaining ordered product has factors
$$
 I+d_i v_i v_i^*,\qquad d_i=(z_i-1)/2\ne0,\qquad
 v_i=l_i-r_i,
$$
where $l_i,r_i$ are the inverse cumulative internal rotations **before** bridge i applied to $e_3,e_4$ respectively. This follows from the singlet projector on the one-down sector. Write L for the two-row matrix with columns $l_i$, R for the matrix with columns $\operatorname{proj}_{B_0}r_i$ in an orthonormal basis. Expansion of the product gives the transfer as
$$
 -L C R^*
$$
where C is lower triangular with diagonal $d_i$. In fact each nonempty increasing index subset contributes a scalar times the outer product with last index on the left and first index on the right. Thus C is invertible. By the dimension of the kernel of L, zero transfer requires
$$
 \operatorname{rank}L+\operatorname{rank}R\le m.
$$

### Both ranks must be two if there are only two bond-4 pulses

If L has rank one, every intervening rotation on 23 between consecutive bridges preserves the line $e_3$. As a product of exchanges of that pair it is a single exchange, hence scalar on the full pair because the two coefficients of $e_3$ in the symmetric and antisymmetric lines are nonzero. Only external 23 rotations remain. Strip them off. They are just phases on control 0 and 1. The middle operation leaves site 2 untouched, yet on singlet times target code it is scalar. Projecting the singlet against site-2 bras forces it to be scalar on all of spin 3 times target code, incompatible with the required target flip on the triplet. Thus L has rank two.

If R has rank one, each intervening target rotation preserves the line
$$
 \mathbb C\,\operatorname{proj}_{B_0} e_4=\mathbb C(2e_4-e_5-e_6).
$$
This follows by cancelling the common preceding internal product between successive columns. Bond 5 preserves that line. One nonidentity pulse on 4 does not, since $e_4-e_5$ is neither parallel nor perpendicular to the displayed vector. Hence each internal gap has either zero or at least two bond-4 pulses.

If both bond-4 pulses are internal, all intervening target rotations commute with the 56 singlet projector. Indeed preservation of the displayed line also preserves its orthogonal line $e_5-e_6$ in $B_0$, the 56 singlet with spin 4 up. Rotation covariance gives the same for the partner with spin 4 down, exhausting the projector range. External rotations involve only 5. The entire word then commutes with this projector. But on the target logical qubit its singlet line has computational probabilities $1/4,3/4$ by direct pair recoupling, so it is not an X eigenline. This contradicts control-one action.

If all bond-4 pulses are external, strip off the initial and final target-only unitaries, which each preserve the target code. Intervening 56 pulses commute past the other internal operations and can also be removed. The middle word acts only on 234 and preserves the target code for arbitrary input on 23 as proved above. Every matrix block on 4 between fixed pair-23 input and output basis states must then preserve the spin-half subspace of 456 when tensored with identity on 56. Only scalars do so. In fact these matrices form a linear subspace invariant under spin conjugation, containing the scalars. Any nonscalar would supply the entire irreducible traceless part, including Z on 4. But Z on 4 sends $2e_4-e_5-e_6$ to a vector with a nonzero symmetric component. Thus the middle word factors, incompatible with two distinct, nonproportional conditional logical operations even after undoing the target rotations.

These alternatives exhaust at most two bond-4 pulses. Therefore the rank sum is four, impossible at m three. The result is a pulse-count lower bound and does not compare parallel depths.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
