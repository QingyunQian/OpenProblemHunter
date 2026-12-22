# PC-6240 | A recursive classification by obstruction matrices

Here is an algorithm returning polynomial conditions on the Wilson coefficients at **any input multiplicity and order**, with witnesses when the conditions hold. It also distinguishes rational duality from polynomial duality and a single pair of theories from sums of unrelated products. Its size can grow very rapidly. We work at tree level with finitely many species and a finite presentation of the color tensors and their sewing at each requested arity. A Wilson expansion is formal. Conditions through arity $N$ impose no automatic extension to $N+1$.

## Kinematic quotient and recursive input

Use labelled cubic refinements including every allowed internal species. A contact interaction may be put over a tree denominator by multiplying by missing inverse propagators. If elementary higher-valent color tensors are needed, include their own graphs with only actual propagators. Quotient graph labels by the specified **constant linear** color identities, including signs and permutations. Write the color column of graph $i$ as $w_i$ in an independent basis, $W=(w_1,\ldots,w_b)$, and its denominator as $d_i$. Resolve tensor multiplicities as distinct labels. Use formal color unless finite-group identities are part of the input.

Use components of momenta and polarization tensors in the specified dimension. Work modulo momentum conservation, on-shell conditions and polarization relations on the Zariski closure of the generic physical configurations, using complex three-point branches. Operationally take the radical ideal after saturation by the denominators defining the open chart. Check all relevant components and charts. This incorporates dimension-dependent Gram and antisymmetrization relations. Use linearity in each physical wavefunction and the linear Ward tests on amplitudes. Numerators need not separately be gauge invariant. These operations in finite grades use only polynomial reduction and linear algebra. Use a separate field of fractions on each irreducible component for rational tests. A single polynomial lift must work on their union.

Start with three-point amplitudes. At each successive multiplicity and grade make a common square-free channel denominator $Q$, including the factors of each $d_i$ once in the generic invariant notation. Use an lcm with actual multiplicities after restriction if necessary. Expand $QA$ in a basis of local covariants of the required degree, imposing Bose or Fermi statistics. Impose on each channel $s$ the polynomial identity
$$
 (QA)|_{s=0}=(Q/s)|_{s=0}\sum_\lambda A_L(\lambda) A_R(\bar\lambda).
$$
Sum also over intermediate species and contract the color tensors. The right side at deformation order $p$ uses all partitions $p_L+p_R=p$. In exceptional kinematics impose equality of the full principal parts in local coordinates instead. One can equivalently use any local pole lift from lower vertices and add all local contact covariants, which avoids divisibility assumptions at singular points. Impose locality by membership in the span of allowed tree pole lifts and polynomial contacts. A specified action supplies the lift directly. If classifying actions, use a complete list of local vertices up to the given degree and arity, with the free propagator fixed and quadratic insertions removed perturbatively. Contracting indices with metrics and, where allowed, volume tensors and distributing derivatives is a finite enumeration. Identify two lists by equality of their reduced physical amplitudes at all tested grades. This last quotient also removes redundant field coordinates. The independent contact directions in each homogeneous solution are on-shell Wilson coordinates.

## The obstruction and the unique bilinear

For one factor form the **polynomial** matrix
$$
 B=\sum_i (Q/d_i) w_i w_i^t,\qquad a=QA .
$$
Every vector of graph numerators obeying the color identities is $W^t x$. Indeed it annihilates $\ker W$, and row reduction of the constant matrix gives the assertion over any coefficient ring here. Matching the amplitude is precisely $Bx=a$.

* For rational numerators compute any generalized inverse $H$ over the fraction field with $BHB=B$, for example by a nonzero maximal minor. The obstruction is $(1-BH)a=0$.
* For local numerators expand $x$ in **all** allowed polynomial monomials of the required grade before reducing modulo the kinematic ideal. Expand multiplication by $B$ into an ordinary numerical matrix $L$. The obstruction vector is $Za$, in coefficient coordinates, for rows $Z$ spanning the left nullspace of $L$. A pivot solve supplies $x$. For cubic graphs at homogeneous momentum degree $p$ of the amplitude the degree of $x$ is $p+2(n-3)$. More generally use graded labels or separate by degree in the numerator equations. If no degree cap is imposed and different graph degrees mix, use polynomial module membership in the columns of $B$ plus the ideal times each coordinate vector. This is a terminating Gröbner reduction. Impose any required common polynomial tensor transformation law in the graded test. Finite permutation covariance can be restored by averaging compatible lifts.

For the same identity space in both factors the stripped double copy is fixed even when the numerators are not:
$$
 {\cal M}=\frac{x^t B\tilde x}{Q}
          =\frac{a^t H\tilde a}{Q}.                               \tag{1}
$$
The first equality follows graph by graph. The second uses symmetry and $BHB=B$. Every kernel shift drops out. Sum over the prescribed order splittings of the **same two factors**. With a fixed state projector apply it to external tensor products and use the prescribed internal state sum in the next test.

Reduce (1) against the desired gravitational amplitude, or subtract a local pole lift built from the previous gravitational answers and require that the difference belong to the allowed contact space. In practice clear **all** denominators including the pivot minor and project off the columns of that contact space multiplied by the same denominator. This checks spurious poles, factorization, Ward identities and contact restrictions at once. In particular a zero gauge obstruction alone is insufficient for arbitrary enlarged color rules.

If the two presentations or the graph pairing differ, retain affine lifts $x=x_0+Kz$, $\tilde x=\tilde x_0+\tilde K\tilde z$. For a proposed bilinear matrix $P$, independence from arbitrary allowed lifts on the entire admissible space holds exactly when the two kernel spaces annihilate the opposite admissible spaces under $P$. Test this on bases. If the definition only asks for a pair of local witnesses, retain the free variables and impose the contact projection on the bilinear itself. For distinct rational identity spaces a lift-independent prescription still uses pivot solutions. We do not claim a field-valued nonlinear existence algorithm for arbitrary lift-dependent rational pairings.

## Output and proof of completeness

At fixed truncation the coefficient equations above are polynomial in the lower-order Wilson coordinates and linear in each new single-factor contact vector. For real algebraic inputs, eliminate auxiliary real coefficients by real quantifier elimination, or keep the equations with witnesses. Eliminating by a complex Zariski closure alone could admit unattained values. Every admissible double copy gives zero obstructions by the row-space argument and tree sewing. Conversely take the pivot lifts or the simultaneous witnesses. They realize the two gauge amplitudes, obey every presented identity, and their product has precisely the recursively fixed pole part and allowed local remainder. Induction from arity three proves sufficiency. For an all-arity formal theory apply the tests to one compatible sequence of coefficients and witnesses. A collection of unrelated finite fits is insufficient.

## Two checks

For four adjoint graphs in the usual three-channel presentation take $w_s=(1,0)$, $w_t=(0,1)$, $w_u=(-1,-1)$. The matrix $B/Q$ has rows $(1/s+1/u,1/u)$ and $(1/u,1/t+1/u)$. Its null vector is $(s,t)$ by $s+t+u=0$. A contact increment $(K,0)$ with no lower deformation thus fails for any generically nonzero $K$, even rationally. This is a labelled component test.

At five points put $P_5=\prod_{i<j}s_{ij}$. For any ordinary adjoint Yang–Mills tree $A^0$ with a dual representation, add $\lambda P_5 A^0_5$ leaving lower arities fixed. Every five-point pole splits off a pair, hence the increment is local, crossing covariant and obeys the Ward tests. The dual lift is $P_5$ times the original lift. Pairing with an undeformed second copy gives precisely $\lambda P_5{\cal M}^0_5$, a contact term. More generally the same construction uses the product over distinct channels at the first deformed arity. The contact projection at the **next** arity has a nonzero sewing source in general. This example does not assume it vanishes.

The propagator-matrix method and ordinary double copy are established inputs, see [the review](https://arxiv.org/abs/1909.01358), [tree double copy](https://arxiv.org/abs/1004.0476) and [KLT bootstrap](https://arxiv.org/abs/2106.12600). The detailed [four-point classification](https://arxiv.org/abs/2601.09815) is prior work. The construction here gives nested coefficient obstructions with a separate polynomial-lift test and a pole-lift quotient for general finite presentations. It is a criterion, not a low-cost enumeration of the surviving operators.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
