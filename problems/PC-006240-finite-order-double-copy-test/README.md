# Finite-order Wilson constraints with species-resolved numerator lifts

## Revised result

The coefficient obstruction is a left-kernel projection after imposing crossing on the polynomial ansatz. Distinct species with identical color are matched by a sum and retain an explicit pairing. This tests a fixed presentation and does not classify arbitrary Wilson towers.

### Inputs and quotient

Fix external representations, dimension, species, coupling orders, a finite list of arities, derivative caps and a finite sewing prescription. Use the [usual propagator matrix](https://arxiv.org/abs/1909.01358) and [tree double copy](https://arxiv.org/abs/1004.0476) as inputs. The point here is to retain the species variables while imposing the constraints on the finite coefficient space.

Take each color tensor at the supplied rank, evaluating it on all external color components. Row reduction gives the actual constant identities, including single- and multi-trace mixing. Within each specified duality block write the color columns in a basis $W_b$. Impose $n_b=W_b^t x_b$ inside this block. If two internal species have identical tensor and topology but can have independent numerators, give them separate blocks. With $S_b$ embedding block colors in the physical space, denominators $D_{bi}$ and common multiple $Q$, the matching equation is

$$
\sum_b S_b W_b\,\mathrm{diag}(Q/D_{bi})W_b^t x_b=Q A .
$$

A supplied bilinear $n^t P\tilde n$ specifies propagator factors and allowed species pairings. For two identical columns with denominator $s$, the amplitude sees $(n_1+n_2)/s$ but diagonal pairing gives $(n_1\tilde n_1+n_2\tilde n_2)/s$. Replacing both by summed numerators would add both crossed terms. The diagonal pairing changes by $h(\tilde n_1-\tilde n_2)/s$ under $(h,-h)$, so that operation cannot be inferred from the matched amplitude.

Use all component monomials through the assigned caps, multilinear in each external polarization or wavefunction. Impose the linear equations for the Lorentz Lie algebra on the tensor and leg indices (sufficient for the connected complex group on a finite representation), discrete symmetries separately, and the linear Ward substitutions. In spinor charts enforce the assigned little-group weights and wave equations and use ordered external fermion components with permutation parity. Impose functional graph automorphisms and crossing as $n_{\pi i}(\pi p,\pi e)=\chi_\pi n_i(p,e)$, distinct from constant color identities. Use the appropriate representation matrices when the basis mixes. Averaging is safe for a lift-independent pairing of matched data under the imposed symmetry. For a lift-dependent pairing require the constraints simultaneously, since two separate averages generally change the bilinear.

Take the radical of the kinematic equations saturated by the nonvanishing chart denominators on each component used. For massless complex three-point data include both angle- and square-collinear branches with their own nonzero complementary minors. On larger spaces obtain components by primary decomposition, retaining all physical components and all allowed pivot charts. Vanishing means vanishing on each dense chart, hence on its closure. If the charts are supplied without an exhaustion proof, completeness is relative to that list. Use fresh charts on factorization divisors before clearing denominators there.

### Elimination

Normal-form reduction of finite monomials after denominator clearing produces a numerical linear map $L$ from the symmetry-constrained lift coefficients. Keep lower Wilson parameters $c$ on the right in $a(c)$. With fixed numerical propagators the condition is exactly $Za(c)=0$ where the rows of $Z$ span the left kernel. This is necessary by multiplication and sufficient by finite-dimensional image/kernel duality. A pivot solution plus $\ker L$ gives all lifts. Rational functions of $c$ require the nonzero denominator strata, or separate systems where pivots vanish. Ordinary uncapped module membership with symbolic parameters would ask for a polynomial identity, not the locus. We make no such inference.

For each factor pair impose on these lifts the prescribed product, pole residues from all lower order partitions and a remainder in the allowed contact space. Clear denominators and keep the simultaneous polynomial witnesses, or eliminate over real algebraic data by real quantifier elimination. At a finite cap necessity is by substitution and sufficiency by reading the witnesses back into the specified sewing equations. No all-arity extension follows.

### Two small separation tests

For a one-color two-channel presentation $W=(1,1)$ with denominators $s,t$ the paired numerator is forced equal in the two channels. Matching a unit contact requires $(s+t)x=st$. A rational lift exists, but setting $t=-s$ rules out any polynomial lift. This is a presentation test, not a claim that every color theory realizes these two channels alone. At degree one write $x=as+bt$. In the ordered quadratic basis the image columns are $(1,1,0)^t,(0,1,1)^t$, giving the left obstruction $(1,-1,1)$. For $st+c(s^2+t^2)$ the locus is exactly $2c=1$. For a further independent tensor with one contact graph of unit denominator the matrix gains a unit diagonal block, so that obstruction persists in the enlarged presentation.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
