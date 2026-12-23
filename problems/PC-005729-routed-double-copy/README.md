# A four-point routing mismatch and fixed-argument Jacobi tests

## Revised result

Aligned Jacobi cancellation can appear as a rational difference after rerouting one graph. The drawing-chart color sum then changes too. This is neither a pointwise generalized gauge counterexample nor a classification of local numerators or cut-invisible terms.

### Scope of the comparison

In the notation below the drawing-chart color change is exactly $c_B h(1/D_{43}-1/D_{34})$. In particular a pointwise color-preserving move has not been exhibited in that chart. At fixed complementary momentum the triangle term $h/D_{34}$ falls as $p^{-6}$ instead of the original box behavior $p^{-8}$. Imposing the stronger power counting would exclude this move.

A single labeled triple also breaks crossing. In a relabeling sum, exchanging 3 and 4 exchanges the two routing terms, so an invariant $h=st\widetilde A_4^{\rm tree}$ cancels in pairs with the oriented shift. The residual cancels with it. Multiplication by $t-u$ instead reverses the exchange parity and makes these two contributions add. One cannot infer a crossing-symmetric counterexample from the original single triple. The row-space result concerns only unconstrained rational weights and identities at the very same arguments. A functional equation involving $n_B(p,-K-q)$ is a different problem. Neither polynomial locality nor graph automorphisms are enforced by free-vector-space duality.

The distinction is between routing and the chosen space of relations. [Large-momentum cut tests](https://arxiv.org/abs/1909.02003), [integrand comparisons](https://arxiv.org/abs/2007.13905), [loop double copy](https://arxiv.org/abs/1004.0476), [generalized constructions](https://arxiv.org/abs/1909.01358) and [global bases, §§2–3](https://arxiv.org/abs/2408.06686) are prior inputs. Section 4.2 of the last work treats a classical four-scalar example. The specific comparison here does not classify higher-point loop-dependent numerators, the two-loop six-point and higher infinity obstruction, or the kernel of all physical cuts.

We work at generic external kinematics, with overall coupling and phase stripped. Use complexified four-dimensional momenta and a rational spinor chart, componentwise for superamplitudes. A generalized gauge change is allowed to preserve the gauge amplitude by local graph identities with the common edge momenta identified, as usual for nonplanar integrands. We also treat the stronger convention of exact color equality in a single common chart. The distinction is relevant to the discussion in [arXiv:1812.11185](https://arxiv.org/pdf/1812.11185).

## 1. An explicit pair

Start with two copies of the ordinary two-loop four-point maximal SYM representation in [arXiv:1209.2472, Fig. 2 and v3 §II.3 eq. (11)](https://arxiv.org/pdf/1209.2472). The planar and nonplanar numerators for ordering 1234 are $s^2 t A_4^{\rm tree}$, with the other orderings obtained by relabeling. Take all distinct labeled graphs once, with an orientation at each vertex. Include zero graphs. We change only one copy, so the other remains color-dual. No change to the graph routing convention between the two answers is made.

Let $k_1+\cdots+k_4=0$, $K=k_1+k_2$, $s=K^2$. Collapse the central rung of the planar double box. The four half-edges leaving this contact have momenta

$$
 p,\quad K-p,\quad q,\quad -K-q .
$$

The left path encounters legs 1 and 2 in that order from the $p$ end, the right path legs 3 and 4 from the $q$ end. Thus the six unaltered propagators have product

$$
 D_{34}=p^2(p-k_1)^2(p-K)^2\,q^2(q-k_3)^2(q+K)^2 .
$$

Resolve the contact three ways, pairing $p$ respectively with $q,-K-q,K-p$. Call these $A,B,C$. Their seventh inverse propagators are $(p+q)^2,(p-K-q)^2,s$. The third is a bridge between two triangles. Choose vertex signs so $c_A+c_B+c_C=0$. For the unchanged dual copy the numerators are $n_A=N$, $n_B=-N$, $n_C=0$, with $N$ the nonzero double-box numerator above up to orientation. This follows also from the zero triangle numerator and kinematic Jacobi.

In the other copy add $\Delta_i=d_i h$ on the three graphs, with $d_i$ their seventh inverse propagator and $h$ a common nonzero external factor, for instance $st\widetilde A_4^{\rm tree}$. Orient reversed vertices by antisymmetry. These labeled graphs have no nontrivial automorphisms fixing their individual external legs. Equivalently if several identical labeled contributions are used one splits the change with their multiplicities. With the six shared lines identified, the color change is

$$
 (c_A+c_B+c_C)h/D_{34}=0 .
$$

The corresponding gravity change is $(N-N+0)h/D_{34}=0$. This is a local integrand identity and needs no integration by parts.

Now fix the following equally legitimate coordinates **in both representations**. On either planar drawing start $p,q$ at the top left and top right paths measured outwards from the central rung. In $A$ the top right leg is 3. In $B$ it is 4, because the rung joins the other end of the right path. The bridge graph keeps the original coordinates. Thus when converting the aligned expression for $B$ to the drawing coordinates one substitutes $q\mapsto-K-q$ in that term alone. Its seventh propagator becomes $(p+q)^2$ and $D_{34}$ becomes $D_{43}$, obtained by replacing $(q-k_3)^2$ by $(q-k_4)^2$. The changed and original **gravity** sums in the fixed drawing coordinates differ by

$$
 \boxed{\quad Nh\left(\frac1{D_{34}}-\frac1{D_{43}}\right).\quad} \tag{1}
$$

All unmentioned terms are identical. This is a nonzero rational function, for example by its residue at the generic $(q-k_3)^2=0$ divisor. Its two terms are exchanged by a unit-Jacobian affine substitution, so it represents zero under graph relabeling and in a shift-invariant integration scheme. This example uses a gauge-equivalent second SYM copy, as permitted by the one-dual-copy condition. It would be incorrect to advertise this particular shift as preserving the color sum pointwise in the drawing chart.

## 2. Criteria for arbitrary multiplicity

Choose two loop chords per graph and express each internal momentum in terms of the same two vector indeterminates and the external momenta, fixing the orientations, affine shifts and any change-of-variables factors. Let $w_i$ contain the inverse propagator product in the denominator and the combinatorial weight. With one unchanged dual copy the change is $\sum_i n_i d_i$ where now $d_i=w_i\Delta_i$ denotes a **weighted shift**. For a Jacobi move with common residual denominator and aligned routings this is zero by the linear identity on the three $n_i$. More generally, take the free graph space over the rational function field and quotient by the vertex signs and the Jacobi rows **valid with these exact arguments**. The shift vector is annihilated by every numerator assignment satisfying those rows if and only if it belongs to their span. This is the row-space/null-space duality theorem. This tests exactly what follows from the stated algebraic identities alone. Accidental relations in one Lie group or zeros of one helicity component need not be Jacobi consequences.

For the stronger convention of exact fixed-chart color equality, if the color kernel is generated by those aligned rows, every such shift cancels with the unchanged dual copy. For an individual dual assignment one need only test its contraction with the shift. One cannot use a row whose third numerator requires a loop substitution at a different argument. In an expansion as aligned moves indexed by $a$, let $f_{ai}$ be their gravity summands in the local charts, so $\sum_i f_{ai}=0$. If $R_{ai}$ are the substitutions into the chosen chart, their entire residual is

$$
 \sum_{a,i}(R_{ai}^*-R_a^*)f_{ai}
$$

with any one common substitution $R_a$ per move. This gives a direct test for cancellation between different routing defects. It is the source of (1).

For two completely specified pairs $(n,m),(n',m')$, even with different dual copies, there is the following necessary and sufficient finite test. Form

$$
 f_i=w_i\left((n'_i-n_i)m_i+n'_i(m'_i-m_i)\right)
$$

on the union of graphs with zeros inserted. For each irreducible loop-dependent factor $b$ in any denominator let $e$ be its largest multiplicity. Reduce $\sum_i b^e f_i$ modulo $b^e$ in the localization at $(b)$, where all denominators prime to $b$ are invertible. Require zero for every factor. Then test the remaining polynomial part for zero, e.g. its coefficients after exact division. This works because the loop-coordinate polynomial ring over the external field is factorial. The first tests remove exactly all poles, including lower orders at repeated factors. If the sums decay along generic rays at infinity the polynomial test is automatic. The test can equivalently be implemented by clearing denominators **after** solving the four-dimensional kinematic constraints. It does not require that the two shifts separately preserve a fixed color chart or that both factors are dual. In particular, dropping the product of two shifts without a separate argument is unjustified.

## 3. What on-shell input can fix

The invariant cuts use **physical cut momenta**, with all graphs contributing to a cut routed onto those same edges. In (1) the two right paths on such a cut must be matched starting at the same external leg. Their residual vanishes. A residue at fixed formal $q$ in a drawing is a different operation.

Here is a precise reconstruction prescription. Use a common global integrand basis and cut merging, as in [arXiv:2408.06686, §§2–3, especially §3.2](https://arxiv.org/pdf/2408.06686), with a fixed ordering and loop routing of every parent and contact graph. Compute the cut input from summed products of physical on-shell gravity trees, or double-copy the trees using [color–kinematics replacement](https://arxiv.org/pdf/1004.0476). Include lower cuts for the contact terms. For any fixed multiplicity and finite allowed numerator degree this is linear algebra over the external field. Choose a spanning list of allowed terms, reduce algebraic dependencies, and let $C$ send their coefficients to the list of cut functions after merging. Rational identities on cut components are tested by coefficient comparison or generic evaluation over the function field. Select the first independent columns of $C$ in the fixed order. Solve for the cut input in these columns, setting the other coefficients to zero.

Indeed correct input has a preimage by hypothesis, and the selected columns give a unique one in their span. It is the same rational output for either starting representation. Precisely the coset modulo $\ker C$ is determined by the cuts. When all kernel terms are removable by the adopted integrand equivalences, this selects a representative of the amplitude. If the cut set is incomplete, the prescription fixes only the cut-visible part. One must give additional data for any physically relevant kernel, such as terms invisible to strictly four-dimensional cuts when reconstructing a dimensionally regulated amplitude. One can use dimensionally complete unitarity data where needed. No choice of gauge-invariant on-shell data alone can distinguish the two raw representatives in (1). The fixed routing and section of the cut map are essential to the uniqueness statement.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
