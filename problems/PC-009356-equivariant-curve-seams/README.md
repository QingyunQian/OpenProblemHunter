# PC-9356 | Two existence results for equivariant gauges

I use the transformation convention of [Eqs. (9)–(10) in the question's source](https://arxiv.org/pdf/2611.26679). There are two regimes where the existence question simplifies in quite different ways. In the first the reductive group can be infinite. In the second the number of variables is unrestricted.

## 1. A formal smooth logarithmic gauge on a punctured curve

Let $X$ be a connected smooth complex curve of finite type with at least one puncture. Work with a formal deformation of monodromy

$$
 M_\epsilon:\pi_1 X\longrightarrow GL(W)[[\epsilon]],\qquad
 M_0=R\circ\sigma ,
$$

where $\sigma$ is Zariski dense in a reductive group $S$ and $R$ is its representation. Here invertibility is over the power series ring. We require the unipotent correction to be $`1+O(\epsilon)`$ in some constant basis. Use cohomology with local coefficients for equivariant letters, as in [relative completion](https://arxiv.org/abs/alg-geom/9607019). In this section logarithmic means smooth on the real oriented blowup with at most logarithmic differential growth, allowing angular forms $`h(\arg z)d\arg z`$ at a puncture. The construction is not a meromorphic gauge theorem.

Cut the compact surface with boundary obtained by blowing up the punctures to a disk by $r=2g+p-1$ disjoint properly embedded arcs, with distinct endpoints ($`p`$ is the number of punctures). These can be taken as the cocores of the one-handles of the surface with boundary. A free system of based loops crosses the respective strips once, avoiding all other strips. Choose disjoint narrow rectangular neighborhoods of the arcs, radial at their ends, and a smooth bump $`\rho(t)`$ supported inside the transverse interval with integral 1. For any local system $E$ induced from $S$, a tuple $`b\in E_*^r`$ defines a closed local-system form

$$
 \eta_E(b)=\sum_j b_j^{\rm flat}\rho(t_j)\,dt_j .
$$

Identify fibers by the chosen crossing paths, transporting the coefficient in each simply connected strip. Extend by zero outside. Near the ends one can take $`t_j`$ an angular coordinate. **Every** pair of these forms has zero wedge, even with different coefficient systems, by disjointness and the one transverse coordinate within each strip.

The periods on the selected lifted paths give the tuple in the corresponding trivializations. Passing to cohomology takes the quotient by the coboundaries $`((R_E(\sigma_j)-1)v)_j`$, up to the choice of left or right trivializations. Indeed on the cut disk a closed form has a primitive, and the jumps of a primitive are exactly the free-generator cocycle. A change of its initial value gives precisely those coboundaries. This also proves the assertion without any assumption of trivial local monodromy at a puncture.

Decompose $`E=\operatorname{End}(W)`$ into $`S`$-types $`V_\alpha\otimes L_\alpha`$ with multiplicity spaces $`L_\alpha`$. In each $`V_\alpha^r`$ choose one linear complement to the coboundaries and a basis of that complement. Use the same basis on every copy. The corresponding $`V_\alpha`$-valued letters are cohomologically independent in each type. Equivalently the independent classes in the relative coefficient algebra are obtained by pairing these classes with a basis in $`V_\alpha^\vee`$, using the matrix-coefficient decomposition $`\mathcal O(S)=\bigoplus_\alpha V_\alpha\otimes V_\alpha^\vee`$ with left and right conventions interchanged if needed. Multiplicity is carried by matrices, not repeated exact letters.

### Matching the entire monodromy

Use the fixed flat $`M_0`$ bundle. Add a form $`B=\sum_{n\ge1}\epsilon^n B_n`$ using just the chosen letters with coefficients in the multiplicities. Flatness is automatic since $`d_\nabla B=B\wedge B=0`$. Suppose the constructed holonomies agree with the target modulo $\epsilon^n$, after a constant formal conjugation of the target. Divide the target generator matrices by the constructed ones on the right and take the order-$`n`$ coefficient. These differences form an arbitrary tuple in $`E_*^r`$; the free group imposes no relation. Changing the constant conjugation by $1+\epsilon^n v$ adds the tuple $`(v-\operatorname{Ad}(M_{0,j})v)_j`$. Kill the coboundary component this way. The remaining tuple is obtained by inserting $`B_n`$ in the strips. Indeed at this order the transport variation is the ordinary twisted period, since every product with a lower positive-order insertion has order at least $n+1$. Choose crossing trivializations to give the right-divided variation above. This proves the induction starting at $n=1$.

The products of conjugations converge formally. The connection takes values in the pronilpotent algebra $`\epsilon E[[\epsilon]]`$ in the flat frame, with bracket raising filtration, and order $n$ needs at most $n$ integrations. In a continued frame the reductive transitions are just $`R(\sigma_j)`$, independent of position. To recover an actual basis transformation compare fundamental solutions from the same base point after the constant conjugation. Their ratio intertwines the two systems on the universal cover. Equal based monodromies cancel on the right of the two solutions, leaving precisely the change from the original transition cocycle to the constant reductive one on the left. This step uses equality of full holonomies, not only of their first variations.

For instance on the three-punctured sphere there are two strips. For a nontrivial rank-one character $`(s_1,s_2)`$ with $`s_1\ne1`$ one kills the entire first entry of each discrepancy by the unique scalar coboundary, leaving the second strip as the sole letter in this type. Keeping both would introduce a cohomological redundancy.

## 2. Finite deck group, any dimension, holomorphic logarithmic case

Suppose a connected finite Galois cover trivializes the reductive part, the deck group realizes $S$, and the original $\epsilon A$ and its deck pullbacks are global holomorphic logarithmic forms on a common smooth projective normal-crossing compactification. Suppose the transition matrices $`Z_\gamma`$ are single-valued on the cover with Laurent coefficients there and finite pole order in $\epsilon$. In the original frame

$$
 dZ_\gamma=\epsilon\bigl((\gamma^*A)Z_\gamma-Z_\gamma A\bigr).
$$

The bottom coefficient is constant. Once the preceding coefficient is constant, the next has derivative a global logarithmic one-form with a single-valued primitive. All its residues vanish by small-circle integration. A holomorphic logarithmic one-form with zero residues extends holomorphically, and its primitive extends locally across the divisor by integration on a polydisk. The global primitive is therefore constant by compactness. Induction makes **every** coefficient constant. The cocycle law is then the representation law. The original connection already has the requested properties assuming the original independent alphabet. There is no need to deform it.

These arguments leave open the unrestricted multivariable, infinite-reductive case. On an arbitrary base the products of independent representatives need not vanish at the form level. Exact nonzero curvature terms would need primitives that can spoil independence. The two proofs isolate precisely where the geometry of the base or of the compactification enters.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
