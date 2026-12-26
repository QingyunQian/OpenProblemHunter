# Two independent invisible coefficients at six points

Our test is the parity-even part of the planar two-loop six-gluon MHV ratio. I use the graph basis in [Bern et al., Fig. 3 and Eqs. (3.10)–(3.13)](https://arxiv.org/pdf/0803.1465#page=17). In this basis the targets are the coefficients of an inner product of two scalar labels on a double pentagon and a squared label on a hexagon-box. These two terms and the choice of basis are **known**. The aim is to obtain the coefficient polynomials from the on-shell prescription in [the proof](proof.md). The reconstruction itself needs neither the coefficient formulas being tested nor a dimensionally regulated amplitude as a black box.

## Momentum assignment and cuts

Every graph has two trivalent junctions joined by three paths $`L,R,M`$ from top to bottom. $`M`$ is the central edge. Put all external momenta outgoing, numbered as in the paper. Insert them on the other two paths in this order from the top.

| graph | left | right | missing factor |
|---|---|---|---|
| double pentagon (14) | 2, 1, 6 | 3, 4, 5 | $`G_{LR}`$ |
| hexagon-box (15) | 1, 6 | 2, 3, 4, 5 | $`G_{RR}`$ |

On each outside path the line momentum decreases by $`k_j`$ at leg $`j`$. With initial four-momentum $`a`$ and successive partial sums $`K`$, the cut equations on that path other than the first reduce to $`2a\cdot K=K^2`$. Solve them linearly, assigning any free components. For the initial left and right four-momenta $`a,b`$, the symmetric entries are

```math
G_{LL}=a^2,\qquad G_{RR}=b^2,\qquad G_{LR}=a\cdot b .
```

The last relation puts the middle line on shell, since

```math
d_M=(a+b)^2-G_{LL}-2G_{LR}-G_{RR}=2(a\cdot b-G_{LR}).
```

Thus the test uses nontrivial independent scalar labels, often of Gram rank two. One common collinear mass would miss this freedom. In `testpoint` use two disjoint pairs of isotropic flavour vectors $`e_j,f_j`$ with $`e_j\cdot f_j=1`$. The labels are

```math
u_L=e_1-\tfrac12 a^2 f_1,\qquad
 u_R=-(a\cdot b) f_1+e_2-\tfrac12 b^2 f_2 .
```

They have exactly the required pairings $`-G`$. Use $`-u_L-u_R`$ in the middle. The test asserts all nine line conditions and both junction conservations. This specialization to residues is made to compare the answer in the paper's basis. Formula (5) can equally well be applied to unconstrained variables.

## Contraction in the four-dimensional multiplet

The test directly implements the closed cubic matrices (3)–(4) derived in the proof. It does not query a separate tree program at each vertex. These are maximal cuts and cannot test the instantaneous contact, which is covered by the general proof. In the program a packed record has four ordinary momentum entries and six formal flavour entries. The latter can be rotated together. Only the two ordinary transverse coordinates and the six flavour entries occur in the eight-component slope. The physical transverse projection of an external polarization is $`v=\epsilon_\perp-\epsilon^+s`$.

There are four state routings. Use all bosons, or choose one of the three paths for bosons and follow a closed fermion through the other two. All vertices in these maximal cuts are ordinary cubics. For clarity let $`M_j`$ be the product of the three-boson kernels along the path $`j`$ with the external slots contracted, in the local order (minus parent, outgoing external, child). At the top and bottom use order $`(L,R,M)`$ for both junctions, taking all momenta outgoing. The first routing just contracts the two three-boson tensors through $`M_L,M_R,M_M`$.

For each bosonic path $`j`$ let $`a,b`$ be the next two in cyclic order. Call the matrix in (4) $`F(P,v,Q)`$, with the slope of the boson leg implicit. Form $`U_a`$ from the ordered product of $`F`$ at consecutive momenta on $`a`$ and $`V_b`$ from the reversed product on $`b`$ (swapping the two fermion arguments there). The unsigned contribution is

```math
\left(\prod_{q\in a,b}\beta_q\right)
 \sum_{c,d} (M_j)_{cd}\,
 \mathrm{tr}\left[
 F(b_0,e_c,a_0)\, U_a\,
 F(a_{\rm end},e_d,b_{\rm end})\, V_b\right].
```

All $`\beta_q`$ in this displayed formula use the assigned top-to-bottom momenta. The eight-dimensional trace already implements the single chirality. Subtract the three fermion routings from the boson routing. To see the sign, strip the same oriented adjoint colour factors as for the vector graph. Orient the spin line down $`a`$ and up $`b`$. Relative to the fixed cyclic orders it changes the order of the two spin legs at one junction and at each external vertex of $`b`$. This gives $`(-1)^{1+n_b}`$ for $`n_b`$ emissions there. The $`1+n_b`$ reversed momentum numerators give the same sign, leaving the closed-loop minus. Equivalently one can derive the ordered trace directly by the null-block factorization in the proof. Opposite orientations of the same Majorana cycle do not double its weight.

Finally restore the planar cyclic order. The emission vertices on opposite paths have opposite orientation in the drawing, so with six emissions the relative sign is $`(-1)^{n_R}`$. The two junction orders have the same overall correction for both graphs. Omitting the relative sign would give a spurious sign flip between the two tests.

With $`k=\lambda\tilde\lambda`$ and an arbitrary reference spinor, the code uses $`\epsilon_+=r\tilde\lambda/\langle r\lambda\rangle`$, $`\epsilon_-=\lambda\tilde r/[\tilde\lambda\tilde r]`$. For each cut divide by the corresponding Parke–Taylor spinor ratio (angle brackets for MHV, square brackets for its parity conjugate), and **add** the two results with the common planar sign. The conjugate ratio is evaluated at the same momenta with the opposite helicities. This projects onto the parity-even component up to a common factor. Denote the result by $`Y`$. Use visible data to fix the single remaining overall constant, absorbing the conventions for the graph measure, polarization, tree, parity average and coupling.

## Matching a basis, without feeding the invisible coefficients to the fit

Work in units of the common $`1/16`$ in (3.10)–(3.11) of the reference, i.e. multiply the reference residue by 16. On a ninefold cut only terms carrying all nine poles survive after stripping those denominators. The hexagon-box has no visible ninth-pole term in this basis. On the double pentagon compute $`B`$ from the **visible** terms (12),(13) in Fig. 3. For the displayed labeling write $`L_0,R_0,R_{\rm end}`$ for the assigned initial and final path momenta, including their scalar labels. The contribution before symmetry factors is

```math
(L_0+k_3)^2
 \left[c_{12}(-R_{\rm end}+k_6)^2+c_{13}(R_0+k_2)^2\right],
```


```math
c_{12}=s_{345}(s_{234}s_{345}-s_{61}s_{34}),\qquad
 c_{13}=-s_{345}^2s_{56}.
```

The minus on $`R_{\rm end}`$ matters because (12) defines its right momentum from the lower junction outwards. Sum over the four graph-preserving relabelings (interchange left/right and top/bottom) with the factor $`1/2`$ of each term. For (14) the four copies with factor $`1/4`$ have identical missing factor and coefficient. For (15) the two copies with factor $`1/2`$ coincide. Use $`B=0`$ for (15).

At fixed external kinematics two different double-pentagon points, using the respective monomials $`u=G_{LR}`$ and $`v=G'_{LR}`$, determine the common normalization $`d`$ by eliminating the unknown coefficient.

```math
d=(Bv-B'u)/(Yv-Y'u).
```

The value here is $`-1`$. For each new configuration compute

```math
C_{14}=(dY_{14}-B)/G_{LR},\qquad
 C_{15}=dY_{15}/G_{RR}.
```

This is a test of the published *basis*, including the two stated monomials. The general reconstruction theorem is independent of the existence of that basis.

## Extraction and controls

We give each unknown the entire space of homogeneous quartics in the nine variables

```math
s_{12},s_{23},s_{34},s_{45},s_{56},s_{61},s_{123},s_{234},s_{345}.
```

The degree follows for polynomial coefficients by dimension counting (nine propagators and an extra numerator of mass dimension two in a two-loop dimensionless ratio). There are 495 monomials. The polynomial assumption is only for this test of the chosen representation. The verifier generates rational spinor data over each test field and enforces momentum conservation by solving for the last two dotted spinors. Vanishing pivots, degenerate two-body invariants and singular denominators are skipped. It finds 495 independent rows and checks all 48 further rows. For the first 12 valid rows it also changes the light-cone axis, reference spinors and helicity pair, permutes flavour labels, tests vanishing all-plus and single-minus contributions and uses another internal solution for each graph. Normalization is fixed before the fit.

With the notation

```math
T=s_{123}s_{234}s_{345}-s_{61}s_{34}s_{123}
   -s_{12}s_{45}s_{234}-s_{23}s_{56}s_{345},
```

the nonzero entries returned are precisely those of

```math
C_{14}=-2s_{345}T,\qquad C_{15}=2s_{61}T.
```

This matches Eq. (3.13). The fit never reads these two target polynomials. It calls `compare.py` afterward. This is a reproduction test of a known result, which was consulted in designing the test. Run `python3 -IB check.py` (prime 10009). For the independent modular repeat change just `p=10009` to `p=12289` in a copy in the same directory. See [the second transcript](second.txt). The two runs needed 561 and 560 proposed kinematic points respectively. Signed residues agree in every slot. The two modular tests are exact in their own fields. Even a single full-rank minor certifies characteristic-zero rank for a rational lift of those spinors, since the solved denominators are units modulo the test prime. They are not a characteristic-zero identity proof by sampling. The proof of equality on all cuts uses the vertex and Gram argument. No assertion of uniqueness modulo integral rearrangements is necessary.

All matrix operations in the verifier are bilinear without complex conjugation. Use 64-bit Python with the indicated NumPy version. Values are reduced before long products. For both primes even the quartet of invariant factors is below $`12289^4`$, dot products in the fit involve at most 495 pairs of residues and the longer coefficient products in `visible` use Python integers. The paired computations also found the same answers in development using a covariant spin sum on separate sample checks. The latter is an optional cross-check and does not appear in the reconstruction.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
