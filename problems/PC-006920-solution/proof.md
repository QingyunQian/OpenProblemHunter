# Recovering invisible numerator terms with massless four-dimensional input

## 1. A reconstruction rule and its scope

Consider massless $`\mathcal N=4`$ Yang–Mills, external **gluons** of any multiplicity and helicity, at two through five loops. Use the supersymmetric spin prescription of [Bern et al., Sec. III A](https://arxiv.org/pdf/0803.1465#page=21). It is the dimensional reduction prescription in which the spin interactions are those of dimensionally reduced minimal ten-dimensional super Yang–Mills and only the loop integrals are continued to $`D=4-2\epsilon`$. I work with bare amplitudes and fixed coupling normalization. The answer is an integrand up to generalized gauge choices and the usual scaleless/on-shell external-leg conventions, or equivalently the complete tree-sewn cuts, including contact terms. Planarity is unnecessary. One loop works as well, including orders in $`\epsilon`$ beyond the usual finite-part statement.

**Claim.** In this range the only dynamical oracle required is the massless, complex **four-dimensional** three- and four-particle tree S-matrix of the multiplet. There is a universal replacement on a particular representation computed from that oracle. One first keeps the eight boson and eight fermion states in a common light-cone basis. One extra insertion at a cubic vertex is a *linear combination of ordinary three-point data*, with the external state labels rotated. There are no extra insertions at quartic vertices. An even number of the cubic insertions is required in the gluon amplitude. A replacement of paired scalar flavour labels by entries of a formal Gram matrix gives the coefficients of the missing terms. There is no need for massive S-matrix data, regulator-dependent seed amplitudes or higher-dimensional tree or loop cuts as input.

Here is the meaning of "four-dimensional" in this claim. The arithmetic must keep independent variables for the components that a massless-cut calculation sets to zero. It can be carried out with four-momenta, four-dimensional state labels and auxiliary scalar indeterminates. The **scheme is specified**, just as when asking for agreement with a particular dimensionally regulated cut. Without specifying a continuation, the operation of restricting an arbitrary integrand to four-dimensional cuts has a kernel. Even a multiple of a nonzero extra-dimensional integral can be added invisibly. I do not infer the continuation from the restriction of the final integrand or from its four-dimensional gluon cuts.

I give both a proof and a nontrivial test. In [the six-gluon calculation](six.md) the rule recovers both invisible coefficients of integrals (14) and (15) in the parity-even planar MHV example, in the published basis. The test solves for two vectors of 495 coefficients with eight-state matrices. Those two published coefficients are used only for comparison after interpolation.

### Relation to prior work

- [Bern, Carrasco, Chiodaroli, Johansson and Roiban](https://arxiv.org/abs/2304.07392) ask about the structure near four dimensions and recovery from four-dimensional data. [The six-gluon calculation](https://arxiv.org/abs/0803.1465) obtains the two coefficients using dimensionally continued cuts. Its discussion also distinguishes what cancels in a finite remainder from what the amplitude integrand contains.
- The crucial *action-level* fact about the transverse derivative and the unchanged quartic is known. See [Ananth, Brink and Ramond](https://arxiv.org/abs/hep-th/0405150), especially the generalized derivatives and the cubic interaction. I use it and give a component argument below. [Higher-dimensional helicity](https://arxiv.org/abs/1010.0494), [massive amplitudes from soft scalar limits](https://arxiv.org/abs/1105.5385), and [Plefka, Schuster and Verschinin, Sec. 7](https://arxiv.org/abs/1405.7248) are related constructions. Four-dimensional identities can make a direct uplift of a *simplified amplitude formula* ambiguous.
- The result here is an on-shell input prescription. It fixes even the light-cone contact by on-shell subtraction, reconstructs the missing directions before any graph identities are used, gives a finite Gram polynomial rule with a stated loop range, and tests it by extracting the two polynomials. The known light-cone oxidation and the six-gluon answer themselves are prior results.

## 2. Input and output variables

Use a four-dimensional null pair $`n,\bar n`$ with $`n\cdot\bar n=1`$. All formulas can be complexified. Write a four-momentum as $`(\beta,h,y)`$, with $`\beta=n\cdot p`$, $`h=\bar n\cdot p`$ and two orthogonal transverse coordinates. Use the bilinear square $`2\beta h+y\cdot y`$ (multiply transverse spacelike components by $`i`$). Work first at generic nonzero plus components on all lines. Define $`s=y/\beta`$. A standard light-cone polarization with transverse unit label $`v`$ is $`v-(s\cdot v)n`$. Scalar labels are six more orthogonal states. Choose the common transverse normalization, absorbing factors of $`i`$ in states and the inverse factors in the duals. Fermions have the good light-cone spinor label, with momentum normalization absorbed on the line as detailed in Sec. 5.

Route $`L`$ loop momenta $`\ell_i`$ in the usual way. Introduce $`L`$ formal six-component scalar labels $`u_i`$ and a symmetric matrix $`G`$. For a line $`e`$ with four-momentum $`p_e=p^{\rm ext}_e+\sum_i a_{ei}\ell_i`$ assign $`u_e=\sum_i a_{ei}u_i`$. At the end of the calculation


```math
u_i\cdot u_j \longmapsto -G_{ij},\qquad
 G_{ij}=\mu_i\cdot\mu_j
```


in the positive extra-space convention $`P_i^2=\ell_i^2-G_{ii}`$. In particular the scalar part of each line denominator is


```math
d_e=p_e^2-\sum_{ij}a_{ei}a_{ej}G_{ij}.
```


The plus components and their prescriptions stay unchanged. The *numerator* rule below is the essential step. Merely changing denominators in a four-dimensional expression can give an erroneous result.

## 3. Learning the vertices with two massless samples and a subtraction

Here and below strip the momentum delta function, use consistent oriented colour and fermion orders and leave external state slots open. Supersymmetric packaging is optional.

**Cubic.** At fixed ordered $`\beta_i\ne0`$ with $`\beta_1+\beta_2+\beta_3=0`$, the amputated cubic is linear in $`w=s_1-s_2`$ and independent of $`h`$. For now use only the two ordinary transverse directions. Momentum conservation gives

```math
s_1-s_3=-\frac{\beta_2}{\beta_3}w,\qquad
 s_2-s_3=\frac{\beta_1}{\beta_3}w .
```

A common shift of the three slopes has no effect. Put $`s_2=0`$, $`s_1=w`$ and use the required $`s_3`$. Setting $`h_j=-\beta_j s_j^2/2`$ gives three massless momenta with conserved energy whenever $`w^2=0`$. Query the on-shell oracle at $`w=e_0\pm i e_1`$, where $`e_0,e_1`$ span the physical transverse plane. Both complex branches are required. The sum divided by two and difference divided by $`2i`$ determine the coefficients $`C(e_0)`$ and $`C(e_1)`$, with all component slots open. This already fixes the off-shell cubic for ordinary four-momenta in this basis.

**Quartic.** At fixed four plus components summing to zero, use any generic massless four-dimensional on-shell four-point kinematics with those components. Subtract all exchange trees computed with the just reconstructed cubic and the physical-state light-cone propagators. Keep the full remainder $`Q(\beta)`$ in the same convention. It is independent of the transverse coordinates and of $`h`$ and is the only contact required. For existence of a query point take $`y_1=-y_2=v`$, $`y_3=-y_4=z`$, and solve

```math
(1/\beta_1+1/\beta_2)v^2+(1/\beta_3+1/\beta_4)z^2=0 .
```

For generic $`\beta`$ the coefficients are nonzero. The relative complex angle is free, so one can avoid every channel pole. Exceptional choices follow by rational continuation. The subtraction works also with external fermions, using the same good-component external normalization for the full tree and the exchanges.

**Extra directions.** The eight bosonic states transform as the vector of the transverse rotation group. On the fermions use its chiral eight, decomposing into the two helicities of the four gluinos and their conjugates. The mixed rotations are fixed in the four-dimensional state basis in Sec. 5. For each scalar basis vector $`e_I`$, choose a quarter turn $`R_I`$ carrying $`e_0`$ into $`e_I`$. With state representations $`D_j`$ and the spin lift of the same turn, assign

```math
C(e_I;a_1,a_2,a_3)=
 C(e_0;D_1(R_I)^{-1}a_1,D_2(R_I)^{-1}a_2,D_3(R_I)^{-1}a_3).
 \tag{1}
```

This uses only linear combinations of the measured slots. The sign choice of the lift cancels since fermions occur in pairs. For each cubic in the graph use

```math
C_v^{(0)} + C_v^{(1)}
 =
 C_v(s_1-s_2)+
 \sum_{I=2}^7 \left(\frac{u_{1,I}}{\beta_1}-\frac{u_{2,I}}{\beta_2}\right)C_v(e_I).
 \tag{2}
```

The subscript on $`u`$ in (2) is local to the ordered lines. Keep $`Q`$ unchanged. No on-shell query with a nonzero $`u`$ occurs here.

## 4. Proof that these are all the vertices

Here is a derivation of the structural input to the algorithm. It also explains why it matters to use this gauge. It is a proof about the target theory, with no fitting to regulated amplitudes.

First work with the integer-dimensional spin theory defining the prescription. In null gauge $`A_\beta=0`$ (the component $`n\cdot A`$ vanishes), decompose the vector into eight transverse fields and the remaining longitudinal field $`a`$. The covariant derivative in the $`n`$ direction is just $`\partial_n`$. The Faddeev–Popov determinant on this gauge slice is field independent. From $`F_{nI}=\partial_n A_I`$, $`F_{n\bar n}=\partial_n a`$, $`F_{\bar n I}=\partial_{\bar n}A_I-D_I a`$ one reads off the dependence on $`a`$ after an integration by parts. Its quadratic kernel is proportional to $`\partial_n^2`$ and its source has the form

```math
\partial_n\partial_I A_I + g J,\qquad
 J\sim [A_I,\partial_n A_I]+\text{good-fermion bilinear}.
```

Only the derivative structure is needed here. The constrained half of the spinor has kinetic kernel proportional to $`\partial_n`$ and source proportional to $`\gamma^I D_I`$ applied to the good half. The longitudinal field couples only to the good current. For example in a null gamma basis $`\not{\bar n}`$ and $`\not n`$ have only an upper-right and a lower-left block respectively. Multiplying the Dirac equation by the light-cone projectors gives the stated algebraic elimination at nonzero $`\beta`$. The spinor elimination replaces the transverse part of the kinetic operator by a product of two transverse Dirac operators separated by $`1/\partial_n`$. Both Gaussian determinants are field independent.

It follows directly that the $`J\,\partial_n^{-2}J`$ vertex, the two-field term from $`D_I\,\partial_n^{-1}D_J`$ acting on two spinors, and the commutator square in $`F_{IJ}^2`$ are quartic and free of transverse derivatives. All cubics have just one transverse derivative, contracted covariantly. There are no higher vertices. The only appearance of $`\partial_{\bar n}`$ is kinetic. These statements are unchanged on ordinary dimensional reduction with zero scalar momenta. Transverse null boosts shifting every slope by a common vector leave the good-component basis fixed up to the eliminated gauge components. Equivalently the explicit component contractions below exhibit this cancellation. Thus momentum conservation at a cubic reduces the linear transverse dependence to one vector $`w`$. This proves both the off-shell interpolation property and the quartic subtraction property.

The transverse rotation group of the integer theory is $`\operatorname{Spin}(8)`$. Restriction to four-dimensional momentum leaves all eight labels in each statistics sector available in the amplitudes. Covariance implies (1), and the two physical seeds and their rotations span the entire linear dependence. There is no assumption about extending a four-dimensional identity on a high multiplicity tree. Even the quartic subtraction needs no such assumption. The vertex in the target theory has zero transverse derivatives, so the on-shell four-dimensional remainder at fixed plus momenta measures its entire tensor.

Consequently every tree built by the procedure is the target tree for arbitrary consistent scalar labels. The same propagator and interaction argument applies directly to loop graphs. In particular a nonmaximal cut is covered, because the uncut tree parts include their instantaneous contact interactions. One may work solely at the level of tree products on generic generalized cuts and their analytic continuations, without assigning a separate distributional meaning to individual light-cone poles. If using light-cone graphs directly the same causal axial prescription must be used throughout. Physical tree cuts do not depend on the gauge vector. This argument concerns the regulated perturbative amplitude, with massless zero-scale integrals treated in dimensional regularization.

## 5. Component version using only the multiplet matrices

Here is an explicit way to fix state conventions and implement the interpolation. It also avoids constructing $`R_I`$. Use $`S=(y,u)/\beta`$ for the extended slope. Suppress the common coupling and phases of the colour-ordered cubic. In the three-boson vertex the coefficient of $`\delta_{ab}`$ in slots $`a,b,c`$ is

```math
[\beta_1(S_1-S_3)-\beta_2(S_2-S_3)]_c ,
 \tag{3}
```

with the two cyclic terms included. This is the familiar three-gluon contraction when the slot labels are in the physical plane. With two equal scalar labels and a gluon it is the scalar minimal coupling. The three coefficients are therefore measured in four dimensions. The invariant tensor with three vector slots linear in a fourth vector contains only the three metric pairings. This gives (3) also for the scalar components of a slope. It can be checked by dotting momentum differences into $`v-(S\cdot v)n`$.

For a fermion line choose matrices on its **eight four-dimensional states**. Put $`K_0=1`$, $`K_1=iZ\otimes Z\otimes Z`$, and take $`K_2,\ldots,K_7`$ to be, in order,

```math
iX11,\ iY11,\ iZX1,\ iZY1,\ iZZX,\ iZZY
```

in tensor-product notation with Pauli matrices. The eigenspaces of $`K_1`$ are the two helicities with four flavours each. The other six are off-diagonal Yukawa matrices in a common basis. Write $`\bar K_0=1`$, $`\bar K_j=-K_j`$ for $`j>0`$, using a **linear** bar, and

```math
H(a,b)=\bar K(a)K(b),\qquad K(b)=\sum b_j K_j .
```

The seven nontrivial matrices anticommute and square to $`-1`$. Thus $`H(a,b)+H(b,a)=2(a\cdot b)1`$. For a boson $`v`$ between fermion legs $`P,Q`$ with gluon or scalar momentum $`k`$, the vertex along the spin line is

```math
H(S_P-S_k,v)+H(v,S_Q-S_k).
 \tag{4}
```

A reversal of momentum does not change a slope. In the corresponding contraction each intervening fermion numerator contributes its oriented $`\beta`$. Boson numerators just join the transverse labels. Include the closed fermion sign and use consistent colour orientations. Factors of $`\sqrt{\beta}`$ can equivalently be put on the two ends of each fermion line with matching crossing conventions.

Here are two checks that (4) requires no new dynamical constants.

1. Write $`S_P-S_k=w`$, $`S_Q-S_k=\rho w`$, where the ratio is fixed by plus momentum conservation. The two structures in (4) are $`(1+\rho)(w\cdot v)1`$ and $`(1-\rho)(H(w,v)-w\cdot v)`$. In a chiral eight the two-vector product can couple only by the singlet and the antisymmetric generators. Indeed the even Clifford endomorphisms on one chirality have basis degrees $`0,2`$ and half of degree $`4`$, with dimensions $`1,28,35`$. The last piece is a four-form and has no two-vector contraction. The two four-dimensional samples give the values at $`w=e_0`$. Choosing $`v=e_0`$ measures the singlet and $`v=e_j`$ measures $`(1-\rho)K_j`$ for **every** $`j>0`$, including all six Yukawas, after stripping common normalizations. Use generic $`\rho`$ and continue rationally. Thus in an oracle implementation the input matrices are fixed by physical-plane data. The rest is just $`H(e_i,e_j)=-K_iK_j`$ for $`i,j>0`$. A different basis for the spin states conjugates all the matrices. The spin generators for (1) are the antisymmetric Clifford products divided by two with the same orientation as the vector rotation.

2. To verify the target normalization directly, use two null blocks with upper-right entry $`1`$ in $`\not{\bar n}`$ and lower-left entry $`2`$ in $`\not n`$. For transverse Clifford matrices use opposite diagonal blocks. On shell the slash of a momentum factors as

```math
\not P =\beta_P
 \begin{pmatrix}1\\-\mathcal S_P\end{pmatrix}
 \begin{pmatrix}\mathcal S_P&1\end{pmatrix},
```

where $`\mathcal S`$ is Clifford multiplication by the slope. Between adjacent factors the polarized vertex gives

```math
\mathcal S_P\mathcal V+\mathcal V\mathcal S_Q-2(S_k\cdot v)1 .
```

Restricting the even products to one good chirality gives (4). The same calculation with all scalar slopes zero is the four-dimensional spinor and Yukawa seed. The longitudinal difference between the on-shell factorization and an off-shell numerator gives precisely an instantaneous term when divided by the propagator. It belongs to the contact fixed by subtraction in Sec. 3. The linear interpolation argument uses on-shell information only for the genuine cubic.

For example, the mixed 0–$`j`$ vertex insertion can be obtained with the boson in state $`j`$ and the slope in the physical plane, then rotating the arguments. Merely supplying a scalar loop mass but keeping the fermion and boson vertices at $`u=0`$ would lose this insertion.

## 6. Eliminating the auxiliary labels

For a graph $`g`$ let $`c`$ be its number of cubic vertices. Include all state sums, signs and colour factors in a multilinear contraction $`\mathfrak C_g`$ with the quartics fixed and propagator denominators stripped. The numerator difference from the graph with its ordinary four-dimensional numerator and its denominators already continued is

```math
\Delta N_g=
 \sum_{r=1}^{\lfloor c/2\rfloor}
 \ \sum_{J\subseteq\{1,\ldots,c\},\ |J|=2r}
 \left.\mathfrak C_g\big(C_1^{[J]},\ldots,C_c^{[J]}\big)
 \right|_{u_i\cdot u_j=-G_{ij}},
 \qquad
 C_v^{[J]}=
 \begin{cases}C_v^{(1)}&v\in J,\\ C_v^{(0)}&v\notin J.\end{cases}
 \tag{5}
```

Apply the rightmost substitution **after** taking the invariant contractions. The homogeneous term of order $`2r`$ is a polynomial of degree $`r`$ in $`G`$. Every coefficient is obtained by the scalar-state operations (1)–(4), propagators and four-dimensional contacts. Thus an alternative implementation interpolates with the monomials of degree at most $`\lfloor c/2\rfloor`$ in $`L(L+1)/2`$ formal variables, including degree zero for the original numerator. For $`n`$ legs one has $`c+2\#Q=n+2L-2`$ by counting incidences. This is a finite bound even without supersymmetric power counting improvements.

To prove (5), the external states are singlets under simultaneous rotations of the six scalar labels. The contractions use invariant metrics and spin products. Odd terms vanish under $`u_i\to-u_i`$ for all $`i`$. Products of scalar gamma matrices reduce to pair contractions and possibly a six-index alternating tensor. Two such tensors also reduce to pair contractions. A single alternating contraction on the $`L\le5`$ independent vectors vanishes, regardless of how many times those vectors occur. Equivalently the invariant polynomial ring in this range is generated by the Gram entries. Every complex symmetric $`L`$ square matrix can be factored by congruence as a Gram matrix of vectors in six slots, so the polynomial in those entries is unique. One can extract it by polynomial arithmetic or by interpolation on a tensor grid. No identities special to a lower Gram rank have been imposed.

To continue to $`4-2\epsilon`$, keep the $`G`$ entries as irreducible scalar products in the integral. This is the usual formal continuation of scalar integrals. The fixed spin prescription has no separate free $`D`$ index trace to be guessed. In the integer spin construction all spin sums ran over the full multiplet and the only leftover perpendicular vectors were the loop labels, so the above identity in *independent Gram variables* suffices. For an explicit view of the neighbourhood of four dimensions introduce Schwinger parameters in a Wick-rotated region, with extra Gaussian $`\exp(-\sum A_{ij}G_{ij})`$ and $`A=\sum_e \alpha_e a_e a_e^T`$. For a numerator polynomial insert the generator

```math
\left\langle \exp(\mathrm{tr}(TG))\right\rangle_A
 = \det(1-A^{-1}T)^\epsilon.
```

This follows by taking the ratio of two Gaussians first in $`d`$ ordinary extra dimensions and continuing $`-d/2=\epsilon`$. Differentiate symmetric off-diagonal sources with a factor $`1/2`$. In particular $`\langle G_{ij}\rangle_A=-\epsilon(A^{-1})_{ij}`$. Every positive-degree moment carries at least one factor of $`\epsilon`$ at fixed generic parameters, but the remaining integrals can have poles. Dropping the insertions before integration can therefore change the answer. The Gaussian identity assumes any light-cone denominator factors, which depend only on longitudinal data, have been left outside this integration.

The sum of $`\Delta N_g/\prod_e d_e`$ with the usual graph factors is the promised correction to this particular four-dimensional starting representation. It is not meaningful to attach a unique missing numerator to an arbitrary integrand reduced with four-dimensional Gram identities. To use a different starting integrand, subtract its chosen continuation from the complete result or compare on a spanning set of cuts. A separate finite change of scheme, extra evanescent couplings or arbitrary non-supersymmetric theories are outside the claim. At six loops even the purely algebraic orientation issue requires separate treatment. The proof here already includes all two-loop multiplicities of the proposed test theory.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
