# PC-9586 | A differential frame copy with a spin-two pairing

Here is a **differential** prescription. Its input is the tree Yang–Mills Witten representation, with the two ends of an internal line still available separately and with its local quartic term. Its output is a formula by differentiation and one Dirichlet inverse for all polarizations in $`d\ge3`$. It works before radial integration. It requires no fitted gravitational four-point function or free contact coefficients. Overall couplings and a common choice of boundary scheme are understood.

The distinction between an algebra replacement and a product of scalar spectral numerators matters here. We impose the kinematic Jacobi identity on differential brackets. Contraction of two brackets must also be changed, since the new index is a tangent index. We give the contraction, its entire contact prescription and a separate cut calculation. We do not assert an ordinary BCJ identity for the three *integrated* exchange diagrams.

## 1. Differential color data and the replacement

Work first with Euclidean Dirichlet kernels and analytically continue the boundary momenta. Use an orthonormal background frame $`b_a`$ on the Poincaré patch,

$$
b_z=(z/L)\partial_z,\qquad b_i=(z/L)\partial_i,\qquad
[b_a,b_b]=c_{ab}{}^k b_k,\qquad c_{zi}{}^j=\delta_i^j/L .
$$

A useful way to keep the color factors of pure YM uncontracted is

$$
D_a=b_a+A_a^I t_I,\qquad
F_{ab}=[D_a,D_b]-c_{ab}{}^kD_k,\qquad
\mathcal L_{\rm YM}\ \propto\ -\tfrac14\sqrt{\bar g}\,(F_{ab},F^{ab}) .
$$

Expanding this single polynomial to orders two, three and four is precisely the kinetic, cubic and seagull data of the gluon diagrams. In particular the quartic term is a product of the two color commutators. If individual gluon exchanges already include distributed seagulls, undo that distribution first. These operations specify the representative of YM data used by the map.

Replace $`A_a^I t_I`$ by a vector differential operator $`v_a=v_a{}^\mu\partial_\mu`$, and every commutator by the vector-field bracket, including its action on coefficients. Thus $`D_a\mapsto E_a=b_a+v_a`$. In Fourier space the second color operation on two vector waves is

$$
[X_p,Y_q]^\mu=i(X_p\cdot q)Y_q^\mu-i(Y_q\cdot p)X_p^\mu
$$

with radial derivatives kept as operators for radial profiles. Equivalently use $`X^\nu\partial_\nu Y^\mu-Y^\nu\partial_\nu X^\mu`$ throughout. The coefficient dependence of $`b`$ is essential. For three test fields the three nested brackets sum to zero as operators by associativity of composition, exactly the color Jacobi relation. For the curvature with the background commutator subtracted the corresponding identity is

$$
\sum_{\rm cyc}\big([E_a,F_{bc}]+c_{bc}{}^k F_{ak}\big)=0.
$$

It follows by insertion, since the $`c`$ here are constant and obey Jacobi. This is a curvature-dependent color-to-kinematics replacement on the unpaired differential vertices.

**Relation to four graph numerators.** There is also an exact Jacobi representative on the input side if one uses a common radial momentum $`p`$ for the three integrations. Orient the three color factors so $`\sum_i C_i=0`$. Write the native integrand as $`\sum_i C_i a_i/d_i`$ with $`d_i=p^2+q_i^2`$ for channel momentum $`q_i`$. Include the integration weights in $`a_i`$. A local term in channel $`i`$ can be inserted by completeness in the same radial measure, with a factor $`d_i`$ in $`a_i`$. One may likewise lift a term already integrated in $`p`$ by any smooth unit-integral weight. Use a cutoff on the radial vertices if necessary. Off the exceptional denominator locus set

$$
\Delta=\frac{\sum_i a_i}{3p^2+\sum_i q_i^2},\qquad n_i=a_i-d_i\Delta .
$$

Then $`\sum_i n_i=0`$ with the same colored integrand. On a generic cut $`d_i=0`$ this changes no residue. For a pair of such representatives the bilinear sum changes from the native product by $`-(\sum a_i)(\sum\tilde a_i)/(\sum d_i)`$, a possible spurious singularity. In our prescription the common shift is removed **before** changing the radial basis. If using the Jacobi representative, retain its native vertex decomposition and restore $`a_i=n_i+d_i\Delta`$ first. This is an algebraic change of representation and introduces no pole in the output. The differential replacement below fixes what happens to the contact terms invisible on these cuts. The graph shift alone would give no such rule.

Here are the remaining rules. They fix how two copies of the differential data are paired and how the AdS vacuum is held fixed.

* Let $`\theta^a`$ be dual to $`E_a`$, $`g=\eta_{ab}\theta^a\theta^b`$, $`e=|\det\theta|`$. Replace the measure by $`e`$. External vector pairs are symmetrized, with traceless projection for physical gravitons. For a general metric source use a symmetric coframe square root near the background.
* Restore the background bracket when forming the field strength in the moving frame. Put $`T^c{}_{ab}=-c_{ab}{}^c-\theta^c(F_{ab})=-\theta^c([E_a,E_b])`$, $`V_b=T^a{}_{ab}`$. Replace the contracted field-strength square by the bilinear form with diagonal

$$
-\mathcal T=-\tfrac14 T_{abc}T^{abc}-\tfrac12 T_{abc}T^{cba}+V_aV^a.
$$

Here the output index is first. The last two terms contract a copy index with an original index and implement the pure metric pairing. Simply copying the first contraction would propagate extra components.
* Include the background density $`-2\Lambda e`$, $`\Lambda=-d(d-1)/(2L^2)`$. At the radial cutoff include $`2\partial_\mu(eV^\mu)`$ in the bulk density and the Dirichlet term $`2\sqrt{|\gamma|}K`$ on the boundary with outward normal (spacelike radial normal). Use the same global action sign throughout. Subtract divergent local boundary terms in a covariant scheme, choosing no additional finite local terms. The overall normalization of this functional $`I`$ is $`1/(2\kappa^2)`$.

In particular the $`1/L`$ terms, determinant, inverse frame and boundary prescriptions belong to the rule. They act on vertices **before** sewing. The only prescribed scale in addition to couplings is the background radius. The pairing can be obtained by requiring a locally frame-rotation invariant kinetic action up to a divergence. For a direct check, the flat metric connection making $`E_a`$ parallel has torsion $`T`$. Subtract the Levi-Civita connection, expand its zero scalar curvature in the difference tensor (contorsion), and take the trace. The two derivative terms give $`2\nabla_\mu V^\mu`$ and the three quadratic contractions give

$$
R(g)=-\mathcal T+2e^{-1}\partial_\mu(eV^\mu).
$$

This familiar [teleparallel identity, (2.5)–(2.7)](https://arxiv.org/pdf/2209.01113) is dimension independent. It checks the pairing to **all** orders including boundary signs. It proves that the mapped functional is Einstein with Dirichlet boundary conditions. The frame-bracket interpretation and the torsion identity are existing ideas, see also the dynamical-frame discussion in [Reimagining Gravity](https://thesis.caltech.edu/18893/).

## 2. Explicit four-point operator

For use as a four-point rule, form $`I_j`$ by taking the coefficient of $`r_1\cdots r_j`$ in the above density and boundary rules with $`g=\bar g+\sum r_i h_i`$ and integrating. This finite coefficient prescription includes the inverse-frame terms through degree four. For example in background indices the coframe series is $`(1+H)^{1/2}`$, the inverse series $`(1+H)^{-1/2}`$, and the measure series $`\exp(\mathrm{tr}\log(1+H)/2)`$ with $`H=\bar g^{-1}\sum r_i h_i`$. These power series are truncated at the requested degree. Thus no gravitational contact data are needed as input.

Let $`H_i`$ denote a solution of the mapped linear problem with the prescribed $`i`$th boundary value. Write $`G`$ for the inverse of $`I_2`$ on zero-Dirichlet fluctuations modulo gauge, with regular interior conditions. One may use a linear background gauge with Dirichlet-preserving gauge transformations. Include the nondynamical components, or solve their constraints before inversion. Define $`J_{ij}(\cdot)=I_3(H_i,H_j,\cdot)`$ on this space. The connected four-source derivative is

$$
\boxed{\quad I_4(H_1,H_2,H_3,H_4)
-\sum_{ij|kl=12|34,13|24,14|23}J_{ij}\,G\,J_{kl}.\quad}
$$

Take the renormalized cutoff limit. The overall sign switches if the generating functional is defined as minus the Euclidean action. To verify the relative coefficients, the mixed second variation of the solution with fixed linear sources is $`-GJ_{ij}`$. Substitution in the quadratic and cubic terms leaves one negative contraction per unordered partition. Terms linear in higher zero-boundary variations vanish by stationarity. This is also a way to implement the rule using differential kernels alone. A spin-two inverse and the corresponding external legs replace the spin-one inverse and legs.

## 3. Independent cut check

Here is the explicit relation to the color-stripped three-gluon kernels. Use radial slicing and spatial metric $`(L/z)^2 e^h`$, with $`\partial_i h_{ij}=h_{ii}=0`$ at linear order. Normalizable cut modes obey the same transverse traceless (TT) condition. In these variables the lapse and shift have no linear TT response, and their quadratic responses multiply the vanishing linear constraints at cubic order. The determinant is independent of $`h`$ and the cubic radial kinetic term vanishes by $`\mathrm{tr}(h'[h',h])=0`$. The spatial curvature, after spatial integrations by parts, has cubic density, in common action units,

$$
\frac12(L/z)^{d-1}
\left(h_{ik}h_{jl}-\tfrac12 h_{ij}h_{kl}\right)\partial_k\partial_l h_{ij}.
$$

One way to obtain it is to use $`\det e^h=1`$, discard the spatial divergence, and expand $`g^{ij}\Gamma^k_{i\ell}\Gamma^\ell_{jk}`$ with $`g_{ij}=\delta_{ij}+h_{ij}+(h^2)_{ij}/2+\cdots`$ and $`g^{ij}=\delta^{ij}-h^{ij}+\cdots`$. The two terms with one quadratic Christoffel and the inverse-metric term give the two contractions above. This step uses no radial energy conservation.

For $`h_i=e_i e_i\,\phi_i`$, $`e_i^2=e_i\cdot k_i=0`$, set $`x_i=e_i\cdot k_{i+1}`$ cyclically and $`Y=\sum_{\rm cyc}x_i(e_{i+1}\cdot e_{i+2})`$. The stripped gluon cubic is $`2iY`$ up to sign and coupling. Equivalently its differential numerator is the cyclic pairing of the brackets in §1 with the third polarization. In the displayed gravitational density the first contraction gives the three pairwise products of the summands of $`Y`$, and the second gives half the sum of their squares. The mixed cubic coefficient is therefore

$$
\tfrac12 Y^2 (L/z)^{d-1}\phi_1\phi_2\phi_3 .
$$

Polarization gives the bilinear copy, since complex null squares span symmetric traceless tensors on the transverse space. This verifies the cut vertex directly using the **gluon** numerator. The radial measure changes from $`(L/z)^{d-3}`$ and the vector profiles to the displayed measure and spin-two profiles. There is just one radial integral per vertex.

In a channel of boundary momentum $`q`$, the dimensionless TT radial profiles diagonalize $`-w^{-1}\partial_z(w\partial_z)`$ with $`w=(L/z)^{d-1}`$. With delta normalization in $`w\,dz`$ take $`\phi_p=L^{-(d-1)/2}\sqrt p\,z^{d/2}J_{d/2}(pz)`$. Apart from the inverse kinetic normalization fixed by $`I_2`$, the propagating kernel is

$$
\int_0^\infty dp\ \frac{\phi_p(z)\phi_p(z')}{p^2+q^2-i0}
\left[\tfrac12(\pi_{ik}\pi_{jl}+\pi_{il}\pi_{jk})
-\frac{\pi_{ij}\pi_{kl}}{d-1}\right],\qquad
\pi_{ij}=\eta_{ij}-q_iq_j/q^2.
$$

Cutting replaces the denominator by its delta discontinuity. The tensor in brackets is precisely the symmetric traceless projection of the two vector polarization sums. Hence cutting the mapped exchange gives the product of the two copied cubic vertices summed over the normalizable graviton modes. Conversely cutting the vector diagram first, replacing the normalizable basis ($`d/2-1`$ to $`d/2`$), copying the two stripped vertices and projecting gives the same expression. Radial constraints and the local quartic have no propagating TT spectral denominator. Apparent inverse boundary Laplacians in solving constraints are distinct from additional radial poles.

For contact conventions, the cubic check used exponential **sources**. To work with linear metric sources also substitute $`h_{\partial}=\log(1+\bar\gamma^{-1}\delta\gamma)`$ in the generating functional through fourth order, including lower-point terms. This supplies coincident insertions on either end of a cut too. Equivalently keep the linear-source formula in §2 throughout. The chain rule commutes with taking the discontinuity provided these lower-point variations are retained. Longitudinal insertions follow by source diffeomorphisms, with the trace fixed by the local Weyl anomaly where applicable.

## 4. Ward identity and flat limit

The functional identity in §1 yields the covariant Dirichlet Ward identity

$$
\nabla_i^\gamma\left(\frac{2}{\sqrt{|\gamma|}}\frac{\delta I_{\rm ren,on}}{\delta\gamma_{ij}}\right)=0 .
$$

Three more variations act on the connection and density as well as on the response. They produce precisely the contact terms for stress-tensor conservation, since §2 computes the fourth variation of this same functional. Finite covariant scheme changes add the corresponding local variations consistently.

Finally the [momentum-space flat-limit theorem of Raju](https://arxiv.org/pdf/1201.6449) applies to these local Einstein tree diagrams. With the standard external wave normalizations the leading total-energy coefficient is the flat Einstein amplitude. Equivalently the large common radial position giving this singularity probes locally flat vertices, with derivatives on the warp factor suppressed relative to wave momenta. Boundary counterterms do not contribute to the leading generic total-energy singularity.

**Scope and comparisons.** The input retains the local differential YM representation. This construction does not claim to invert a table of integrated scalar form factors or to square the seagull-distributed spectral numerator. See the [spectral formulation](https://arxiv.org/pdf/2012.10460), [Mellin-momentum bootstrap](https://arxiv.org/pdf/2305.13894) and [Grassmannian construction](https://arxiv.org/pdf/2609.28639). The operational change here is to perform the bracket replacement and pure-metric contractions on the differential kernels before forming the Dirichlet inverse. This fixes the regular part together with the exchanges.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
