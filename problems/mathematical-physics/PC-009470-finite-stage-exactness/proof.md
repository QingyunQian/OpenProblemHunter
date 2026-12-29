# PC-9470. Exactness from finite Floer stages

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Answer.** Yes. In dimension at least four the primitive may even be made equal on a collar to the local primitive specifying the strong filling.

The point is to choose *all* the required orbit windows on the exact side before embedding even one neck in the other filling. The first window kills the unit, a second kills the finite-slope image of all ordinary cohomology by the pair-of-pants product, and a third detects the kernel of a restriction map. The third step is essential: recovering only the image on the boundary would miss classes supported in the interior.

We use the hypotheses of [PC-9470](https://openrsi.foundation/openrsi-physics/commons/p/PC-009470/). In dimension two a compact connected oriented surface with connected boundary has exact area form. The integral of any primitive around its single boundary equals the positive area, so adding an exact form makes its boundary restriction any positive one-form of that integral. This covers that dimension if included, with the particular boundary form then chosen with that integral. Below the dimension is \(2n\ge4\).

## 1. Floer input and conventions

We use [Zhou, *Symplectic fillings of asymptotically dynamically convex manifolds I*](https://arxiv.org/pdf/1907.09510), denoted Z, especially §§3 and 8. His Theorem F treats **tamed** ADC. Remark 8.16 already observes transfer of a finite witness for the unit under ordinary ADC. We need more than transfer of the unit. We do not invoke Theorem 8.11 for a general ADC boundary.

Use contractible orbits and the universal Novikov field \(\Lambda\) with rational coefficients, valuation \(v\), valuation ring \(\Lambda_0\) and monomials \(T^r\). Vanishing in the exact hypothesis implies vanishing after extension of scalars, including in the contractible summand containing the unit. Work with a common nondegenerate outer contact form \(\alpha\), chosen above the first ADC form and a positive distance away from it. On the exact side this amounts to scaling down if needed and adding an exact collar, which preserves vanishing and the boundary restriction data. The positive functions defining the various contact forms are compared in the same coorientation.

For a filling \(V\) with this outer form, take Z's autonomous Hamiltonian \(F\) of §8, zero on the filling and increasing convexly at the end, with the length filtration of Propositions 8.2–8.3 and regular truncation radii \(r_i\). Use a common end profile throughout. At a finite stage write
\[
 H^k(V;\Lambda)\xrightarrow{u_i} B_i^k(V)
 \longrightarrow P_i^k(V)\xrightarrow{\delta_i} H^{k+1}(V;\Lambda)
 \xrightarrow{u_i} B_i^{k+1}(V).
 \tag{1}
\]
Here \(B_i\) is full Floer cohomology through the given radius, \(P_i\) its positive quotient cohomology. Set \(p_i=\operatorname{res}_V\delta_i\), and denote continuation on \(P_i\) by \(I_{ij}\), \(j\ge i\). Thus \(\delta_j I_{ij}=\delta_i\). These are finite-dimensional vector spaces over \(\Lambda\). The cap disks for the positive generators can be chosen on the boundary because of fundamental group injectivity. The grading is integral since \(c_1=0\).

We spell out the finite-stage facts used below.

1. The short exact sequence of cascade complexes and the radius subcomplexes in Z, following Proposition 8.7, give (1). The marked count \(\mathcal P\) of §3 represents \(p_i\) by the comparison homotopy with restriction there, extended to strong fillings in §8.2. The homotopy is stagewise: its input is a positive generator in the window and the cylinder breakings stay in that window by the length filtration. For \(i\to\infty\) the full complex computes \(SH\) compatibly with the map from the ordinary part by Z, Proposition 8.8.
2. A stage ending on a linear part of slope \(l_i\) off the period spectrum computes ordinary finite-slope \(HF(l_i)\) for the **full** complex, with \(u_i\) continuation from small positive slope. To see the finite version of Proposition 8.8, continue that linear part to infinity instead of allowing the next increase. The integrated maximum principle (Z, Lemma 2.5) identifies the retained cascade counts. Perturb the zero part by a small Morse Hamiltonian and then the finitely many circle families as in that proposition. The cascade comparison is a quasi-isomorphism on the finite filtration by the Morse term and orbit families, identifying the small-slope map by continuation from the zero-length part. Equivalently use the finite linear extension at the intermediate step of the proof of Proposition 8.8. We never require that the zero-length generators of a general perturbed Floer complex form a subcomplex (see Z, footnote 11). The exact sequence uses the unperturbed cascade model.
3. With \(l_j>2l_i\), the finite-slope product and compatibility with continuations give
\[
 u_i(1)=0\quad\Longrightarrow\quad u_j(a)=0
 \quad\text{for all }a\in H^*(V;\Lambda).                     \tag{2}
\]
Indeed multiply \(u_i(1)\) by \(u_i(a)\) and continue to \(l_j\). Moving the two input continuations past the pair of pants gives the product at very small slope followed by continuation to \(l_j\), hence \(u_j(1*a)\). The small-slope product has unit 1; its other quantum corrections need not vanish. Choose the slopes with their doubles off the spectrum, possible by choosing the profile initially. For this input see [Ritter, *Floer theory for negative line bundles via Gromov–Witten invariants*](https://arxiv.org/pdf/1106.3975), §2 (in particular Lemma 13, the compatibility preceding it and the remark about finite slopes following it). Here only the general conical-end Floer theory in §2 is used. Its weak monotonicity condition holds since \(c_1=0\); §2.6 and Remark 68 address characteristic zero. One may extend to the common Novikov field by sending the spherical weights to the corresponding area weights. Alternatively the continuation compatibility follows by varying the lengths of the three continuation collars on the pair of pants with output slope at least the sum of input slopes. The two ends of this one-parameter family give the maps just described. The slope inequality allows subclosed perturbation data on the end, and sphere bubbling is excluded in these dimensions of moduli spaces by semipositivity. This argument is on **full** finite-slope groups. It does not put a product on a positive quotient.

## 2. What can be carried across one neck

Fix finitely many stages through \(b\), with their end and Hamiltonian fixed. We need just two sorts of statements about the diagrams on the positive part, over \(\Lambda\):
\[
 \begin{split}
 &z\in\operatorname{im}p_i,\\
 &\ker p_i\subseteq\ker I_{ib}.
 \end{split}                                                  \tag{3}
\]
For any given strong filling \(X\) as in the question we can pass these statements from \(W\) to a **single** rescaling and collar extension \(X'\) of \(X\). Its scale may depend on \(b\). Here is the justification, including the issue of unbounded Novikov exponents.

### Geometry of the comparison

Choose one ADC graph \(Y_m\), given by \(\alpha_m\) inside the negative symplectization of \(\alpha\), whose \(D_m\) exceeds the action bound for all exterior inputs through \(r_b\). The bound uses Z's sign convention, i.e. a bound on negative action depth. It is finite since only finitely many outer Morse–Bott circles occur. Take strict slack. Put this graph in the common exact collar by scaling the strong form by a sufficiently small positive constant, then attaching the symplectization up to \(\alpha\). This works because \(\alpha_m\) **at that one index** has positive minimum relative to the strong boundary form. The exact side has an inward symplectization of arbitrary finite depth by Liouville flow. Scaling on \(X\) is performed before computing any of its Floer groups. There is no comparison of the Floer groups at different scales of \(X\).

Use the one-neck step in Z, Proposition 8.10(1), whose proof uses the first step of Proposition 3.12. More explicitly, fix an upper precision \(J\) in action and stretch at this graph. In the common exterior, the energy identity for the punctured top curve, capped there using boundary disks, bounds its total negative Reeb period by the available exterior action depth. This is the period estimate in the proof of Proposition 3.12. For a cylinder the other exterior end takes away part of the available depth, and for the marked plane the marked point is on the common outer boundary. An interior Novikov area cannot be added to this exterior estimate: the upper piece is in the exact cobordism. The purpose of \(J\) is compactness of the **whole** curve, not an increase in the required Reeb period cutoff. Any extra negative puncture gives a contractible orbit by the genus-zero breaking and the injectivity hypothesis, and costs \(\mu_{\rm CZ}+n-3>0\) in the exterior dimension formula. Regularity for the exterior moduli spaces of the two types in Z, Fig. 3, therefore excludes such a breaking of a rigid count. This is precisely the exterior argument of Proposition 8.10 for the positive differential and \(\mathcal P\), with its §8.1 sphere control for \(c_1=0\).

Consequently for any finite \(J\) a sufficiently long neck identifies the two positive complexes, their inclusions and their boundary counts **at once** through \(r_b\) in the nonnegative action window modulo precision \(J\). No inductive choice of further inner graphs is used. In Proposition 8.10 the common lower bound on a whole ADC sequence provides room to keep going to larger radii in one filling. Its one-neck proof here only needs the graph just embedded. If a further unused inner graph is desired in that setup, fit the next graph as well by the same finite rescaling. We have no need for part (2) of that proposition. The exterior counts agree with weights and signs, by the common cappings and coherent orientations. At any fixed \(J\) continuation in almost complex structure, with Hamiltonian unchanged, identifies the window diagram with that for fixed regular choices on each side (Z, Proposition 8.9 and §8.2). It respects reduction to smaller precisions by using the same continuation data. One can take common regular data for the finitely many reductions in use, or perturb within the regular window as in the proof of Theorem 8.11. Thus no single neck length is asserted to cover unbounded energy.

### Passing (3) through the action windows

Here is an explicit finite-dimensional argument; it avoids interchanging the direct and inverse limits of a full symplectic cohomology theory. Normalize each generator by its cap action so its nonnegative-action lattice is free over \(\Lambda_0\). The differentials, the inclusions and the boundary count respect those lattices by the energy identity. Replace the fixed boundary Morse complex by projection to its cohomology using a rational splitting. Below \(p\) also denotes this cochain-level map into a vector space with zero differential. Use quotient by valuation at least \(J\) as precision \(J\) (equivalently shift endpoints slightly in the closed-window convention). Work with the fixed complexes and the truncated cohomology comparisons just obtained.

For the first assertion in (3), clear denominators once to realize \(T^C z\) by an integral cocycle on \(W\). For every large \(J\) its image under the comparison is a class on \(X'\) represented by some integral \(v_J\) with
\[
 (d v_J,p v_J)=(0,T^C z)\pmod {T^J}.
\]
The image of any finite matrix over \(\Lambda\) is closed: use invertible row and column operations to reduce to a coordinate subspace. This proves the first assertion over the field.

For the second assertion let \(v\) be an integral cocycle on \(X'\) with \(pv=0\). Carry its class at precision \(J\) to \(W\), represented by an integral vector \(w_J\) satisfying \(d w_J=p w_J=0\pmod {T^J}\). There is a constant \(C\) independent of \(J\) such that \(w_J\) is within valuation \(J-C\) of a true solution \(w'_J\) of these two equations. Indeed apply a fixed linear right inverse on the image of the stacked matrix \((d,p)\) to its small error and subtract. The matrix of this inverse has valuation bounded below. Take \(C\) a nonnegative integer large enough. For large \(J\), \(w'_J\) is integral. By (3) on \(W\), \(I_{ib}w'_J\) is a coboundary over the field. A fixed right inverse on the image of the differential at stage \(b\) shows that \(T^D I_{ib}w'_J\) has an integral primitive with \(D\ge0\) independent of \(J\). At precision \(J-C\) the same therefore holds for \(T^D I_{ib}w_J\). Carry this assertion back using the comparison at the reduced precision obtained from the **same** stretch and continuation as at \(J\). It says \(T^D I_{ib}v\) is a coboundary modulo \(T^{J-C}\) on \(X'\). Closedness of the fixed field-valued differential image gives the desired result after dividing by \(T^D\). General cocycles reduce to integral ones by a scalar. This proves (3). In particular we have not inferred exact kernel detection at a single fixed finite Novikov precision.

## 3. Choosing the windows on the exact side

In the direct limit of (1) for \(W\), vanishing \(SH\) gives an isomorphism \(\delta_\infty:P_\infty^k(W)\to H^{k+1}(W;\Lambda)\). Choose stage \(a\) large enough that the boundary unit is in \({\rm im}\,p_a^{-1}\), where the superscript denotes **input degree** \(-1\). Also require \({\rm im}\,p_a^0=H^1(Y;\Lambda)\), using surjectivity of restriction and a finite basis. These conditions hold at a single stage by taking representatives and then continuing.

Choose stage \(i\) with \(l_i>2l_a\). In input degree 1, every element of \(\ker p_i^1(W)\) has \(\delta_i=0\) since \(H^2(W)\to H^2(Y)\) is injective. Its direct limit class is zero by injectivity of \(\delta_\infty\). This is a **finite-dimensional** kernel. Choosing a basis and taking the maximum of finitely many vanishing stages produces \(b\ge i\) with
\[
 \ker p_i^1(W)\subseteq\ker I_{ib}(W).                         \tag{4}
\]

Apply Section 2 once with these stages. On \(X'\), connectedness identifies the ordinary degree-zero unit from its restriction, so \(1\in{\rm im}\,\delta_a\). Equation (1) gives \(u_a(1)=0\). Equation (2) gives \(u_i=0\) in every degree, hence \(\delta_i\) is onto. Meanwhile the degree-zero input comparison at stage \(a\) already gives surjectivity of \(H^1(X')\to H^1(Y)\).

Now take \(v\in H^2(X';\Lambda)\) with zero boundary restriction. Write \(v=\delta_i x\). Then \(p_i x=0\), so by the transferred (4) we have \(I_{ib}x=0\). Consequently
\[
 v=\delta_b I_{ib}x=0 .
\]
This gives the missing injectivity. The two ordinary restriction statements are unchanged by adding a collar and hold over \(\mathbb Q\) by faithful scalar extension. No conclusion about a full action-filtered identification on the original strong filling has been used.

## 4. Primitive

Return to the original \((X,\omega)\). The restriction of \([\omega]\) vanishes since the strong collar is exact. The injection just proved, extended to \(\mathbb R\), gives \(\omega=d\beta\). Write \(\lambda_0\) for the prescribed local collar primitive. The closed form \(\beta-\lambda_0\) on that collar is cohomologous to the restriction of a global closed form by the degree-one surjectivity. Subtract this global form from \(\beta\). The remaining collar difference is \(df\). Subtract the differential of a cutoff extension of \(f\), equal to \(f\) near \(Y\). This gives the required primitive and the positive boundary form.
