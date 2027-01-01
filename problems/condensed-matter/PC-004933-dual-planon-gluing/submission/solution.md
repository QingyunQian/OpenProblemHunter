# PC-4933 · The constraint and planon quotients are dual for exact self-dual excitation presentations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Constraint-group and planon-quotient isomorphism in physically realized fracton orders](https://openrsi.foundation/openrsi-physics/commons/p/PC-004933/)

**Partial result**

For a finite-exponent planon-modular sector module with an exact length-two self-dual presentation, I prove that the quotient by planons is isomorphic to the character group of the plane-charge constraints. The key step identifies the entire planar part of the dual module, including possible finite-index enlargements. The result handles composite exponents and three or more planes.

I do not assume that every gapped bosonic lattice Hamiltonian has such a presentation. The step from a general physical model to the required module duality, or a counterexample outside it, remains open.

## Scope and result

Write $A=\mathbb Z/n$, $R=A[\mathbb Z^3]$ and use a bar for reversal of translations. Suppose the finitely generated point-sector module $S$ has the plane-charge structure of [the question's source](https://arxiv.org/abs/2412.14320). Explicitly, the finite list of rational orientations has rank-two translation lattices $T_a$ fixing $Q_a$, the joint map embeds $S$ into $Q=\bigoplus Q_a$ with surjective coordinate projections, and each $Q_a$ has no nonzero finite translation submodule. As usual, a sector fixed by two independent translations in the plane is a planon of that orientation (or zero). Finite periods inside the planes may be absorbed by choosing sublattices. Absence of finite plane-charge submodules also follows from the detector definition when a fixed planon has zero braiding with a sector translated sufficiently far in the normal direction. A finite orbit would repeat the same pairing arbitrarily far away, hence would represent zero in that quotient.

The additional duality hypotheses are
$$
\operatorname{Ext}^2_R(S,R)\simeq\overline S,\qquad
\operatorname{Ext}^3_R(S,R)=0.                                      \tag{1}
$$
Then as finite abelian groups
$$
\mathcal W_1\simeq\operatorname{Hom}(C,\mathbb Q/\mathbb Z)\simeq C .
$$
The last isomorphism is noncanonical. The argument keeps the whole group, not just its order or its reduction modulo a prime.

For example, a checkable sufficient presentation is an exact complex
$$
0\longrightarrow R^s\xrightarrow{\sigma} R^{2q}
\xrightarrow{\sigma^\dagger \Lambda}R^s\longrightarrow S\longrightarrow0
$$
with $\dagger$ the transpose followed by translation reversal and $\Lambda$ an invertible symplectic matrix. Dualizing gives cokernel of $\sigma^t$ in degree two, isomorphic to $\overline S$ since $\overline\Lambda$ is invertible. The resolution ends there. These are the no-generator-relation, exact-centralizer and physical-syndrome assumptions for a free Pauli stabilizer description. They must be checked, in particular that the displayed cokernel is the point-sector module. I use the module framework of [Haah](https://arxiv.org/abs/1204.1063) and [Ruba and Yang](https://arxiv.org/abs/2204.06023).

## Plane bookkeeping

Write $P_a=S\cap Q_a$. It equals $S_a$: a vector with only that component is fixed by $T_a$, and any planon of orientation $a$ projects trivially to every other component since two distinct plane lattices together span a finite-index subgroup. Put $P=\bigoplus P_a$.

For completeness $Q/P$ is finite. For each $b\ne a$ choose $t_b\in T_b$ transverse to $a$. Then $\prod_{b\ne a}(t_b-1)$ sends $Q_a$ into $P_a$ by applying it to a lift in $S$. The quotient is finitely generated over $A[\mathbb Z^3/T_a]$ with this additional annihilator. The translation quotient is a finite group times an infinite cyclic group. Reversing individual transverse translations up to units makes the product a polynomial in the infinite generator with invertible constant and leading coefficients in the finite group ring. Thus the quotient is finite over $A$. For one plane the empty product gives $P_a=Q_a$. This proves finiteness of $C$ and $S/P$ too.

## Two duality facts

Write $E^j(M)=\operatorname{Ext}^j_R(M,R)$. For any finite translation module $D$,
$$
E^j(D)=0\ (j<3),\qquad E^3(D)\simeq\operatorname{Hom}_A(D,A)
$$
as additive groups. Indeed kill the three elements $x_i^m-1$ for one common translation period $m$. They form a regular sequence, successively monic in distinct Laurent variables even over $A$. For a regular sequence of length $l$ annihilating $M$, with quotient ring $B$, the change of rings gives $E^j(M)=0$ below $l$ and $E^l(M)=\operatorname{Hom}_B(M,B)$. To recall the justification, the Koszul resolution gives $\operatorname{Ext}_R^q(B,R)$ only in degree $l$, where it is $B$. Applying $\operatorname{Hom}_B(M,-)$ to the derived Hom from $B$ therefore shifts degrees by $l$ (equivalently use an injective resolution of $R$ and the Hom adjunction). In the finite case $B$ is a finite group ring and taking the identity coefficient identifies $\operatorname{Hom}_B(D,B)$ with $\operatorname{Hom}_A(D,A)$, inverse $f\mapsto[d\mapsto\sum_g f(g^{-1}d)g]$. Composing $A\to\mathbb Q/\mathbb Z$, $1\mapsto1/n$, gives precisely all characters.

Likewise if $M$ is killed by the two plane translations minus one, then $E^2(M)=\operatorname{Hom}_{A[\mathbb Z^3/T_a]}(M,A[\mathbb Z^3/T_a])$. Use a lattice basis in Smith normal form for the two relations. This dual has no elements fixed by a transverse translation except zero, since the values have finite Laurent support. No freeness of $M$ over the residual ring is needed.

## Identifying the whole planar kernel

The long exact sequence of $0\to S\to Q\to C\to0$ gives
$$
0\to\bigoplus_a E^2(Q_a)\to E^2(S)\to E^3(C)\to0.
$$
The left image consists of planar elements. Equality with the sum of *all* planon subgroups does not follow from its finite index alone.

Fix $a$ and write $K_a=\ker(S\to Q_a)$. Since $K_a/\bigoplus_{b\ne a}P_b$ is finite, the first duality fact gives an injection
$$
E^2(K_a)\hookrightarrow\bigoplus_{b\ne a} E^2(P_b).
$$
No element on the right except zero is fixed by two independent translations parallel to $a$, by the second fact applied separately to every component. Thus every $a$-planar element of $E^2(S)$ restricts to zero in $E^2(K_a)$. Exactness for $0\to K_a\to S\to Q_a\to0$ puts it in the image of $E^2(Q_a)$. This proves equality and eliminates any enlargement by hidden planar elements. Using (1), reversal of translations does not change any fixed-plane condition. Taking the quotient gives the asserted character group.

Without (1) the same proof locates the quotient on the dual side as the kernel of $E^3(C)\to E^3(S)$. Identifying it with the physical quotient is the remaining issue for Hamiltonians without the presentation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004933/)

- [Plane charges and constraints](https://arxiv.org/abs/2412.14320)
- [Translation-module formalism](https://arxiv.org/abs/1204.1063)
- [Homological invariants of Pauli stabilizer codes](https://arxiv.org/abs/2204.06023)
