# A quadratic form functor on the ordinary derived category, including at two

I use homological indexing. Write $T=(\mathbb R/\mathbb Z)[\mathbb Z^d]$ with inversion and $D_T P=\mathrm{Hom}_R(\bar P,T)$. All Laurent expressions have finite support. Use the graded adjoint $\tau$ on $B(P)=\underline{\mathrm{Hom}}_R(P,D_TP)$, i.e. interchange the arguments, apply inversion, and use the Koszul sign. It commutes with the Hom differential $\partial$. These are the conventions of [Definitions 2.29–31 and Appendix G](https://arxiv.org/abs/2610.40596).

## The construction

There is a contravariant functor $\mathcal Q$ on the full derived subcategory with the homology in the question. Its values are abelian groups. Here is a projective computation of it. For a bounded finite free representative $P$ take the middle homology of the three terms
$$
 B(P)_1 \ \xrightarrow{\ \partial(1-\tau)\ }
 \mathrm{im}(1-\tau:B(P)_0\to B(P)_0)
 \ \xrightarrow{\ \partial\ }\ B(P)_{-1}.
$$
Use precomposition in both variables for any arrow represented by a chain map. A form is **one element** of $\mathcal Q(X)$, and isometry is pullback along a single derived isomorphism. This prescription involves neither a localization of a category of braided objects nor a test over zigzags. In particular the automorphism group to use for a fixed $X$ is simply $\mathrm{Aut}_{D(R)}(X)$. We will prove that all choices in the computation are immaterial.

The use of the image **before** taking homology is essential. In degree zero the image consists precisely of skew pairings with alternating constant part. Off the diagonal of a homogeneous basis take one triangle and use its negative adjoint for the other. A diagonal can only occur on a degree-zero generator. Its Laurent polynomial is skew under inversion with zero constant coefficient, hence is $a-\bar a$ by taking one term per nonzero inversion pair. Conversely an image has the required property even on arbitrary vectors. In degree one the indices $i,-1-i$ never coincide, so every antisymmetric homotopy is in the image by the triangle argument. This identifies the displayed group on a free model with braidings modulo exactly the allowed changes. The calculation never halves a coefficient.

## Descent on morphisms

First suppose a finite direct summand is a free disk $U$ on $e,de$ of degrees $j,j-1$. On $P\oplus U$ the off-diagonal block of any degree-zero cycle in the middle term is null by an allowed boundary. Indeed the unrestricted mixed block with first input $U$ is a cycle in $\underline{\mathrm{Hom}}(U,D_TP)$, contractible by the disk contraction. Put its primitive in that one block, zero elsewhere, and apply $\partial(1-\tau)$. This removes both mixed blocks.

For the disk alone there are only two possibly nonzero cases. For $j=1$ the pairing on $de,de$ must vanish by the chain condition tested on $e,de$. For $j=0$ the only entry is on $e,e$. Write it as $a-\bar a$ as above. The unrestricted degree-one pairing on $de,e$ with value $a$ has differential with value $a$ on $e,e$, by the Hom rule $\partial h=d_Dh+hd$. Apply $1-\tau$ to this primitive. Thus restriction off a disk and pullback by the projection are mutually inverse on the middle homology.

For homotopic maps $f,g:P\to Y$, write $g-f=dH+Hd$. Let $U=\mathrm{Cone}(1_P)$, with differential $(x,y)\mapsto(dx+y,-dy)$ on $P_i\oplus P_{i-1}$. It is a sum of free disks, by using the generators $(0,e)$ and their boundaries as basis. The inclusion $u(x)=(x,0)$ extends the difference to a map $v:U\to Y$, $v(x,y)=(g-f)(x)+H(y)$, as the differential verifies. Factor both maps through $P\oplus U\to Y$ given by $(f,v)$ using sections $(1,0)$ and $(1,u)$. Both sections induce the **same** inverse of projection pullback. This proves homotopy invariance on arrows, including the quadratic cross term that a linear homotopy argument might miss.

Now bounded finite free models compute derived maps up to ordinary chain homotopy. They exist here by finite generation and regularity of the Laurent ring (resolve the finitely many homology modules and use the truncation triangles, or localize finite free polynomial-ring resolutions after clearing denominators). In particular a derived isomorphism acts invertibly. Changing a model with its identification with $X$ gives canonical compatible identifications by lifting the identity. This proves descent.

## Comparison for every tame input

Given a tame complex $F$, lift a derived identification from a bounded free model to an actual quasi-isomorphism $p:P\to F$ by K-projectivity, even if $F$ is unbounded over a quotient ring. Send its braiding to the class of $p^*\lambda$. This belongs to the displayed image since constant alternation pulls back. Independence follows from the same cone argument, which required the source of homotopic maps to be finite free but placed **no** freeness requirement on $Y$. For clarity in that case pull the given target pairing back to $P\oplus U$ first and use disk removal there. For any arrow $a:F\to G$ in a zigzag lift its derived arrow between free models. The two composites to $G$ are homotopic, and pulling back its antisymmetric correction gives an allowed boundary on the free source. Hence the construction takes the zigzag to an isometry.

Conversely realize any element by a middle cycle on its bounded free model. Every derived isometry of such classes lifts to a chain quasi-isomorphism of the free models, and equality in middle homology says precisely that the discrepancy is the differential of an antisymmetric homotopy. Connecting each original complex to its pulled-back model by $p$ completes the required zigzag. This proves both surjectivity and injectivity.

## Scope

The cross effect $\mathcal Q(P\oplus Y)/(\mathcal Q(P)\oplus\mathcal Q(Y))$ is the ordinary mixed Hom homology by the one-triangle argument. The extra information is on the diagonal. Forgetting to a derived map allows unrestricted primitives and can collapse classes at even order. In particular the semion pair distinguished in the source stays distinguished by the proved bijection. This answers the requested construction on the ordinary derived category. It does not identify it with a particular spectrum-valued hermitian K-theory functor, nor replace isometry by Witt equivalence.
