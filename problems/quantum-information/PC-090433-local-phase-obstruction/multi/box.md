# Controlled homology for tensor products of local cocycle duals

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This note uses the base, coefficient system and twist notation of the [multilinear vanishing theorem](README.md). The base dimension is $r=2^\ell$. The key bounds below concern homology in a complex of centers whose dimension is at most $r$, independent of the radius and of the number of arguments.

**In base dimension eight, five or more local cocycle dual factors require no separation of Frobenius powers.** For any such tensor product, increasing the radius from $R$ to $9^5R$ kills all positive-degree center homology and the kernel in degree zero of the map to the global tensor of degree-one chains. This includes repeated or identical twists. For two to four factors the same conclusions hold under the separation condition (1) of the [main note](README.md).

## 1. Boxes and center chains

Use integer radii $R\ge1$, fixed independently of the tower parameter. Take the injectivity radius of the base sufficiently large for every neighborhood in the argument, including all stated radius increases. This holds eventually in the tower by the fixed-radius property used in the main note.

For a base cell $\sigma$, lift to the tree product. In each axis take the intersection of the closed radius-$R$ tree balls about all vertices of the projected cell. Use the full subtree on the resulting vertices. Denote by $P_R(\sigma)$ the resulting product box projected to the base. The definition is independent of the lift. Equivalently, a cell $\tau$ lies in this box when, simultaneously in every axis, every vertex of its projection is at distance at most $R$ from every vertex of the projection of $\sigma$. In particular
$$
          \tau\subset P_R(\sigma)\quad\Longleftrightarrow\quad
          \sigma\subset P_R(\tau).
$$
If $\rho$ is a face of $\sigma$ then $P_R(\sigma)\subseteq P_R(\rho)$.

Let $D(P)$ be any covariant vector-space functor of such boxes under inclusion. All coefficients and tensor products are over $E$. Define the **center complex**
$$
        L_p(R;D)=\bigoplus_{\dim\sigma=p}D(P_R(\sigma)),
        \qquad 0\le p\le r.
$$
Its differential uses the face incidences of the base and the maps of $D$ induced by these inclusions. The incidence signs disappear in characteristic two. Write $H_p(R;D)$ for its homology. A radius increase gives a chain map by the natural inclusions. A pointwise short exact sequence of functors gives a short exact sequence of center complexes and hence a natural long exact sequence on homology. If there are compatible maps $D(P)\to D_{\rm glob}$, summing on center vertices defines an augmentation $H_0(R;D)\to D_{\rm glob}$.

For each twist $j$ write $C_b^{[j]}(P)$ for the degree-$b$ **chain** group dual to the twisted cochains on $P$. Its inclusion maps extend chains by zero and commute with the boundary $\partial$. Use the functors
$$
\begin{aligned}
       H^{[j]}(P)&=H_0(C_\bullet^{[j]}(P)),\\
       I^{[j]}(P)&=\operatorname{im}(\partial:C_1^{[j]}(P)\to C_0^{[j]}(P)),\\
       U^{[j]}(P)&=\operatorname{im}(\partial:C_2^{[j]}(P)\to C_1^{[j]}(P)).
\end{aligned}
$$
The single-slot local acyclicity proved in [Section 4 of the main note](README.md) holds on every finite subtree product by the same proof there. Consequently $U^{[j]}(P)=\ker(\partial:C_1^{[j]}(P)\to C_0^{[j]}(P))$. Also $U^{[j]}(P)$ identifies naturally with the dual of the local degree-two cocycles $Z^{2,[j]}(P)$. Indeed the map from $C_2^{[j]}(P)$ to this dual has kernel $\operatorname{im}\partial_3$, equal to $\ker\partial_2$ by local acyclicity. Under the identification, the dual of cocycle restriction is ordinary inclusion in degree-one chains.

## 2. Statement with the radius bound

Let $D$ be a tensor of $t\ge1$ functors, each either $U^{[j_b]}$ or $H^{[j_b]}$, with $s$ factors of type $U$. Put
$$
       h(p,s)=\min\{s,\lfloor(r-p)/2\rfloor+1\},\qquad 0\le p\le r.
$$
The following claims use either of two alternative hypotheses,

* $p+2s>r$, with arbitrary twists, or
* the full list of $t$ twists obeys condition (1) in [Section 1 of the main note](README.md).

For $1\le p\le r$, the map
$$
                  H_p(R;D)\longrightarrow H_p(9^{h(p,s)}R;D)
$$
is zero. For $p=0$ and $s=t$ the map to radius $9^{h(0,t)}R$ kills the kernel of
$$
       H_0\!\left(R;\bigotimes_b U^{[j_b]}\right)
                     \ \longrightarrow\
       \bigotimes_b C_1^{[j_b]}(B_{\mathfrak p}).                    \tag{4}
$$
The target in (4) is a tensor of **global chain groups**, with no quotient by boundaries. Only the indicated kernel is asserted to vanish after increasing the radius. The proof uses the uniform dimension bound on the center complex. No exactness assertion for an unrestricted colimit over all subsets is needed.

## 3. A fixed chain slot

Suppose one factor is $C_b^{[j]}$ and the remaining product is any covariant functor $D'$. The radius change $R\to3R$ kills the positive homology of $L_\bullet(R; C_b^{[j]}\otimes D')$. If $D'(P)$ also embeds compatibly in a global vector space $D'_{\rm glob}$, this radius change kills the kernel of the augmentation to $C_b^{[j]}(B_{\mathfrak p})\otimes D'_{\rm glob}$.

Indeed decompose the fixed chain slot by a global cell $\tau$ and a coefficient basis element there. This gives a subcomplex on centers $\sigma\subset P_R(\tau)$. For each such center the maps on remaining factors pass through the same intermediate box, since
$$
                P_R(\sigma)\subseteq P_{2R}(\tau)\subseteq P_{3R}(\sigma).
$$
Both inclusions follow by the tree distance triangle inequality in every axis. Thus the map on this subcomplex factors through the ordinary cellular chains of $P_R(\tau)$ with constant coefficients $D'(P_{2R}(\tau))$. The box is a product of trees and is contractible. Its positive homology vanishes, and in degree zero its augmentation identifies the homology with the constant coefficient space. For a class in the global kernel, the sum in this space is zero by its injection into $D'_{\rm glob}$, separately for each $\tau$ and basis element. This proves both claims. The empty tensor of other factors is allowed.

## 4. Tensors of degree-zero homology functors

Under the separation condition, for $D=\bigotimes_b H^{[j_b]}$ we have $H_p(R;D)=0$ for all $p>0$ with **no** radius change. Use the finite double complex with center degree $p$ and internal degree $q$ given by
$$
       \bigoplus_{\dim\sigma=p}
             \left(\bigotimes_{b=1}^t C_\bullet^{[j_b]}(P_R(\sigma))\right)_q .
$$
All maps in the center direction are induced by inclusion. Taking internal homology first leaves only degree zero, by the local acyclicity of each slot and tensoring over a field. The surviving complex is $L_\bullet(R;D)$.

To take center homology first fix a tuple of input cells $\tau_1,\ldots,\tau_t$ and their coefficient indices. Permitted centers lie in
$$
                               \bigcap_b P_R(\tau_b).
$$
When nonempty this is a product of finite subtrees and hence contractible. It is nonempty precisely for tuples of span at most $2R$. To see this upstairs, in each tree the common intersection of the radius-$R$ balls about all the relevant vertices is nonempty exactly when those vertices have diameter at most $2R$. A middle vertex of a diameter path is then at distance at most $R$ from each vertex. Intersections of subtrees are connected when nonempty. In the quotient fix a lift of one input cell. Any possible centers lift near that cell, and all the input cells then have uniquely determined nearby lifts by the injectivity assumption. Hence this description also computes the full set of centers downstairs.

Only center degree zero survives, one copy of the input coefficient space per tuple of span at most $2R$. Dropping an input face enlarges the center set and induces the identity on the constant scalar degree-zero homology, so the resulting internal differential is exactly the one on $K(2R)$ from [Section 3 of the main note](README.md). The two finite filtrations of the double complex each have homology in just one row or column after their first step. Computing total homology in both orders gives
$$
                    H_p(R;D)\cong H_p(K(2R)).
$$
The right side is zero in positive degrees by the separated tensor result. This is the only step requiring (1).

## 5. Dimension shifting and control

For a single slot, with the twist suppressed, the local exact sequences are
$$
         0\longrightarrow U\longrightarrow C_1\longrightarrow I\longrightarrow0,
         \qquad
         0\longrightarrow I\longrightarrow C_0\longrightarrow H\longrightarrow0 .
$$
They follow from the definitions and local exactness at $C_1$. Tensor both by the remaining functor $D'$ and apply center chains. At positive degree $p$, a class with a chosen $U$ factor maps to zero in the $C_1$ term after increasing $R$ to $3R$, by Section 3. By exactness it is then the connecting image of a class in degree $p+1$ with this factor replaced by $I$. At $p=0$ the same assertion holds for the kernel in (4), because all the remaining $U$ factors embed in global chain groups. The class in the $C_1$ term is in the corresponding augmentation kernel.

Increase the radius again to $9R$. The degree-$(p+1)$ class maps to zero in the $C_0$ term by Section 3. It is now the connecting image of a degree-$(p+2)$ class with the chosen slot replaced by $H$. By naturality, killing this last class kills the original class at the same enlarged radius.

Repeat for the other $U$ factors. Every step costs at most a factor of nine in radius, raises the homological degree by two and uses one $U$ slot. As soon as the degree exceeds $r$ the group is zero by dimension. This happens within $\lfloor(r-p)/2\rfloor+1$ steps when $p+2s>r$. Otherwise, after all $s$ replacements the remaining positive-degree group vanishes by Section 4 under (1). This proves the claims of Section 2, including the uniform bound $9^5R$ for $r=8$.

## Scope

The dimension argument for $p+2s>r$ uses only the exact sequences of Section 5 and the fixed chain slot argument. It does not use the joint restriction rank (3) of the main note, and there is no condition on coincidences among the twists. All radius changes are inclusions and are compatible with maps of coefficient functors. The theorem is about the specified center complexes and the indicated global augmentation. Passing from these tensor functors to other polynomial functors requires further argument in characteristic two.

OpenAI Codex assisted with research, proof development and verification.
